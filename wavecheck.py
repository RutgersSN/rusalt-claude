"""Compare SALT's wavelength solution with our own, from the same arc.

SALT takes the curvature of the slit to be the same at all wavelengths, and its
solution can be a few A off at the ends of the frame.  With the arc, arcwave.py makes
a solution of our own.  Here both are compared with the lines of the arc, and with the
sky lines of the science frame, which neither of them has used.  The spectrograph bends
between the frame and its arc, which moves all sky lines by about the same, with both
solutions.  That does not count here. The skylines stage can correct it.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np

import arcwave
import saltwave
import skywave

SMALL = 1.0              # solutions that agree within this (A) are the same to us
PARTS = 5                # parts of the slit in which sky lines are measured
MIN_SKY = 5              # fewer measured sky lines do not say anything
WORSE = 1.1              # ours is not suggested if its sky lines are this much worse


def remap(data, old, new):
    """Move a frame that is rectified with one solution to the scale of another.

    This interpolates it a second time, so it is only for SALT's _wr frames, whose
    cosmic ray cleaning we want to keep.
    """
    ny, nx = data.shape
    pixel = np.arange(nx)
    (w1, dw), (first, step) = (saltwave.output_grid(sol) for sol in (old, new))
    out = np.zeros_like(data)
    for y in range(ny):
        # A pixel of the original frame has a place in both rectified ones
        before = saltwave.pixel_to_wave(old, pixel, y, ny)
        after = saltwave.pixel_to_wave(new, pixel, y, ny)
        wave = np.interp(first + step * pixel, after, before, left=-1, right=-1)
        row, there = (np.interp(wave, w1 + dw * pixel, values, left=0, right=0)
                      for values in (data[y], (data[y] != 0).astype(float)))
        # Blank if any of it comes from where the frame was blank
        out[y] = np.where(there > 0.999, row, 0.0)
    return out


def sky_offsets(data, sol, folders=()):
    """Offsets of the sky lines in parts of the slit: part, wavelength, offset."""
    ny, nx = data.shape
    w1, dw = saltwave.output_grid(sol)
    wave = w1 + dw * np.arange(nx)
    good = np.ones(nx, dtype=bool)
    for strip in saltwave.dead_columns(sol, ny, int(sol['setting']['xbin']), folders):
        good[strip] = False
    lo, hi = ny // 5, 4 * ny // 5
    # As in skywave: the target is taken to be the brightest row
    target = lo + int(np.argmax(np.median(data[lo:hi, nx // 3:2 * nx // 3], axis=1)))
    found = []
    edges = np.linspace(ny // 16, ny - ny // 16, PARTS + 1).astype(int)
    for part, (first, last) in enumerate(zip(edges[:-1], edges[1:])):
        rows = [y for y in range(first, last) if abs(y - target) > ny // 17]
        if len(rows) < ny // 40:
            continue
        for wavelength, offset, _, _ in skywave.measure(
                wave, np.median(data[rows], axis=0), good):
            found.append((part, wavelength, offset))
    return np.array(found).reshape(-1, 3)


def _rms(values):
    """The rms, or None without values."""
    return float(np.sqrt(np.mean(np.square(values)))) if len(values) else None


def compare(salt, ours, data, folders=()):
    """Compare two solutions of the same arc.

    data is a science frame that is rectified with SALT's. Everything that is returned
    is in A, and pairs are for SALT's and for ours. Offsets are the wavelength in the
    frame minus the true one, for sky lines without their mean.
    """
    ny, nx = data.shape
    middle, pixel = (ny - 1) // 2, np.arange(nx)
    details = ours['details']
    # The lines of the arc in the middle of the slit ...
    lines = [saltwave.pixel_to_wave(sol, details['x'], middle, ny) - details['line']
             for sol in (salt, ours)]
    # ... and along it, relative to the middle
    row = details['points'][:, 0] * ny / 2 + middle
    x = (details['points'][:, 1] + 1) / 2 * (nx - 1)
    slit = []
    for sol in (salt, ours):
        curve = np.zeros(len(row))
        for y in np.unique(row):
            here = row == y
            curve[here] = saltwave.pixel_to_wave(sol, x[here], y, ny) - \
                saltwave.pixel_to_wave(sol, x[here], middle, ny)
        slit.append(curve - details['points'][:, 2])
    sky = [sky_offsets(data, salt, folders),
           sky_offsets(remap(data, salt, ours), ours, folders)]
    # Only sky lines that were measured with both count
    both = {(p, round(w, -2)) for p, w, _ in sky[0]} & \
        {(p, round(w, -2)) for p, w, _ in sky[1]}
    sky = [np.array([s for s in found if (s[0], round(s[1], -2)) in both]
                    ).reshape(-1, 3) for found in sky]
    if len(sky[0]) < MIN_SKY:
        sky = [np.zeros((0, 3))] * 2
    for found in sky:
        if len(found):
            found[:, 2] -= found[:, 2].mean()
    rows = {'middle': middle, 'lower': ny // 10, 'upper': ny - ny // 10}
    difference = {name: saltwave.pixel_to_wave(ours, pixel, y, ny) -
                  saltwave.pixel_to_wave(salt, pixel, y, ny)
                  for name, y in rows.items()}
    return {'wave': saltwave.pixel_to_wave(ours, pixel, middle, ny),
            'lines': details['line'], 'line_offsets': lines, 'row': row,
            'slit_offsets': slit, 'sky': sky, 'difference': difference, 'ny': ny,
            'largest': float(max(np.abs(d).max() for d in difference.values())),
            'line_rms': [_rms(v) for v in lines], 'slit_rms': [_rms(v) for v in slit],
            'sky_rms': [_rms(s[:, 2]) for s in sky], 'problems': ours['problems']}


def suggest(result):
    """Which solution to use, "ours" or "salt", and why."""
    if result['problems']:
        return 'salt', 'ours is not reliable'
    if result['largest'] < SMALL:
        return 'salt', 'they agree within %.1f A' % SMALL
    theirs, own = result['sky_rms']
    if own is None:
        return 'ours', 'it fits the arc better, but no sky lines could be measured'
    if own > WORSE * theirs:
        return 'salt', 'the sky lines fit it better'
    return 'ours', 'the sky lines fit it %s' % (
        'better' if own < theirs / WORSE else 'as well, and the arc better')


def table(result):
    """The comparison, as lines of text."""
    wave, lines = result['wave'], result['lines']
    text = ['  ours minus SALT (A)     middle of the slit    lower end    upper end']
    for i in np.linspace(0, len(wave) - 1, 9).astype(int):
        beyond = not lines.min() <= wave[i] <= lines.max()
        text.append('  %14.0f A %+20.1f %+12.1f %+12.1f%s' % (
            wave[i], *(result['difference'][k][i] for k in
                       ('middle', 'lower', 'upper')),
            '   no arc lines here' if beyond else ''))
    text.append("  rms from the true wavelengths (A)        SALT's        ours")
    for name, key in (('arc lines, middle of the slit', 'line_rms'),
                      ('arc lines, along the slit', 'slit_rms'),
                      ('sky lines, without their shift', 'sky_rms')):
        if None in result[key]:
            text.append('    %-32s  not measured' % name)
        else:
            text.append('    %-32s %9.2f %11.2f' % ((name,) + tuple(result[key])))
    return text


def plot(filename, title, result):
    """Plot the comparison, for skywave.save_and_show."""
    plt = arcwave.pyplot(filename)
    grey, colours = arcwave.GREY, (arcwave.ORANGE, arcwave.BLUE)
    figure = plt.figure(figsize=(13, 9), layout='constrained')
    grid = figure.add_gridspec(2, 2)
    top, slit, sky = (figure.add_subplot(place) for place in
                      (grid[0, :], grid[1, 0], grid[1, 1]))
    wave, lines = result['wave'], result['lines']
    inside = (wave >= lines.min()) & (wave <= lines.max())
    curve = -result['difference']['middle']
    top.plot(wave, curve, ':', color=colours[0], lw=1.2)
    top.plot(wave[inside], curve[inside], '-', color=colours[0], lw=1.2,
             label="SALT's solution minus ours (dotted: no arc lines there)")
    # Both rms are of the same lines, so they can be compared
    for name, colour, offsets, rms in zip(("SALT's", 'ours'), colours,
                                          result['line_offsets'], result['line_rms']):
        top.plot(lines, offsets, 'o', color=colour, ms=5,
                 label='arc lines, %s: rms %.2f A' % (name, rms))
    top.set_title(title, loc='left', color=arcwave.INK)
    top.set_xlabel('wavelength (A, in air)')
    top.set_xlim(wave[0], wave[-1])
    # A few points must not hide the rest
    limit = max(1.0, 1.15 * np.abs(curve).max())
    top.set_ylim(-limit, limit)

    for name, colour, offsets, rms in zip(("SALT's", 'ours'), colours,
                                          result['slit_offsets'], result['slit_rms']):
        slit.plot(offsets, result['row'], '.', color=colour, ms=3,
                  label=name if rms is None else '%s: rms %.2f A' % (name, rms))
    slit.set_title('Arc lines along the slit, relative to its middle', loc='left',
                   fontsize=10, color=arcwave.INK)
    slit.set_xlabel('offset from the true wavelength (A)')
    slit.set_ylabel('row')
    slit.set_ylim(0, result['ny'])
    slit.legend(frameon=False, loc='best', markerscale=4)

    for name, colour, found in zip(("SALT's", 'ours'), colours, result['sky']):
        if len(found):
            ends = (found[:, 0] == 0) | (found[:, 0] == PARTS - 1)
            for which, face, label in ((~ends, colour, name),
                                       (ends, 'none', name + ', ends of the slit')):
                sky.plot(found[which, 1], found[which, 2], 'o', color=colour,
                         mfc=face, ms=5, label=label)
    if len(result['sky'][0]):
        sky.legend(frameon=False, loc='best', alignment='left',
                   title="rms, whole slit: SALT's %.2f A, ours %.2f A" % tuple(
                       result['sky_rms']))
    else:
        sky.text(0.5, 0.6, 'no sky lines could be measured', ha='center',
                 color=grey, transform=sky.transAxes)
    sky.set_title('Sky lines, which neither has used, without their common shift',
                  loc='left', fontsize=10, color=arcwave.INK)
    sky.set_xlabel('wavelength (A, in air)')
    sky.set_xlim(wave[0], wave[-1])
    for axis in (top, sky):
        axis.set_ylabel('offset from the true wavelength (A)')
        axis.axhline(0, color=grey, lw=0.8, zorder=0)
    slit.axvline(0, color=grey, lw=0.8, zorder=0)
    top.legend(frameon=False, loc='best')
    for axis in (top, slit, sky):
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=grey)
    skywave.finish_plot(figure, filename)
