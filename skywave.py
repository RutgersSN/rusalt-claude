"""Compare a frame's wavelength scale with the night sky, and correct it.

The sky in the frame is compared with a high-resolution sky spectrum, blurred to
the frame's resolution, in overlapping pieces 150 A wide.  Fitting whole pieces
instead of single lines means that blends do not matter.

An offset is the measured wavelength minus the true one.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import collections
import itertools
import multiprocessing
import os
import threading

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'data', 'sky', 'paranal_sky_air.fits')
HALF_WIDTH = 75.0        # half the width of a piece (A)
STEP = 100.0             # distance between pieces (A)
MAX_SHIFT = 8.0          # largest offset looked for (A)
MAX_GAP = 700.0          # a piece must have another one this close (A)
MIN_MATCH = 0.8          # fraction of the variance the template must explain
OUTLIER = 5.0            # an outlier is off by this many times the scatter
MIN_OUTLIER = 0.1        # and by at least this fraction of a line width
FWHM = 2.3548            # of a Gaussian, in units of its sigma

# In the frames of which cleanup2d.py kept only the header: that it did so, and the
# width of the sky lines, which the clean stage needs
CLEANED_UP = 'CLEAN2D'
WIDTH = 'SKYFWHM'

# Number of polynomial terms and the pieces needed to fit each correction
TERMS = {'shift': 1, 'linear': 2, 'quadratic': 3}
PIECES = {'shift': 1, 'linear': 4, 'quadratic': 6}
ENOUGH = 6               # with this many pieces, linear is always suggested


def load_template():
    """Wavelength (A, in air) and flux of the high-resolution sky spectrum."""
    with fits.open(TEMPLATE) as hdul:
        flux = hdul[0].data.astype(float)
        header = hdul[0].header
        return header['CRVAL1'] + header['CDELT1'] * np.arange(len(flux)), flux


def wavelengths(header, n):
    """Wavelength of each of the n columns of a rectified frame."""
    return header['CRVAL1'] + header['CD1_1'] * np.arange(n)


def sky_spectrum(data, bpm):
    """Median sky away from the target, and which columns are good."""
    ny, nx = data.shape
    lo, hi = ny // 5, 4 * ny // 5
    # the target is taken to be the brightest row
    profile = np.median(data[lo:hi, nx // 3:2 * nx // 3], axis=1)
    target = lo + int(np.argmax(profile))
    rows = [y for y in range(lo, hi) if abs(y - target) > ny // 17]
    return np.median(data[rows], axis=0), ~(bpm[lo:hi] > 0).any(axis=0)


def _fit_piece(wave, flux, twave, tflux):
    """Fit offset and resolution. Returns offset, error, FWHM."""
    centre = wave.mean()
    near = np.abs(twave - centre) < HALF_WIDTH + 50
    twave, tflux = twave[near], tflux[near]
    step = twave[1] - twave[0]
    x = (wave - centre) / HALF_WIDTH
    scale = np.std(flux - np.polyval(np.polyfit(x, flux, 1), x))
    if scale <= 0:
        return None

    def compare(p):
        """Residuals, amplitude and model for p = (offset, sigma)."""
        model = np.interp(wave - p[0], twave,
                          gaussian_filter1d(tflux, p[1] / step))
        terms = np.column_stack([model, np.ones_like(x), x])
        coef = np.linalg.lstsq(terms, flux, rcond=None)[0]
        return (flux - terms @ coef) / scale, coef[0], model

    tries = [least_squares(lambda p: compare(p)[0], [start, 3.0],
                           diff_step=0.01, bounds=([-MAX_SHIFT, 0.8],
                                                   [MAX_SHIFT, 12.0]))
             for start in (-3.0, 0.5, 3.0)]
    best = min(tries, key=lambda fit: fit.cost)
    resid, amplitude, model = compare(best.x)
    match = 1 - np.mean(resid ** 2)
    if amplitude <= 0 or match < MIN_MATCH or \
            abs(best.x[0]) > 0.95 * MAX_SHIFT:
        return None
    # The wing of a line cut off by a chip gap is not enough to measure
    width = FWHM * best.x[1]
    inner = (wave > wave[0] + width) & (wave < wave[-1] - width)
    if np.ptp(model[inner]) < 0.5 * np.ptp(model):
        return None
    cov = np.linalg.pinv(best.jac.T @ best.jac) * np.mean(resid ** 2)
    return best.x[0], np.sqrt(cov[0, 0]), width


def measure(wave, sky, good):
    """Offsets along the frame, as an array of wavelength, offset, error, FWHM."""
    twave, tflux = load_template()
    found = []
    for centre in np.arange(np.ceil(wave[0] / STEP) * STEP, wave[-1], STEP):
        use = good & (np.abs(wave - centre) < HALF_WIDTH)
        index = np.where(use)[0]
        if len(index) < 20:
            continue
        # keep the longest stretch without a gap
        runs = np.split(index, np.where(np.diff(index) > 1)[0] + 1)
        index = max(runs, key=len)
        if np.ptp(wave[index]) < 1.2 * HALF_WIDTH:
            continue
        result = _fit_piece(wave[index], sky[index], twave, tflux)
        if result is not None:
            found.append((wave[index].mean(),) + result)
    found = np.array(found).reshape(-1, 4)
    if len(found) > 2:
        # a piece with an odd line width matched something else
        width = np.median(found[:, 3])
        found = found[np.abs(found[:, 3] / width - 1) < 0.35]
        # a piece far from all others cannot be checked and would steer the fit
        gaps = np.abs(found[:, None, 0] - found[None, :, 0])
        np.fill_diagonal(gaps, np.inf)
        if len(found) > 1:
            found = found[gaps.min(axis=1) < MAX_GAP]
    return found


def line_width(filename):
    """The median FWHM of the sky lines in a rectified frame (A), or None."""
    with fits.open(filename) as hdu:
        wave = wavelengths(hdu['SCI'].header, hdu['SCI'].data.shape[1])
        points = measure(wave, *sky_spectrum(hdu['SCI'].data, hdu['BPM'].data))
    return float(np.median(points[:, 3])) if len(points) else None


def only_header(filename):
    """Whether cleanup2d.py left only the header of this frame."""
    return CLEANED_UP in fits.getheader(filename)


def outliers(points):
    """Which pieces are strong outliers, as an array of True and False.

    Each piece is compared with a smooth curve through all the others.  If none
    stands out, that is repeated for each pair, as two can hide each other.  The
    curve can bend, so that a real trend at the end of the frame is not mistaken
    for an outlier.
    """
    bad = np.zeros(len(points), dtype=bool)
    if len(points) < 6:
        return bad                       # too few to tell which one is wrong
    degree = 2 if len(points) >= 8 else 1
    x = (points[:, 0] - points[:, 0].mean()) / 1000
    terms = np.vander(x, degree + 1)
    weight = 1 / np.hypot(points[:, 2], 0.1)
    least = MIN_OUTLIER * np.median(points[:, 3])
    while True:
        worst, found = OUTLIER, None
        left = np.where(~bad)[0]
        for size in (1, 2):
            for test in map(list, itertools.combinations(left, size)):
                rest = np.setdiff1d(left, test)
                if bad.sum() + size > len(points) // 5 or \
                        len(rest) < degree + 3:
                    continue
                coef = np.linalg.lstsq(terms[rest] * weight[rest, None],
                                       points[rest, 1] * weight[rest],
                                       rcond=None)[0]
                off = points[:, 1] - terms @ coef
                scatter = np.sqrt(np.sum(off[rest] ** 2) /
                                  (len(rest) - degree - 1))
                # The curve itself is less certain beyond the other pieces
                spread = np.linalg.pinv(terms[rest].T @ terms[rest])
                sigma = max(scatter, 0.03) * np.sqrt(1 + np.sum(
                    terms[test] @ spread * terms[test], axis=1))
                ratio = np.min(np.abs(off[test]) / sigma)
                if ratio > worst and np.abs(off[test]).min() > least:
                    worst, found = ratio, test
            if found is not None:
                break                    # one piece explains it
        if found is None:
            return bad
        bad[found] = True


def fit(points, kind):
    """Fit the offsets. Returns a dict describing the correction, or None."""
    if len(points) < PIECES[kind]:
        return None
    wave, offset = points[:, 0], points[:, 1]
    weight = 1 / np.hypot(points[:, 2], 0.1)
    centre, half = (wave[0] + wave[-1]) / 2, max(np.ptp(wave) / 2, 1.0)
    coef = np.polyfit((wave - centre) / half, offset, TERMS[kind] - 1, w=weight)
    return {'kind': kind, 'coef': coef, 'first': wave[0], 'last': wave[-1]}


def offset_at(correction, wave):
    """The fitted offset. Beyond the measured range the end value is kept."""
    first, last = correction['first'], correction['last']
    half = max((last - first) / 2, 1.0)
    return np.polyval(correction['coef'],
                      (np.clip(wave, first, last) - (first + last) / 2) / half)


def residuals(points, correction):
    """What is left of the measured offsets after a correction."""
    return points[:, 1] - offset_at(correction, points[:, 0])


def rms_after(points, correction=None):
    """The rms (A) of the measured offsets, before or after a correction."""
    left = points[:, 1] if correction is None else residuals(points, correction)
    return np.sqrt(np.mean(left ** 2))


def suggest(points):
    """Suggest a linear correction, if there are enough pieces for a good one.

    With fewer, keep the scale if it is within 0.1 of a line width.  Otherwise
    suggest the simplest correction that gets within 0.05.  One piece in ten may
    be further off, so that a single bad one does not decide.  A more complex one
    must also lower the scatter by a fifth.
    """
    if len(points) >= ENOUGH:
        return 'linear'
    if len(points) == 0:
        return 'keep'
    width = np.median(points[:, 3])
    if np.percentile(np.abs(points[:, 1]), 90) < 0.1 * width:
        return 'keep'
    best, best_rms = 'keep', np.inf
    for kind in TERMS:
        correction = fit(points, kind)
        if correction is None:
            break
        left = np.abs(residuals(points, correction))
        rms = np.sqrt(np.mean(left ** 2))
        if rms > 0.8 * best_rms:
            continue
        best, best_rms = kind, rms
        if np.percentile(left, 90) < 0.05 * width:
            break
    return best


def apply(data, wave, correction, fill=0.0):
    """Resample onto the same wavelength grid with the offsets removed.

    Works on a spectrum or on every row of a frame.
    """
    true = wave - offset_at(correction, wave)
    return np.apply_along_axis(
        lambda row: np.interp(wave, true, row, left=fill, right=fill), -1, data)


def correct_frame(hdul, correction):
    """Correct the SCI and BPM extensions of a frame in memory."""
    sci, mask = hdul['SCI'], hdul['BPM']
    wave = wavelengths(sci.header, sci.data.shape[1])
    bad = apply(mask.data.astype(float), wave, correction, fill=1.0) > 0
    data = apply(sci.data.astype(float), wave, correction)
    sci.data = np.where(bad, 0.0, data).astype(np.float32)
    mask.data = bad.astype(np.float32)


def write_keywords(header, correction):
    """Record what was done in the SCI header."""
    header['SKYWAVE'] = (correction['kind'] if correction else 'keep',
                         'Sky-line wavelength correction')
    if correction:
        header['SKYWMIN'] = (correction['first'], 'First wavelength measured (A)')
        header['SKYWMAX'] = (correction['last'], 'Last wavelength measured (A)')
        for i, value in enumerate(correction['coef']):
            header['SKYWC%d' % i] = (value, 'Offset polynomial, highest power first')


def read_keywords(header):
    """The correction recorded by write_keywords, or None."""
    kind = header.get('SKYWAVE', 'keep')
    if kind == 'keep':
        return None
    return {'kind': kind, 'first': header['SKYWMIN'], 'last': header['SKYWMAX'],
            'coef': [header['SKYWC%d' % i] for i in range(TERMS[kind])]}


def table(points, bad):
    """The offsets with what each choice would leave, as lines of text.

    bad says which ones are outliers. They are listed, but not used.
    """
    used = points[~bad]
    kinds = [k for k in TERMS if fit(used, k) is not None]
    fits = [fit(used, k) for k in kinds]
    left = [residuals(points, correction) for correction in fits]
    # everything is in Angstroms, also the rms
    row = '  %14s  %-15s  %-14s '
    lines = [row % ('wavelength (A)', '  offset (A)', 'left after (A)') +
             ' '.join('%9s' % k for k in kinds)]
    for i, (wave, offset, error, _) in enumerate(points):
        lines.append(row % ('%.0f' % wave, '%+6.2f +- %.2f' % (offset, error), '') +
                     ' '.join('%+9.2f' % r[i] for r in left) +
                     ('   outlier, ignored' if bad[i] else ''))
    lines.append(row % ('rms (A)', '%6.2f' % rms_after(used), '') +
                 ' '.join('%9.2f' % rms_after(used, correction) for correction in fits))
    return lines


_windows = []            # processes that show a plot


def save_and_show(function, filename, *args, show=False):
    """Save a plot, and optionally show it in a window until close_plots.

    function(filename, *args) draws the plot; without a filename it shows it.
    The window belongs to a process of its own: in the same process, it makes
    PyRAF's extraction window crash later (on a Mac, Python itself crashes).
    """
    function(filename, *args)
    if show:
        process = multiprocessing.get_context('spawn').Process(
            target=function, args=(None,) + args, daemon=True)
        process.start()
        _windows.append(process)


class Listener:
    """Our end of a connection, which is always read.

    The other end would have to wait if what it sends is not read, and its window
    would freeze.  On a Mac that happens after a few kB.  So a thread reads it, also
    while the user is asked something in the terminal.
    """

    def __init__(self, connection):
        self.connection, self.received = connection, collections.deque()
        threading.Thread(target=self._listen, daemon=True).start()

    def _listen(self):
        """Keep what arrives, until the window is closed."""
        try:
            while True:
                self.received.append(self.connection.recv())
        except (EOFError, OSError):
            pass

    def poll(self):
        """Has something arrived?"""
        return bool(self.received)

    def recv(self):
        """The oldest that was not taken yet."""
        return self.received.popleft()

    def send(self, message):
        """Send something to the window."""
        self.connection.send(message)


def show_editor(function, *args):
    """Open function(connection, *args) in a window, like save_and_show.

    Returns a Listener for what the function sends.
    """
    context = multiprocessing.get_context('spawn')
    connection, other = context.Pipe()
    process = context.Process(target=function, args=(other,) + args, daemon=True)
    process.start()
    other.close()
    _windows.append(process)
    return Listener(connection)


def close_plots():
    """Close the windows opened by save_and_show."""
    while _windows:
        process = _windows.pop()
        process.terminate()
        process.join()


def finish_plot(figure, filename):
    """Save a figure, or show it and wait if there is no filename."""
    import matplotlib.pyplot as plt
    if filename:
        figure.savefig(filename, dpi=110)
    else:
        plt.show()
    plt.close(figure)


def plot(filename, title, wave, sky, good, points, bad):
    """Plot the comparison, for save_and_show. bad says which are outliers."""
    import matplotlib
    if filename:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, grey, light = '#191919', '#666666', '#e4e4e4'
    colours = {'shift': '#257de0', 'linear': '#f47230', 'quadratic': '#00b894'}
    styles = {'shift': '--', 'linear': '-.', 'quadratic': '-'}
    figure, (top, bottom) = plt.subplots(
        2, 1, sharex=True, figsize=(11, 7), layout='constrained')
    twave, tflux = load_template()
    width = np.median(points[:, 3]) if len(points) else 6.0
    model = np.interp(wave, twave, gaussian_filter1d(
        tflux, width / FWHM / (twave[1] - twave[0])))

    def lines_only(flux):
        """Remove the continuum and scale to the brightest lines."""
        out = np.full(len(wave), np.nan)
        for part in np.split(np.where(good)[0],
                             np.where(np.diff(np.where(good)[0]) > 1)[0] + 1):
            if len(part) < 100:
                continue
            knots = np.array_split(part, max(len(part) // 100, 2))
            out[part] = flux[part] - np.interp(
                part, [k.mean() for k in knots],
                [np.percentile(flux[k], 15) for k in knots])
        return out
    ours, theirs = lines_only(sky), lines_only(model)
    use = np.isfinite(ours)
    theirs *= np.nansum(ours[use] * theirs[use]) / np.nansum(theirs[use] ** 2)
    top.plot(wave, ours, color='#257de0', lw=1.4, label='this frame')
    top.plot(wave, theirs, color='#f47230', lw=1.0, label='true wavelengths')
    limit = np.nanpercentile(ours, 99.7)
    top.set_ylim(-0.08 * limit, 1.25 * limit)
    top.set_ylabel('sky lines (counts)')
    top.set_title(title, loc='left', color=ink)
    top.legend(frameon=False, loc='upper left', ncols=2)

    bottom.axhline(0, color=grey, lw=1)
    if len(points):
        ignored, points = points[bad], points[~bad]
        for start, stop in ((wave[0], points[0, 0]), (points[-1, 0], wave[-1])):
            bottom.axvspan(start, stop, color=light, lw=0, zorder=0)
        for kind in TERMS:
            correction = fit(points, kind)
            if correction is not None:
                bottom.plot(wave, offset_at(correction, wave), styles[kind],
                            color=colours[kind], lw=2, label='%s: leaves rms %.2f A' % (
                                kind, rms_after(points, correction)))
        bottom.errorbar(points[:, 0], points[:, 1], points[:, 2], fmt='o',
                        color=ink, ms=6, lw=1,
                        label='measured: rms %.2f A' % rms_after(points))
        if len(ignored):
            bottom.errorbar(ignored[:, 0], ignored[:, 1], ignored[:, 2],
                            fmt='X', color='#c62828', mec='white', ms=11, lw=1,
                            label='outlier, ignored')
        bottom.legend(frameon=False, loc='best', ncols=2,
                      title='grey: no sky lines used')
    bottom.set_ylabel('measured minus true wavelength (A)')
    bottom.set_xlabel('wavelength (A, in air)')
    for axis in (top, bottom):
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=grey)
    finish_plot(figure, filename)
