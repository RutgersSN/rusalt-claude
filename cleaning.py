"""Remove what the reduction left behind in a final spectrum.

Three kinds of defects are replaced:

* Spikes and dips of a few pixels, such as missed cosmic rays, anywhere.  A real
  line cannot be narrower than the resolution, so only features that a narrower
  shape fits better than a line are taken.
* Residuals of sky lines, only where the sky lines are bright compared to the
  target.
* Residuals of the telluric correction, only where the atmosphere absorbs.

In the last two, only strong residuals are replaced, by a smooth curve through the
reliable pixels around them.  A real narrow line at such a wavelength is removed too,
so the changed ranges are listed and plotted.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude (Anthropic)
"""

import numpy as np
from scipy.linalg import solveh_banded
from scipy.ndimage import (binary_closing, binary_dilation, gaussian_filter1d,
                           label, median_filter, minimum_filter1d,
                           percentile_filter)

from skywave import finish_plot

FWHM = 2.3548            # of a Gaussian, in units of its sigma
SPIKE = 6.0              # a spike is this many times the noise,
MIN_SPIKE = 0.015        # at least this fraction of the flux,
BETTER = 0.5             # and leaves this fraction of a line's residuals
NARROW = 0.65            # a feature this much sharper than a sky line is not real
SHARPEST = 0.8           # a target's lines can be this much sharper (good seeing)
RESIDUAL = 5.0           # a residual is at its worst this many times the noise,
MIN_RESIDUAL = 0.05      # and at least this fraction of the flux
EDGE = 2.0               # and ends where it is this many times the noise
SKY_ERROR = 0.05         # expected error of the sky lines that were subtracted
TELLURIC_ERROR = 0.3     # and of the telluric absorption that was divided out
# Water absorption that the telluric correction does not cover, and its depth
WATER = ((8212.0, 8245.0, 0.1),)
SCALE = 65.0             # the smooth curve follows features wider than this (A)

# What was replaced, with the colour in the plot
KINDS = {1: ('spike', '#c62828'), 2: ('sky line', '#f47230'),
         3: ('telluric', '#257de0')}


def line_strength(sky, target):
    """Brightness of the sky lines, without the sky continuum, over the target."""
    continuum = gaussian_filter1d(percentile_filter(sky, 15, size=121), 30)
    return np.clip(sky - continuum, 0, None) / np.maximum(
        median_filter(target, 51), 1.0)


def find_spikes(flux, width):
    """Pixels in features that are too narrow to be real.

    width is the FWHM of a line in pixels.  A target can be sharper than the sky
    lines if the seeing is better than the slit, so SHARPEST is tried too.
    """
    flux, bad = flux.copy(), np.zeros(len(flux), dtype=bool)
    half = int(np.ceil(1.4 * width))
    x = np.arange(-half, half + 1)
    base = np.vander(x / half, 3)

    def line(fraction, centre=0.0):
        """A line with this fraction of the normal width."""
        return np.exp(-0.5 * ((x - centre) * FWHM / width / fraction) ** 2)

    # Shapes of a spike, with the pixels that each covers
    sizes = range(1, max(int(NARROW * width), 1) + 1)
    spikes = [(((x >= -((n - 1) // 2)) & (x <= n // 2)).astype(float), n)
              for n in sizes]
    spikes += [(line(fraction), int(1.7 * fraction * width) | 1)
               for fraction in (0.5 * NARROW, 0.75 * NARROW, NARROW)]
    # and of a real line. The second term lets it shift a little
    lines = [np.column_stack([line(fraction, centre),
                              line(fraction, centre) * (x - centre)])
             for fraction in (SHARPEST, 1.0) for centre in (0.0, 0.5)]

    def left(windows, *terms):
        """Sum of the squared residuals of a fit in every window."""
        q = np.linalg.qr(np.column_stack((base,) + terms))[0]
        return ((windows - (windows @ q) @ q.T) ** 2).sum(axis=1)

    for _ in range(5):                   # a big spike can hide a smaller one
        windows = np.lib.stride_tricks.sliding_window_view(
            np.pad(flux, half, mode='edge'), len(x))
        with_spike = np.array([left(windows, shape) for shape, _ in spikes])
        height = np.array([windows @ np.linalg.pinv(np.column_stack(
            [base, shape]))[-1] for shape, _ in spikes])
        which, every = with_spike.argmin(axis=0), np.arange(len(flux))
        with_spike, height = with_spike[which, every], height[which, every]
        with_line = np.min([left(windows, shape) for shape in lines], axis=0)
        rough = np.abs(flux - median_filter(flux, len(x)))
        noise = 1.4826 * median_filter(rough, 201)
        found = np.where(
            (np.abs(height) > np.maximum(SPIKE * noise, MIN_SPIKE * np.abs(
                median_filter(flux, 51)))) & (with_spike < BETTER * with_line))[0]
        new = np.zeros(len(flux), dtype=bool)
        for i in found[np.argsort(with_spike[found] / height[found] ** 2)]:
            size = spikes[which[i]][1]
            around = slice(max(i - (size - 1) // 2 - 1, 0), i + size // 2 + 2)
            if not new[around].any():
                new[around] = True
        if not new.any():
            break
        bad |= new
        flux = np.interp(every, every[~bad], flux[~bad])
    return bad


def smooth(flux, weight, scale):
    """Smooth curve that keeps features wider than scale (pixels).

    It minimises the weighted squared residuals plus the squared third
    differences, so it bridges pixels with little weight.
    """
    n, third = len(flux), np.array([-1.0, 3.0, -3.0, 1.0])
    stiffness = (2 * np.sin(np.pi / scale)) ** -6
    matrix = np.zeros((4, n))
    for i in range(4):
        for j in range(i, 4):
            matrix[3 - (j - i), j:n - 3 + j] += stiffness * third[i] * third[j]
    matrix[3] += weight
    return solveh_banded(matrix, weight * flux)


def _noise(flux, reliable):
    """Local scatter of the reliable pixels."""
    rough = np.abs(flux - median_filter(flux, 19))
    index = np.where(reliable)[0]
    centres = np.arange(0, len(flux), 50)
    values = [1.4826 * np.median(rough[index[np.argsort(np.abs(index - c))[:200]]])
              for c in centres]
    return np.interp(np.arange(len(flux)), centres, values)


def clean(wave, flux, lines, transmission, width):
    """Clean a spectrum.

    lines is the strength of the sky lines (from line_strength), transmission is
    the telluric correction that was used, and width is the FWHM of a line (A).
    Returns the cleaned flux and what was done to each pixel (0 or a key of KINDS).
    """
    step = wave[1] - wave[0]
    pixels = np.arange(len(flux))
    width = width / step
    done = np.zeros(len(flux), dtype=int)
    done[find_spikes(flux, width)] = 1
    cleaned = np.interp(pixels, pixels[done == 0], flux[done == 0])

    level = np.abs(median_filter(cleaned, 51))
    # The correction can be shifted a little, so include the band's edges
    absorbed = 1 - minimum_filter1d(transmission, 2 * int(width) + 1)
    for first, last, depth in WATER:
        inside = (wave > first) & (wave < last)
        absorbed[inside] = np.maximum(absorbed[inside], depth)
    weak = lines <= np.maximum(percentile_filter(lines, 30, size=301), 0.02)
    reliable = weak & (absorbed < 0.01)
    if reliable.sum() < 200:
        reliable = weak
    noise = np.maximum(_noise(cleaned, reliable), 0.002 * level)
    sky = SKY_ERROR * lines * level
    telluric = TELLURIC_ERROR * absorbed * level
    error = np.sqrt(noise ** 2 + sky ** 2 + telluric ** 2)
    zone = np.hypot(sky, telluric) > noise

    robust = np.ones(len(flux))
    for _ in range(8):
        weight = robust * (np.median(noise) / error) ** 2
        curve = smooth(cleaned, weight, SCALE / step)
        robust = 1 / (1 + ((cleaned - curve) / error / 3) ** 2)
    # Start from the strong residuals and extend them to where they end
    away = np.abs(cleaned - curve)
    strong = zone & (away > np.maximum(RESIDUAL * noise, MIN_RESIDUAL * level))
    edge = zone & (away > EDGE * noise)
    edge = binary_closing(np.pad(edge, 20), np.ones(int(width) + 1))[20:-20]
    off = binary_dilation(strong, mask=edge | strong, iterations=-1)
    off = binary_dilation(off, iterations=2)
    if off.all() or not off.any():
        return cleaned, done
    # Shift the curve to meet the pixels on both sides, so there are no steps
    good = np.where(~off)[0]
    rest = median_filter((cleaned - curve)[good], 3)
    cleaned[off] = (curve + np.interp(pixels, good, rest))[off]
    parts, count = label(off)
    for part in range(1, count + 1):
        here = parts == part
        done[here] = 2 if sky[here].sum() > telluric[here].sum() else 3
    return cleaned, done


def changes(done):
    """What was replaced, as a list of (pixels, kind)."""
    edges = np.where(np.diff(done) != 0)[0] + 1
    return [(part, KINDS[done[part[0]]][0])
            for part in np.split(np.arange(len(done)), edges) if done[part[0]]]


def plot(filename, title, wave, flux, cleaned, done):
    """Plot the spectrum before and after, for save_and_show.

    The numbers are those of the list that changes returns.
    """
    import matplotlib
    if filename:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, grey = '#191919', '#666666'
    figure, panels = plt.subplots(
        4, 1, figsize=(13, 13 if filename else 9), layout='constrained')
    edges = np.linspace(wave[0], wave[-1], len(panels) + 1)
    edges[-1] += 1
    for axis, first, last in zip(panels, edges, edges[1:]):
        part = (wave >= first) & (wave < last)
        for kind, (name, colour) in KINDS.items():
            changed = binary_dilation(done == kind)
            axis.plot(wave[part], np.where(changed, flux, np.nan)[part],
                      color=colour, lw=1.2, label=name + ' (before)')
        axis.plot(wave[part], cleaned[part], color=ink, lw=0.9, label='cleaned')
        low, high = np.min(cleaned[part]), np.max(cleaned[part])
        bottom, top = low - 0.15 * (high - low), high + 0.25 * (high - low)
        for number, (pixels, _) in enumerate(changes(done), 1):
            middle = wave[pixels].mean()
            if first <= middle < last:
                height = max(flux[pixels].max(), cleaned[pixels].max())
                axis.annotate(str(number), (middle, min(
                    height, top - 0.12 * (top - bottom))), (0, 4),
                    textcoords='offset points', ha='center', color=grey,
                    fontsize=9)
        axis.set_ylim(bottom, top)
        axis.set_xlim(first, last)
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=grey)
    panels[0].set_title(title, loc='left', color=ink)
    panels[0].legend(frameon=False, ncols=4, loc='upper right')
    panels[-1].set_xlabel('wavelength (A, in air)')
    figure.supylabel('flux')
    finish_plot(figure, filename)
