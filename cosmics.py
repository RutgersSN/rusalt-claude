"""Check whether SALT's cosmic ray cleaning has cut into the target.

SALT's cleaned frame (``_wr``) is compared with the original one after both are
on the same wavelength scale.  They are identical except where SALT replaced
pixels, so the difference is exactly the flux that was removed.

Real cosmic rays hit the target as often as the same area of sky.  Cleaning
that mistakes a bright, narrow target for cosmic rays removes much more there.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from scipy.ndimage import median_filter

from skywave import finish_plot

HALF_WIDTH = 5           # rows on each side of the target, as in extract
LOSS = 0.05              # a wavelength counts as cut if it loses this fraction
MIN_CUT = 0.01           # significant: at least this fraction of wavelengths ...
MIN_RATIO = 3.0          # ... and this many times more than on the sky
PIECE = 50               # columns in each piece of the summary


def check(original, cleaned, good):
    """Compare two rectified frames, using only the good columns.

    Returns None if they differ in more than the cleaning (for example, if SALT
    also flat-fielded the frame), so that they cannot be compared.
    """
    ny, nx = original.shape
    lo, hi = ny // 5, 4 * ny // 5
    removed = np.where(good, original - cleaned, 0.0)
    if np.mean(removed[lo:hi, good] != 0) > 0.3:
        return None
    # the target is taken to be the brightest row
    profile = np.median(original[lo:hi, nx // 3:2 * nx // 3], axis=1)
    target = lo + int(np.argmax(profile))
    near = np.abs(np.arange(ny) - target)
    sky = np.median(original[(near > 20) & (near <= 60)], axis=0)

    def aperture(image, row):
        """Sum over the rows of an aperture centred on row."""
        return image[row - HALF_WIDTH:row + HALF_WIDTH + 1].sum(axis=0)
    spectrum = aperture(original - sky, target)
    level = median_filter(spectrum, 101)
    level = np.maximum(level, 0.1 * np.median(level[good]))
    if np.median(level[good]) <= 0:
        return None
    loss = aperture(removed, target) / level
    # The same measurement in apertures on the sky, relative to the target's flux
    elsewhere = [row for row in range(lo, hi, 2 * HALF_WIDTH + 1)
                 if abs(row - target) > 5 * HALF_WIDTH]
    cut_sky = np.mean([(aperture(removed, row) / level)[good] > LOSS
                       for row in elsewhere])
    cut = np.mean(loss[good] > LOSS)
    return {'row': target, 'spectrum': spectrum, 'loss': loss, 'good': good,
            'cut': cut, 'cut_sky': cut_sky,
            'significant': cut > MIN_CUT and cut > MIN_RATIO * cut_sky}


def worst_ranges(wave, result, limit=0.01):
    """Where at least limit of the flux in a piece was lost.

    Returns a list of (first wavelength, last wavelength, largest loss).
    """
    ranges = []
    for start in range(0, len(wave) - PIECE + 1, PIECE):
        part = slice(start, start + PIECE)
        good = result['good'][part]
        total = result['spectrum'][part][good].sum()
        if good.sum() < PIECE // 2 or total <= 0:
            continue
        loss = (result['loss'][part] * np.abs(result['spectrum'][part])
                )[good].sum() / total
        if loss < limit:
            continue
        loss = result['loss'][part][good].max()
        if ranges and wave[start] - ranges[-1][1] < 2 * (wave[1] - wave[0]):
            ranges[-1] = (ranges[-1][0], wave[part][-1],
                          max(ranges[-1][2], loss))
        else:
            ranges.append((wave[start], wave[part][-1], loss))
    return ranges


def plot(filename, title, wave, result):
    """Plot the target before and after the cleaning, for save_and_show."""
    import matplotlib
    if filename:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    grey = '#666666'
    before = np.where(result['good'], result['spectrum'], np.nan)
    loss = np.where(result['good'], result['loss'], np.nan)
    level = np.where(result['good'], median_filter(result['spectrum'], 101),
                     np.nan)
    after = before - loss * np.maximum(level, 0.1 * np.nanmedian(level))
    figure, (top, bottom) = plt.subplots(
        2, 1, sharex=True, figsize=(11, 7), layout='constrained')
    top.plot(wave, before, color='#257de0', lw=1.2, label='original frame')
    top.plot(wave, after, color='#f47230', lw=1.2,
             label="after SALT's cosmic ray cleaning")
    top.set_ylim(0, 1.25 * np.nanpercentile(before, 99.5))
    top.set_ylabel('target (counts)')
    top.set_title(title, loc='left')
    top.legend(frameon=False, loc='upper left', ncols=2)
    bottom.plot(wave, 100 * loss, color='#257de0', lw=1.2)
    bottom.axhline(100 * LOSS, color=grey, lw=1, ls='--')
    bottom.annotate('counted as cut above %.0f%%' % (100 * LOSS),
                    (wave[0], 100 * LOSS), xytext=(0, 4),
                    textcoords='offset points', color=grey)
    bottom.set_ylim(-1, 1.1 * max(100 * np.nanpercentile(loss, 99.8), 10))
    bottom.set_ylabel('flux removed from the target (%)')
    bottom.set_xlabel('wavelength (A, in air)')
    for axis in (top, bottom):
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=grey)
    finish_plot(figure, filename)
