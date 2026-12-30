"""Restore pixels of a trace that were spoiled by the cleaning of cosmic rays.

When a cosmic ray hits the bright middle of a trace, SALT's cleaning (and to a lesser
extent our own) replaces the pixels with a value from their surroundings, which is far
too low there.  That leaves a dip in the spectrum that is nearly as wide as a line, so
it cannot be recognized with certainty in the spectrum itself.  A part of a cosmic ray
can also be left, as a spike.

In the frame they can be recognized.  The light of a point source has the same profile
along the slit at neighboring wavelengths, but only a few rows are spoiled.  The other
rows then tell how much light there should be.  A real line can also change a few rows
only, for example a line of the host galaxy next to a supernova, but it is never sharper
than the resolution of the spectrograph.  So only changes are repaired that have a
sharper edge than a line can have, or a shape that no sum of lines can have.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from scipy.ndimage import binary_dilation, label, median_filter
from scipy.optimize import nnls

HALF_HEIGHT = 48         # rows on each side of the trace that are fitted, without binning
CORE = 24                # only pixels this close to the trace are restored
LARGEST = 20             # height of the largest group of rows that is left out of a fit
COLUMNS = 51             # the profile is the median of this many columns
SIGNIFICANT = 60.0       # chi square that leaving out the spoiled rows must gain
NEIGHBOR = 16.0          # the same, for the columns next to those
LOSS = 0.03              # fraction of the target's light that must be missing or extra
PROFILE_ERROR = 0.03     # assumed error of the profile, as a fraction
SKY_ERROR = 0.01         # and of the sky
SHARPNESS = 0.31         # largest step between two pixels in a real line, as a fraction
#                          of its depth, for a FWHM of 0.7 times 1.5 arcsec (4.9 pixels)
SHARPER = 3.0            # times the noise that a step must be larger than that
LINE = 4.5               # FWHM of the narrowest real line, in pixels
SHAPE_ERROR = 0.05       # assumed error of the shape of a feature, as a fraction of it
MISFIT = 2.0             # how badly real lines must fit it (standard deviations)
LONGEST = 15             # columns; cosmic rays do not spoil more


def _running_median(values, good, size):
    """The running median along the rows, of the good columns only."""
    result = np.zeros_like(values)
    result[:, good] = median_filter(values[:, good], size=(1, size), mode='nearest')
    return result


def _fit(data, profile, weight):
    """Fit scale * profile + sky to each column.

    Returns scale, sky, chi square, and the error of the scale.
    """
    s, sx, sy, sxx, sxy = ((weight * part).sum(axis=0) for part in (
        np.ones_like(data), profile, data, profile ** 2, profile * data))
    det = s * sxx - sx ** 2
    det = np.where(det > 1e-12 * s * sxx, det, np.inf)
    scale, sky = (s * sxy - sx * sy) / det, (sxx * sy - sx * sxy) / det
    chi = (weight * (data - scale * profile - sky) ** 2).sum(axis=0)
    return scale, sky, chi, np.sqrt(s / det)


def _sharpness(change, noise):
    """How many times the noise the steps in change are larger than a line can have."""
    depth = abs(change).max(axis=1, keepdims=True)
    step = abs(np.diff(change, axis=1))
    error = np.hypot(noise[:, 1:], noise[:, :-1])
    return ((step - SHARPNESS * depth) / error).max()


def _misfit(change, noise):
    """How badly the best combination of real lines fits the change in each row.

    It is the sum of any lines, at any place, that are not narrower than LINE, and are
    all up or all down in a row. Returns the excess of chi square, in standard deviations.
    """
    columns = np.arange(change.shape[1])
    centers = np.arange(-LINE, len(columns) + LINE, 0.5)
    lines = np.exp(-4 * np.log(2) * ((columns[:, None] - centers) / LINE) ** 2)
    total = 0
    for row, error in zip(change, np.hypot(noise, SHAPE_ERROR * abs(change).max())):
        total += min(nnls(lines / error[:, None], sign * row / error)[1]
                     for sign in (1, -1)) ** 2
    return (total - change.size) / np.sqrt(2 * change.size)


def _repair_window(data, good, middle, core, largest):
    """Repair the trace at row middle of data. Returns (new data, list of columns)."""
    new, places = data.copy(), []
    outer = np.abs(np.arange(len(data)) - middle) > core
    sky = np.median(data[outer], axis=0)
    light = (data - sky)[~outer].sum(axis=0)
    level = _running_median(light[None], good, COLUMNS)[0]
    usable = good & (level > 0)
    if usable.sum() < 2 * COLUMNS:
        return new, places
    light = np.where(light > 0.3 * level, light, np.maximum(level, 1e-9))
    profile = _running_median((data - sky) / light, usable, COLUMNS)

    # The noise, from the scatter around the profile. Rectifying the frame has made it
    # smaller than that of the counts
    scale, sky = _fit(data, profile, np.ones_like(data))[:2]
    model = scale * profile + sky
    counts = np.maximum(model, 1) + 25.0
    ratio = ((data - model) ** 2 / counts)[:, usable]
    factor = max(np.median(ratio) / 0.455, 0.01)
    variance = (factor * counts + (PROFILE_ERROR * scale * profile) ** 2
                + (SKY_ERROR * sky) ** 2)
    weight = 1 / variance
    scale, sky, chi, _ = _fit(data, profile, weight)

    # Leave out each group of neighboring rows in turn
    best = chi.copy()
    first, last = np.zeros((2, data.shape[1]), dtype=int)
    for size in range(1, largest + 1):
        for start in range(middle - core, middle + core + 2 - size):
            part = weight.copy()
            part[start:start + size] = 0
            left = _fit(data, profile, part)[2]
            # A larger group must be worth it
            better = left + 9 * size < best + 9 * (last - first)
            best[better] = left[better]
            first[better], last[better] = start, start + size
    gain = np.where(usable, chi - best, 0)
    runs, number = label(gain > NEIGHBOR)
    for run in range(1, number + 1):
        columns = np.flatnonzero(runs == run)
        if gain[columns].max() < SIGNIFICANT or len(columns) > LONGEST:
            continue
        strong = columns[gain[columns] > NEIGHBOR]
        rows = np.arange(first[strong].min(), last[strong].max())
        if len(rows) > largest + 1:
            continue
        around = np.arange(max(columns[0] - 2, 0), min(columns[-1] + 3, data.shape[1]))
        around = around[usable[around]]
        part = weight[:, around].copy()
        part[rows] = 0
        scale, sky, left, error = _fit(data[:, around], profile[:, around], part)
        # The other rows must fit, or something else is going on
        if np.median(left) > 4 * len(data):
            continue
        model = scale * profile[:, around] + sky
        change = (data[:, around] - model)[rows]
        noise = np.sqrt(variance[np.ix_(rows, around)])
        if abs(change.sum(axis=0) / level[around]).max() < LOSS:
            continue
        # The error of the profile is the same in neighboring pixels, so it does not matter
        random = factor * counts[np.ix_(rows, around)]
        shape = profile[np.ix_(rows, around)]
        # Each row, and all of them together
        change_of = np.vstack([change, change.sum(axis=0)])
        noise_of = np.sqrt(np.vstack([random, random.sum(axis=0)])
                           + (error * np.vstack([shape, shape.sum(axis=0)])) ** 2)
        if (_sharpness(change_of, noise_of) < SHARPER
                and _misfit(change_of[:-1], noise_of[:-1]) < MISFIT):
            continue
        spoiled = binary_dilation(abs(change) > 3 * noise) & (abs(change) > noise)
        new[np.ix_(rows, around)] = np.where(spoiled, model[rows],
                                             data[np.ix_(rows, around)])
        places.append((around[spoiled.any(axis=0)][0], around[spoiled.any(axis=0)][-1],
                       float((change * spoiled).sum() / level[around].mean()
                             / spoiled.any(axis=0).sum())))
    return new, places


def repair(data, bad, ranges, rows, ybin):
    """Restore the traces at these rows (counted from 1) of a rectified frame.

    ranges are the first and last column of each chip.  Returns the new data, and a list
    of (row, first column, last column, average change as a fraction of the light).
    """
    new, found = data.astype(float), []
    half, core = max(HALF_HEIGHT // ybin, 6), max(CORE // ybin, 3)
    largest = max(LARGEST // ybin, 3)
    for first, last in ranges:
        chip = new[:, first:last]
        good = (bad[:, first:last] == 0).mean(axis=0) > 0.5
        if good.sum() < 2 * COLUMNS:
            continue
        for row in rows:
            # The trace can be tilted
            near = np.arange(max(row - 1 - half, 0), min(row + half, len(data)))
            middle = near[np.argmax(np.median(chip[near][:, good], axis=1))]
            top = middle - half
            if top < 0 or middle + half >= len(data):
                continue
            window = np.s_[top:middle + half + 1]
            chip[window], places = _repair_window(chip[window], good, half, core, largest)
            found += [(row, first + a, first + b, change) for a, b, change in places]
    return new, found
