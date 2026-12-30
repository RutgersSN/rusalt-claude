"""The uncertainty (1 sigma) of the combined spectrum.

It has two parts for each wavelength:

* The noise of the detected light and of the detector, from apall, carried through
  the flux calibration and the average.
* What the exposures disagree by beyond that, measured where they overlap.  In the
  red this is mostly fringing, which is far larger than the noise of a bright target.
  Differences wider than WIDE are not counted: those are flux calibration errors.

Where there is only one spectrum, nothing can be compared.  The noise is then enlarged
as much as at the closest wavelength where that was possible.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d

WIDE = 150.0             # A: exposures may differ by features wider than this
AVERAGE = 200.0          # A: the disagreement is averaged over this range
SPIKE = 5                # pixels: narrower features are not counted
SPIKE_NOISE = 0.29       # variance that is left of noise by a median of SPIKE pixels
SHORTEST = 100           # pixels: a shorter overlap is not used
TELLURIC = 0.2           # part of the telluric absorption that is left, typically


def _smooth(values, there, width):
    """Running mean over width pixels, of the values that are there."""
    weight = uniform_filter1d(there.astype(float), width, mode='constant')
    total = uniform_filter1d(np.where(there, values, 0.0), width, mode='constant')
    return np.divide(total, weight, out=np.zeros(len(values)), where=weight > 1e-6)


def disagreement(step, specs, errors):
    """The extra variance of one spectrum, and where it was measured.

    specs and errors have one row for each spectrum, already scaled to match, with
    NaN where there is no data. step is the size of a pixel (A).
    """
    size = specs.shape[1]
    total, count = np.zeros(size), np.zeros(size)
    for i in range(len(specs)):
        for j in range(i + 1, len(specs)):
            both = np.isfinite(specs[i]) & np.isfinite(specs[j])
            if both.sum() < SHORTEST:
                continue
            first, last = np.where(both)[0][[0, -1]]
            part = slice(first, last + 1)
            there = both[part]
            apart = np.where(there, specs[i, part] - specs[j, part], 0.0)
            apart = median_filter(apart, SPIKE)
            apart -= _smooth(apart, there, int(WIDE / step))
            noise = errors[i, part] ** 2 + errors[j, part] ** 2
            extra = (apart ** 2 - SPIKE_NOISE * noise) / 2
            total[part] += np.where(there, extra, 0.0)
            count[part] += there
    measured = count > 0
    extra = np.divide(total, count, out=np.zeros(size), where=measured)
    extra = _smooth(extra, measured, int(AVERAGE / step))
    return np.where(measured, np.maximum(extra, 0.0), 0.0), measured


def noise_only(specs, errors):
    """The part of the uncertainty of the average that is noise, without the rest."""
    there = np.isfinite(specs) & np.isfinite(errors)
    n = there.sum(axis=0).astype(float)
    noise = np.where(there, errors ** 2, 0.0).sum(axis=0)
    return np.sqrt(np.divide(noise, n ** 2, out=np.full(len(n), np.nan), where=n > 0))


def signal_to_noise(flux, error, noise, pixels):
    """The median signal to noise ratio of a resolution element of so many pixels.

    pixels has the size of the element at each wavelength. Only the noise averages out
    over an element. The rest of the uncertainty, such as fringes, residuals and
    interpolated pixels, is about the same in neighbouring pixels, so it stays. In our
    test data this agrees with how much overlapping exposures differ, while dividing all
    of the uncertainty by the square root of pixels makes it up to 3 times too small.
    """
    known = np.isfinite(flux) & np.isfinite(error) & np.isfinite(noise)
    known &= (error > 0) & np.isfinite(pixels)
    if not known.any():
        return None
    noise = np.minimum(noise[known], error[known])
    left = error[known] ** 2 - noise ** 2 * (1 - 1 / np.maximum(pixels[known], 1))
    return float(np.median(flux[known] / np.sqrt(left)))


def combine(step, specs, errors):
    """The uncertainty of the average of the spectra, and a line of text about it.

    It is NaN where there is no spectrum.
    """
    there = np.isfinite(specs) & np.isfinite(errors)
    n = there.sum(axis=0)
    covered = n > 0
    noise = np.where(there, errors ** 2, 0.0).sum(axis=0)
    one = np.divide(noise, n, out=np.zeros(len(n)), where=covered)
    extra, measured = disagreement(step, specs, errors)
    if not measured.any():
        text = ('from the noise only, because there are no overlapping spectra to '
                'compare')
    else:
        # How many times larger than the noise, taken from the closest pixel
        width = int(AVERAGE / step)
        typical = _smooth(one, covered, width)
        larger = np.divide(extra, typical, out=np.zeros(len(n)),
                           where=measured & (typical > 0))
        pixels = np.arange(len(n))
        known = pixels[measured]
        after = np.clip(np.searchsorted(known, pixels), 0, len(known) - 1)
        before = np.clip(after - 1, 0, None)
        closest = np.where(abs(known[after] - pixels) < abs(known[before] - pixels),
                           known[after], known[before])
        extra = np.where(measured, extra, larger[closest] * typical)
        text = 'from the noise and from how much the exposures disagree'
    variance = np.divide(noise + n * extra, n.astype(float) ** 2,
                         out=np.full(len(n), np.nan), where=covered)
    return np.sqrt(variance), text
