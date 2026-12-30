"""Scale spectra to match where they overlap, before they are combined.

The light that a slit loses differs from one exposure to the next, but it is the same
for the three chips of an exposure.  So each exposure has one factor, and each chip a
small one of its own, for what the flux calibration leaves.

For a faint target the overlaps say little about the factors.  Each one is therefore
also held near 1, by about as much as exposures (EXPOSURE) and chips (CHIP) normally
differ.  That does not matter for a bright target, whose overlaps decide.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np

EXPOSURE = 0.15          # typical difference between exposures (0.15 is 15%)
CHIP = 0.02              # and between the chips of one exposure
BLOCK = 50               # pixels that are averaged
OUTLIER = 2.0            # blocks further off than this many errors count less


def average(values, errors, n):
    """Average the overlap of two spectra in n blocks, with the same weights."""
    weights = [1 / part for part in np.array_split((errors ** 2).sum(axis=0), n)]
    means = np.array([[(w * part).sum() / w.sum() for w, part in
                       zip(weights, np.array_split(v, n))] for v in values])
    sigmas = np.array([[np.sqrt((w ** 2 * part ** 2).sum()) / w.sum() for w, part in
                        zip(weights, np.array_split(e, n))] for e in errors])
    return means, sigmas


def overlaps(specs, errors):
    """The pairs of spectra that overlap, with their averaged flux and errors."""
    pairs = []
    for i in range(len(specs)):
        for j in range(i + 1, len(specs)):
            both = (specs[i] != 0) & (specs[j] != 0) & (errors[i] > 0) & \
                (errors[j] > 0)
            if both.sum() >= BLOCK:
                n = both.sum() // BLOCK
                pairs.append((i, j) + average(specs[[i, j]][:, both],
                                              errors[[i, j]][:, both], n))
    return pairs


def compare(flux, sigma):
    """How much brighter the first of two spectra is (a fraction), and the weight.

    The weight is 1 / error^2. It is close to 0 if there is no flux to compare.
    """
    difference, error = flux[0] - flux[1], np.hypot(*sigma)
    # A smooth spectrum, so that the noise is not taken for flux
    x = np.linspace(-1, 1, flux.shape[1])
    order = min(2, len(x) - 1)
    smooth = np.polyval(np.polyfit(x, flux.mean(axis=0), order, w=1 / error), x)
    ratio, trust = 0.0, np.ones(len(x))
    for _ in range(20):
        w = trust / error ** 2
        ratio = (w * smooth * difference).sum() / (w * smooth ** 2).sum()
        off = abs(difference - ratio * smooth) / error
        # Sky residuals and calibration errors extend over many pixels, so the
        # errors can be too small
        off /= max(1.0, 1.48 * np.median(off))
        trust = np.minimum(1, OUTLIER / np.maximum(off, 1e-9))
    left = (difference - ratio * smooth) / error
    larger = max(1.0, (trust * left ** 2).sum() / max(len(x) - 1, 1))
    return ratio, (w * smooth ** 2).sum() / larger


def factors(specs, errors, exposures):
    """Return the factor for each spectrum, and its uncertainty (a fraction).

    specs and errors have one row per spectrum on the same wavelengths, with flux 0
    where there is no data.  exposures says which exposure each spectrum is from.
    The factors have a (geometric) mean of 1.
    """
    names = sorted(set(exposures))
    n, size = len(names), len(names) + len(specs)
    # The logarithm of a factor is that of its exposure plus that of its chip
    terms = np.zeros((len(specs), size))
    for k, name in enumerate(exposures):
        terms[k, [names.index(name), n + k]] = 1
    held = np.diag([1 / EXPOSURE ** 2] * n + [1 / CHIP ** 2] * len(specs))
    pairs = overlaps(np.asarray(specs), np.asarray(errors))
    x = np.zeros(size)
    for _ in range(50):
        matrix, vector = held.copy(), np.zeros(size)
        p = np.exp(terms @ x)
        for i, j, flux, sigma in pairs:
            scale = p[[i, j]][:, None]
            ratio, weight = compare(flux * scale, sigma * scale)
            change = terms[i] - terms[j]
            matrix += weight * np.outer(change, change)
            vector += weight * change * (change @ x - np.clip(ratio, -0.5, 0.5))
        new = np.linalg.solve(matrix, vector)
        moved, x = abs(new - x).max(), new
        if moved < 1e-6:
            break
    terms -= terms.mean(axis=0)
    error = np.sqrt(np.einsum('ij,jk,ik->i', terms, np.linalg.inv(matrix), terms))
    return np.exp(terms @ x), error
