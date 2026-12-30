"""Python 3 versions of the PySALT saltspec tasks the pipeline still needs:
specsens and speccal.

The formulas are those of the PySALT copy supplied with the pipeline
(Copyright (c) 2009, South African Astronomical Observatory; see
LICENSE.pysalt).  They work on arrays instead of ascii files.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from scipy import linalg, optimize

STDZP = 3.68e-20              # flux for AB magnitude 0, erg/s/cm2/Hz
C_ANGSTROM = 2.99792458e18    # speed of light, Angstrom/s


# --- specsens ----------------------------------------------------------------

def boxcar_smooth(wave, flux, width):
    """Smooth over width Angstrom, leaving the ends as they are."""
    kw = int(width / np.diff(wave).mean())
    if kw % 2 == 0:
        kw += 1
    smoothed = flux.copy()
    if kw > 1:
        smoothed[kw // 2:-(kw // 2)] = np.convolve(
            flux, np.ones(kw) / kw, mode='valid')
    return smoothed


def smooth_curve(x, y, nugget, xnew, theta0=1e-2, theta_range=(1e-4, 0.1)):
    """Gaussian-process fit, as the old scikit-learn GaussianProcess did it.

    That class was removed from scikit-learn, and its replacement uses a
    different formula.  This keeps the original: constant mean, squared
    exponential correlation, inputs scaled to zero mean and unit variance, and
    theta chosen by maximum likelihood within theta_range.
    """
    xm, xs, ym, ys = x.mean(), x.std(), y.mean(), y.std()
    xn, yn = (x - xm) / xs, (y - ym) / ys
    dist2 = (xn[:, None] - xn[None, :]) ** 2
    n = len(xn)

    def solve(theta):
        """Generalised least squares for one correlation length."""
        corr = np.exp(-theta * dist2)
        corr[np.diag_indices(n)] = 1.0 + nugget
        chol = linalg.cholesky(corr, lower=True)
        ft = linalg.solve_triangular(chol, np.ones(n), lower=True)
        yt = linalg.solve_triangular(chol, yn, lower=True)
        beta = (ft @ yt) / (ft @ ft)
        rho = yt - ft * beta
        return chol, beta, rho

    def cost(logtheta):
        """Log of the reduced likelihood, to be minimised."""
        try:
            chol, _, rho = solve(10.0 ** float(logtheta))
        except linalg.LinAlgError:
            return np.inf
        logdet = 2.0 / n * np.log(np.diag(chol)).sum()
        return np.log((rho ** 2).sum() / n) + logdet

    bounds = np.log10(theta_range)
    grid = np.linspace(bounds[0], bounds[1], 13)
    best = int(np.argmin([cost(t) for t in grid]))
    res = optimize.minimize_scalar(
        cost, method='bounded', options={'xatol': 1e-3},
        bounds=(grid[max(best - 1, 0)], grid[min(best + 1, len(grid) - 1)]))
    theta = 10.0 ** (res.x if res.fun < cost(grid[best]) else grid[best])

    chol, beta, rho = solve(theta)
    gamma = linalg.solve_triangular(chol.T, rho, lower=False)
    d2 = ((np.asarray(xnew) - xm) / xs)[:, None] - xn[None, :]
    return ym + ys * (beta + np.exp(-theta * d2 ** 2) @ gamma)


def read_standard(stdfile):
    """The wavelengths and fluxes (erg/s/cm2/A) in the table of a standard star."""
    wave, mag = np.loadtxt(stdfile, usecols=(0, 1), unpack=True)
    return wave, STDZP * 10 ** (-0.4 * mag) * C_ANGSTROM / wave ** 2


def sensitivity(wave, flux, err, stdfile, extfile, airmass, exptime, thresh=10):
    """Sensitivity curve (counts/s/A per erg/s/cm2/A) from a standard star."""
    stdwave, stdflux = read_standard(stdfile)
    extwave, extmag = np.loadtxt(extfile, usecols=(0, 1), unpack=True)

    # smooth the observed star to the sampling of the standard's table
    flux = boxcar_smooth(wave, flux, np.diff(stdwave).mean())

    extinction = 10 ** (-0.4 * airmass * np.interp(wave, extwave, extmag))
    sens = (flux / extinction / exptime / np.diff(wave).mean() /
            np.interp(wave, stdwave, stdflux))

    # drop points far from the median, then smooth
    med = np.median(sens)
    mask = abs(sens - med) < thresh * np.median(abs(sens - med))
    mask &= sens > 0
    dy = err[mask] / (flux[mask] / sens[mask])
    return smooth_curve(wave[mask], sens[mask], (dy / sens[mask]) ** 2, wave)


# --- speccal -----------------------------------------------------------------

EDGE = 40                # points at an end of a curve that give its slope there
REACH = 60.0             # a curve is continued at most this far, in Angstrom


def curve_at(wave, senswave, sens):
    """The sensitivity curve at wave, continued with the same slope past its ends.

    Curves saved by older versions end 40 points before the spectrum does. The
    sensitivity falls so steeply at 3500 A that using its last value there makes the
    flux up to 20% too low.
    """
    curve = np.interp(wave, senswave, sens)
    for end, inside in ((0, slice(0, EDGE)), (-1, slice(-EDGE, None))):
        beyond = wave < senswave[0] if end == 0 else wave > senswave[-1]
        if beyond.any() and (sens[inside] > 0).all():
            slope = np.polyfit(senswave[inside] - senswave[end],
                               np.log(sens[inside]), 1)[0]
            distance = np.clip(wave[beyond] - senswave[end], -REACH, REACH)
            curve[beyond] = sens[end] * np.exp(slope * distance)
    return curve


def flux_calibrate(wave, flux, err, senswave, sens, extfile, airmass, exptime):
    """Return the flux-calibrated spectrum and its error."""
    extwave, extmag = np.loadtxt(extfile, usecols=(0, 1), unpack=True)
    extinction = 10 ** (-0.4 * airmass * np.interp(wave, extwave, extmag))
    scale = (extinction * exptime * np.diff(wave).mean() *
             curve_at(wave, senswave, sens))
    return flux / scale, err / scale
