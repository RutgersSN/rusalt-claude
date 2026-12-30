"""Work out the wavelength solution of an arc, without asking anything.

This is for frames that SALT's pipeline has not calibrated, such as the "fast"
data that are there right after an observation.

1. A first guess comes from a model of the spectrograph (the grating equation and
   the optics of the camera), which needs only the header, and is within about 4 A
   for the gratings in GRATINGS. A solution of the same grating and angles from
   another night is used instead if the model does not work, or for other gratings.
2. The guess is shifted, and stretched a little, until the lines of the arc fall on
   those in the list of its lamp.
3. The matched lines give a smooth correction to the guess. Where there are no lines,
   it is held close to the shape of the guess.
4. The same lines are followed along the slit, which gives its curvature. It is not
   the same at all wavelengths, so it has more parts, zx_coef (see saltwave.py).

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import os

import numpy as np
from astropy.io import fits
from numpy.polynomial import legendre
from scipy.ndimage import median_filter, percentile_filter
from scipy.optimize import least_squares
from scipy.signal import find_peaks

import saltwave
import skywave

HERE = os.path.dirname(os.path.realpath(__file__))
LINES = os.path.join(HERE, 'data', 'lines')

# The line list of each lamp. SALT's neon lamp also shows argon.
LAMPS = {'Ne': 'NeAr', 'Ar': 'Ar', 'Xe': 'Xe', 'CuAr': 'CuAr', 'ThAr': 'ThAr',
         'HgAr': 'HgAr'}

# The model of the spectrograph, fitted to 23 solutions of SALT from November 2026
FOCAL = 328.738                   # focal length of the camera (mm)
CENTRE = 0.022                   # optical axis from the middle of the detector (mm)
DISTORTION = (-0.00031, 0.00595)  # of the camera, for (x / 50 mm) and its square
CAMERA = -0.030                  # offset of the camera angle (degrees)
# Offset of the grating angle (degrees), and relative error of the line spacing
GRATINGS = {'PG0700': (-0.8814, 0.00113), 'PG0900': (-0.4320, -0.00296),
            'PG1300': (-0.3133, -0.00008), 'PG2300': (-0.0926, -0.00100)}
OTHER = (-0.4, 0.0)              # a guess for the other gratings
PIXEL = 0.015                    # unbinned pixel (mm)
WIDTH = 6344                     # width of the mosaic (unbinned pixels)

ROWS = 20                        # half the number of rows for the central spectrum
SEARCH = 25.0                    # largest shift of the guess looked for (A)
UNKNOWN_SEARCH = 80.0            # the same, for a grating that is not in GRATINGS
POSITION = 0.1                   # uncertainty of a strong line (pixels)
ORDER = 6                        # order of the Legendre polynomial that is saved


class ArcError(saltwave.WaveError):
    """The arc has no usable solution."""


def read_lines(lamp):
    """The lines of a lamp: wavelength (A, in air), intensity, and if it can be used.

    Lines that are commented out in the list are blended, weak or uncertain. They are
    not used, but they can still spoil a line next to them.
    """
    lamp = lamp.strip()
    if lamp not in LAMPS:
        raise ArcError('there is no line list for the lamp "%s"' % lamp)
    found = []
    with open(os.path.join(LINES, LAMPS[lamp] + '.salt')) as fin:
        for line in fin:
            words = line.lstrip('#').split()
            try:
                wave, strength = float(words[0]), float(words[1])
            except (IndexError, ValueError):
                continue
            if 3000 < wave < 11000:
                found.append((wave, strength, not line.startswith('#')))
    return np.array(sorted(found))


def model_wave(header, x):
    """Wavelength (A) of pixels x, counted from 0, from the header alone."""
    grating = header['GRATING'].strip()
    tilt, camera = float(header['GRTILT']), float(header['CAMANG'])
    offset, spacing = GRATINGS.get(grating, OTHER)
    lines = float(grating[2:])           # per mm
    xbin = saltwave.binning(header)[0]
    mm = ((np.asarray(x) + 0.5) * xbin - WIDTH / 2) * PIXEL - CENTRE
    mm = mm * (1 + DISTORTION[0] * mm / 50 + DISTORTION[1] * (mm / 50) ** 2)
    into = np.radians(tilt + offset)
    out = np.radians(camera + CAMERA) - into + np.arctan(mm / FOCAL)
    return 1e7 / lines * (1 + spacing) * (np.sin(into) + np.sin(out))


def central_spectrum(data):
    """The arc in the middle of the slit, without its background, and its noise."""
    middle = (data.shape[0] - 1) // 2
    flux = np.median(data[middle - ROWS:middle + ROWS + 1], axis=0)
    flux = flux - median_filter(percentile_filter(flux, 20, 101), 51)
    # From differences between pixels, so that faint lines do not count as noise
    noise = 1.4826 * np.median(np.abs(np.diff(flux, 2))) / np.sqrt(6)
    return flux, max(noise, 1e-4 * flux.max(), 1e-6)


def _gaussian(x, y, width):
    """Fit a Gaussian on a constant. Returns centre, sigma and height, or None."""
    top = y.max() - y.min()
    if top <= 0:
        return None
    fit = least_squares(
        lambda p: (p[0] * np.exp(-0.5 * ((x - p[1]) / p[2]) ** 2) + p[3] - y) / top,
        [top, x[np.argmax(y)], width, y.min()], x_scale=[top, 1, 1, top],
        bounds=([0, x[0], 0.3 * width, -np.inf], [np.inf, x[-1], 4 * width, np.inf]))
    return fit.x[1], fit.x[2], fit.x[0]


def find_lines(flux, noise, bad):
    """Measure the lines in a spectrum: an array of centre, FWHM and height.

    bad says which pixels are in a chip gap. Blends that are too wide are left out.
    """
    peaks, info = find_peaks(np.where(bad, 0, flux), height=5 * noise,
                             prominence=5 * noise, width=1)
    if len(peaks) < 3:
        return np.empty((0, 3))
    strong = np.argsort(-info['prominences'])[:15]
    fwhm = np.median(info['widths'][strong])
    half = max(int(round(1.1 * fwhm)), 3)
    found = []
    for peak in peaks:
        x = np.arange(peak - half, peak + half + 1)
        if x[0] < 0 or x[-1] >= len(flux) or bad[x].any():
            continue
        result = _gaussian(x.astype(float), flux[x], fwhm / 2.355)
        if result is not None and abs(result[0] - peak) < 0.5 * fwhm:
            found.append((result[0], 2.355 * result[1], result[2]))
    found = np.array(found).reshape(-1, 3)
    if len(found) < 3:
        return found
    width = np.median(found[:, 1])
    return found[(found[:, 1] < 1.35 * width) & (found[:, 1] > 0.6 * width)]


def _score(guess, lines, step):
    """How well the guessed wavelengths of the peaks fall on lines of the list.

    guess has the peaks along its last axis.
    """
    index = np.clip(np.searchsorted(lines, guess), 1, len(lines) - 1)
    off = np.minimum(np.abs(guess - lines[index - 1]), np.abs(guess - lines[index]))
    return np.exp(-0.5 * (off / step) ** 2)


def align(wave, peaks, lines, step, search):
    """Shift and stretch the guess for the peaks until they are on the lines.

    Returns the shift (A, in the middle), the stretch (A, from the middle to the
    end), the score (1 if all strong peaks are on a line) and that of the best other
    shift, which is as good if the answer is ambiguous.
    """
    order = np.argsort(-peaks[:, 2])[:40]
    centre, half = wave.mean(), np.ptp(wave) / 2
    at = np.interp(peaks[order, 0], np.arange(len(wave)), wave)
    weight = np.log(peaks[order, 2] / peaks[:, 2].min() + 1) + 1
    weight /= weight.sum()
    shifts = np.arange(-search, search + step / 4, step / 4)
    stretches = np.arange(-0.004, 0.0041, 0.0005) * half
    guess = (at + shifts[:, None, None] +
             stretches[:, None] * (at - centre) / half)
    scores = _score(guess, lines, step) @ weight
    # among equally good ones, prefer the smallest change
    scores = scores - 0.05 * np.abs(shifts[:, None] / search) \
        - 0.02 * np.abs(stretches / half / 0.004)
    best = np.unravel_index(np.argmax(scores), scores.shape)
    far = np.abs(shifts - shifts[best[0]]) > 5 * step
    return shifts[best[0]], stretches[best[1]], scores[best], scores[far].max()


def match(peaks, wave, lines, tolerance, fwhm):
    """Pair the peaks with lines: returns indices of both.

    wave is the wavelength of each peak, tolerance and fwhm are in A. A line with
    another one of over a tenth of its strength next to it is not used.
    """
    pairs = {}
    for i, guess in enumerate(wave):
        near = np.where(np.abs(lines[:, 0] - guess) < tolerance)[0]
        near = near[lines[near, 2] > 0]
        if len(near) == 0:
            continue
        j = near[np.argmin(np.abs(lines[near, 0] - guess))]
        beside = np.abs(lines[:, 0] - lines[j, 0]) < 1.2 * fwhm
        beside[j] = False
        if (lines[beside, 1] > 0.1 * lines[j, 1]).any():
            continue
        off = abs(lines[j, 0] - guess)
        if j not in pairs or off < pairs[j][1]:
            pairs[j] = i, off
    return (np.array([i for i, _ in pairs.values()], dtype=int),
            np.array(list(pairs), dtype=int))


# How far the terms of the correction can go (A): constant, slope and so on
FREEDOM = np.array([20.0, 4.0, 1.5, 0.6, 0.3])


def smooth_fit(u, off, sigma):
    """Fit a Legendre series to off(u), held close to zero where there are no data."""
    terms = legendre.legvander(u, len(FREEDOM) - 1) / sigma[:, None]
    left = np.vstack([terms, np.diag(1 / FREEDOM)])
    right = np.append(off / sigma, np.zeros(len(FREEDOM)))
    return np.linalg.lstsq(left, right, rcond=None)[0]


def identify(flux, noise, bad, guess, lamp, search):
    """Fit the wavelengths along the central row, starting from guess.

    Returns the wavelength of each pixel and a dictionary with the details.
    """
    nx = len(flux)
    pixel = np.arange(nx)
    lines = read_lines(lamp)
    peaks = find_lines(flux, noise, bad)
    if len(peaks) < 5:
        raise ArcError('only %d lines were found in the arc' % len(peaks))
    dw = np.median(np.diff(guess))
    fwhm = np.median(peaks[:, 1]) * dw
    usable = lines[lines[:, 2] > 0, 0]
    shift, stretch, score, other = align(guess, peaks, usable, dw, search)
    u = 2 * pixel / (nx - 1) - 1
    wave = guess + shift + stretch * (guess - guess.mean()) / (np.ptp(guess) / 2)
    start = wave
    for tolerance in (3.0, 2.0, 1.0, 0.6, 0.6, 0.6):          # pixels
        i, j = match(peaks, np.interp(peaks[:, 0], pixel, wave), lines,
                     tolerance * dw, fwhm)
        if len(i) < 5:
            raise ArcError('only %d lines of the arc could be identified' % len(i))
        x = peaks[i, 0]
        off = lines[j, 0] - np.interp(x, pixel, start)
        keep = np.ones(len(x), dtype=bool)
        # A line's position is less certain if it is faint
        sigma = dw * np.hypot(POSITION, np.median(peaks[:, 1]) / 2.355 *
                              noise / peaks[i, 2])
        for _ in range(8):
            coef = smooth_fit(2 * x[keep] / (nx - 1) - 1, off[keep], sigma[keep])
            left = off - legendre.legval(2 * x / (nx - 1) - 1, coef)
            scatter = max(1.4826 * np.median(np.abs(left / sigma)[keep]), 0.5)
            new = np.abs(left / sigma) < 3.5 * scatter
            if (new == keep).all() or new.sum() < 5:
                break
            keep = new
        wave = start + legendre.legval(u, coef)
    return wave, {'x': x[keep], 'line': lines[j, 0][keep], 'left': left[keep],
                  'ignored': np.column_stack([x, lines[j, 0], left])[~keep],
                  'missed': np.setdiff1d(usable, lines[j, 0]),
                  'height': peaks[i, 2][keep], 'fwhm': fwhm / dw, 'dw': dw,
                  'peaks': peaks, 'shift': shift, 'stretch': stretch,
                  'score': score, 'other': other,
                  'change': np.array([wave[0] - guess[0], wave[nx // 2] -
                                      guess[nx // 2], wave[-1] - guess[-1]])}


def trace(data, wave, details):
    """Follow the lines along the slit.

    Returns an array of row (from -1 to 1, 0 is the central one), position along
    the frame (from -1 to 1) and offset from the wavelength in the central row (A).
    """
    ny, nx = data.shape
    middle, half = (ny - 1) // 2, max(ny // 128, 2)
    fwhm = details['fwhm']
    window = max(int(round(1.1 * fwhm)), 3)
    pixel = np.arange(nx)
    # Average a few rows. This is quick, and enough against cosmic rays
    rows = {way: np.arange(middle + way * half, ny - 2 * half if way > 0 else 2 * half,
                           way * (2 * half + 1)) for way in (1, -1)}
    blocks = {y: np.median(data[y - half:y + half + 1], axis=0)
              for way in rows for y in rows[way]}
    noise = np.median([1.4826 * np.median(np.abs(np.diff(b, 2))) for b in
                       blocks.values()]) / np.sqrt(6)
    strong = np.argsort(-details['height'])[:25]
    found = []
    for centre, height in zip(details['x'][strong], details['height'][strong]):
        if height < 15 * noise:
            continue
        for way in (1, -1):
            positions = [centre]
            misses = 0
            for y in rows[way]:
                # The lines curve smoothly, so extrapolate from the last rows
                ahead = positions[-1]
                if len(positions) > 3:
                    ahead += (positions[-1] - positions[-4]) / 3
                x = np.arange(int(round(ahead)) - window,
                              int(round(ahead)) + window + 1)
                if x[0] < 0 or x[-1] >= nx:
                    break
                result = _gaussian(x.astype(float), blocks[y][x], fwhm / 2.355)
                if result is None or abs(result[0] - ahead) > 0.3 * fwhm or \
                        result[2] < 0.3 * height:
                    misses += 1
                    positions.append(ahead)
                    if misses > 2:
                        break
                    continue
                misses = 0
                positions.append(result[0])
                at = np.interp([centre, result[0]], pixel, wave)
                found.append(((y - middle) / (ny / 2), 2 * centre / (nx - 1) - 1,
                              at[0] - at[1]))
    return np.array(found).reshape(-1, 3)


def curvature(points, ny):
    """Fit the slit's curvature. Returns z_coef, zx_coef and the rms (A)."""
    t, u, z = points.T
    # Everything is zero in the central row. The terms with u ** 2 are small: they
    # are for chip 3, which is not quite aligned with the others.
    terms = np.column_stack([u ** power * t ** n for power in (0, 1, 2)
                             for n in (1, 2)])
    hold = np.diag([0, 0, 0.1, 0.1, 0.5, 0.5])
    keep = np.ones(len(t), dtype=bool)
    for _ in range(6):
        coef = np.linalg.lstsq(np.vstack([terms[keep], hold]),
                               np.append(z[keep], np.zeros(6)), rcond=None)[0]
        left = z - terms @ coef
        scatter = 1.4826 * np.median(np.abs(left[keep]))
        # Not stricter, or a chip that is a little off would not count at all
        keep = np.abs(left) < max(5 * scatter, 0.6)
    middle, half = (ny - 1) // 2, ny / 2

    def in_rows(slope, bend):
        """A polynomial in rows, counted from 0, instead of t."""
        slope, bend = slope / half, bend / half ** 2
        return [0.0, float(slope - 2 * bend * middle), float(bend)]
    return (in_rows(*coef[:2]), [in_rows(*coef[2:4]), in_rows(*coef[4:])],
            np.std(left[keep]))


def problems(details, nx, known):
    """The reasons not to trust a solution, as a list of sentences."""
    found = []
    x, dw = details['x'], details['dw']
    rms = np.std(details['left']) / dw
    if len(x) < 10:
        found.append('only %d lines were identified' % len(x))
    if rms > 0.4:
        found.append('the lines scatter by %.1f pixels' % rms)
    if details['score'] < 0.5 or details['score'] - details['other'] < 0.2:
        found.append('the pattern of the lines fits the lamp poorly')
    if np.ptp(x) < 0.6 * nx:
        found.append('the lines cover only %.0f%% of the frame' %
                     (100 * np.ptp(x) / nx))
    if known and abs(details['change'][1]) > 10:
        found.append('it is %.0f A from what is expected for these angles' %
                     details['change'][1])
    if details['slit'] is None:
        found.append('the lines could not be followed along the slit')
    return found


def solve(filename, solutions=(), folders=()):
    """The wavelength solution of an arc, in the format of saltwave.py.

    solutions are earlier ones, from any night, that can serve as a first guess.
    Raises ArcError if there is none. An uncertain one has reasons in 'problems'.
    """
    with fits.open(filename) as hdul:
        header = hdul[0].header.copy()
        data = hdul['SCI'].data.astype(float)
    ny, nx = data.shape
    xbin, ybin = saltwave.binning(header)
    pixel = np.arange(nx)
    bad = np.zeros(nx, dtype=bool)
    for first, last in saltwave.chip_gaps(xbin, folders):
        bad[max(first - 2, 0):last + 3] = True
    bad[saltwave.CHIP3_EDGE * 2 // xbin:] = True
    flux, noise = central_spectrum(data)

    known = header['GRATING'].strip() in GRATINGS
    guesses = [('the grating equation', None, known, model_wave(header, pixel))]
    try:
        earlier = saltwave.find_solution(header, list(solutions), nx)
        guesses.insert(1 if known else 0, (
            'the solution of night ' + earlier['night'], earlier, True,
            saltwave.pixel_to_wave(earlier, pixel, (ny - 1) // 2, ny)))
    except saltwave.WaveError:
        pass

    results, errors = [], []
    for name, earlier, sure, guess in guesses:
        try:
            wave, details = identify(flux, noise, bad, guess, header['LAMPID'],
                                     SEARCH if sure else UNKNOWN_SEARCH)
        except ArcError as error:
            errors.append(str(error))
            continue
        points = trace(data, wave, details)
        details.update(points=points, slit=None)
        if len(points) > 50 and len(np.unique(points[:, 1])) > 3 and \
                points[:, 0].min() < -0.4 and points[:, 0].max() > 0.4:
            details['slit'] = curvature(points, ny)
        reasons = problems(details, nx, sure)
        results.append((len(reasons), name, earlier, wave, details, reasons))
        if not reasons:
            break
    if not results:
        raise ArcError('%s: %s' % (os.path.basename(filename), errors[-1]))
    _, name, earlier, wave, details, reasons = min(results, key=lambda r: r[0])
    if details['slit'] is not None:
        z_coef, zx_coef, z_rms = details['slit']
    elif earlier is not None:
        z_coef, zx_coef = earlier['z_coef'], earlier.get('zx_coef', [])
        z_rms = np.nan
    else:
        z_coef, zx_coef, z_rms = [0.0], [], np.nan
    coef = legendre.legfit(2 * pixel / (nx - 1) - 1, wave, ORDER)
    frame = os.path.basename(filename)[:-len('.fits')]
    return {'w_coef': [float(c) for c in coef], 'pm': [0, nx - 1], 'n': nx,
            'z_coef': z_coef, 'zx_coef': zx_coef,
            'w_rms': float(np.std(details['left'])), 'z_rms': float(z_rms),
            'w_min': float(wave[0]), 'w_max': float(wave[-1]),
            'reference': frame, 'key': 'our own, arc ' + frame, 'file': filename,
            'lamp': header['LAMPID'].strip(), 'night': saltwave.night_of(header),
            'guess': name, 'details': details, 'problems': reasons,
            'flux': np.where(bad, np.nan, flux),
            'setting': {'xbin': xbin, 'ybin': ybin,
                        'grating': header['GRATING'].strip(),
                        'ga': header['GRTILT'], 'ca': header['CAMANG'],
                        'block': str(header.get('BVISITID', 0)).strip()}}


def describe(sol):
    """What to tell the user about a solution, as lines of text."""
    details = sol['details']
    lines = details['line']
    text = ['  %s lamp: %d lines from %.0f to %.0f A, rms %.2f A (%.2f pixels)' % (
        sol['lamp'], len(lines), lines.min(), lines.max(), sol['w_rms'],
        sol['w_rms'] / details['dw']),
        '  first guess from %s, changed by %+.1f, %+.1f and %+.1f A at the blue '
        'end, middle and red end' % ((sol['guess'],) + tuple(details['change']))]
    for first, last in ((sol['w_min'], lines.min()), (lines.max(), sol['w_max'])):
        if last - first > 0.12 * (sol['w_max'] - sol['w_min']):
            text.append('  NOTE: there are no lines from %.0f to %.0f A, so the '
                        'wavelengths there are less certain' % (first, last))
    for reason in sol['problems']:
        text.append('  WARNING: ' + reason)
    return text


INK, GREY, LIGHT = '#191919', '#666666', '#e4e4e4'
BLUE, GREEN, ORANGE, RED = '#257de0', '#00b894', '#f47230', '#c62828'


def pyplot(filename):
    """Matplotlib, without a window if the plot goes to a file."""
    import matplotlib
    if filename:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def plot_lines(filename, title, sol):
    """Plot the arc with its identified lines and how far they are from the fit.

    Like plot_slit, this is for skywave.save_and_show.
    """
    plt = pyplot(filename)
    details, flux = sol['details'], np.maximum(sol['flux'], 0)
    nx, lines = sol['n'], details['line']
    pixel = np.arange(nx)
    wave = legendre.legval(2 * pixel / (nx - 1) - 1, sol['w_coef'])
    figure, (top, bottom) = plt.subplots(
        2, 1, sharex=True, figsize=(15, 8), layout='constrained',
        height_ratios=(5, 2))
    # The square root shows faint lines next to strong ones
    top.plot(wave, np.sqrt(flux), color=BLUE, lw=1)
    limit = np.sqrt(np.nanmax(flux))
    top.set_ylim(-0.05 * limit, 1.35 * limit)
    last = -np.inf
    for line, height in sorted(zip(lines, details['height'])):
        level = np.sqrt(height)
        top.plot([line, line], [level + 0.015 * limit, level + 0.04 * limit],
                 color=ORANGE, lw=1.5, label=None if last > 0 else 'identified')
        # Labels must not overlap
        last = max(line, last + 0.0095 * np.ptp(wave))
        top.text(last, level + 0.05 * limit, '%.1f' % line, rotation=90,
                 ha='center', va='bottom', fontsize=7.5, color=INK)
    unused = np.setdiff1d(details['peaks'][:, 0], details['x'])
    height = np.interp(unused, pixel, np.nan_to_num(flux))
    top.plot(np.interp(unused, pixel, wave), np.sqrt(height) + 0.03 * limit, 'v',
             color='none', mec=GREY, ms=5, label='measured, not used')
    missed = details['missed']
    missed = missed[(missed > wave[0]) & (missed < wave[-1])]
    top.plot(missed, np.full(len(missed), -0.025 * limit), '|', color=GREY, ms=7,
             label='in the line list, not used')
    top.legend(frameon=False, loc='upper left', ncols=3)
    top.set_ylabel('square root of the counts')
    top.set_title(title, loc='left', color=INK)

    bottom.axhline(0, color=GREY, lw=1)
    for start, stop in ((wave[0], lines.min()), (lines.max(), wave[-1])):
        bottom.axvspan(start, stop, color=LIGHT, lw=0, zorder=0)
    bottom.plot(lines, details['left'], 'o', color=INK, ms=5,
                label='used: %d lines, rms %.2f A = %.2f pixels' % (
                    len(lines), sol['w_rms'], sol['w_rms'] / details['dw']))
    ignored = details['ignored']
    if len(ignored):
        bottom.plot(ignored[:, 1], ignored[:, 2], 'X', color=RED, ms=8,
                    mec='white', label='outlier, ignored')
    bottom.legend(frameon=False, loc='best', ncols=2,
                  title='grey: beyond the last line, less certain')
    bottom.set_ylabel('line minus fit (A)')
    bottom.set_xlabel('wavelength (A, in air)')
    bottom.set_xlim(wave[0], wave[-1])
    for axis in (top, bottom):
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=GREY)
    skywave.finish_plot(figure, filename)


def _cutouts(axes, data, rectified, sol, waves):
    """Show lines at some wavelengths in 2D, before and after the rectification."""
    ny, nx = data.shape
    w1, dw = saltwave.output_grid(sol)
    centre = saltwave.pixel_to_wave(sol, np.arange(nx), (ny - 1) // 2, ny)
    half = 45
    for column, wave in enumerate(waves):
        before = int(round(np.interp(wave, centre, np.arange(nx))))
        after = int(round((wave - w1) / dw))
        for axis, image, at in ((axes[0][column], data, before),
                                (axes[1][column], rectified, after)):
            start = min(max(at - half, 0), nx - 2 * half)
            part = image[:, start:start + 2 * half]
            good = part[ny // 10:9 * ny // 10]
            low, high = np.percentile(good[good != 0] if (good != 0).any() else
                                      good, (5, 99))
            axis.imshow(part, origin='lower', aspect='auto', cmap='gray_r',
                        vmin=low, vmax=high, interpolation='nearest',
                        extent=(start - at - 0.5, start - at + 2 * half - 0.5,
                                -0.5, ny - 0.5))
            axis.axvline(0, color=ORANGE, lw=1, ls=':')
            axis.tick_params(colors=GREY)
            axis.set_yticklabels([])
        axes[0][column].set_title('%.0f A, original' % wave, fontsize=10,
                                  color=INK)
        axes[1][column].set_title('%.0f A, rectified' % wave, fontsize=10,
                                  color=INK)
        axes[1][column].set_xlabel('pixels from the line')


def _spread(waves, heights, wave, sol, xbin):
    """The strongest line in each third of the frame, not close to its ends."""
    x = np.interp(waves, wave, np.arange(sol['n']))
    clear = (x > 46) & (x < sol['n'] - 46)
    for first, last in saltwave.DEFAULT_GAPS[xbin]:
        clear &= (x < first - 35) | (x > last + 35)
    chosen = []
    for part in range(3):
        inside = clear & (np.floor(3 * x / sol['n']) == part)
        if inside.any():
            index = np.where(inside)[0]
            chosen.append(waves[index[np.argmax(heights[index])]])
    return chosen


def plot_slit(filename, title, sol):
    """Plot the curvature of the slit, what is left after the fit, and lines in 2D."""
    plt = pyplot(filename)
    data = fits.getdata(sol['file'], 'SCI').astype(float)
    ny, nx = data.shape
    details = sol['details']
    wave = legendre.legval(2 * np.arange(nx) / (nx - 1) - 1, sol['w_coef'])
    chosen = _spread(details['line'], details['height'], wave, sol,
                     sol['setting']['xbin'])
    figure, axes = plt.subplots(2, 1 + len(chosen), layout='constrained',
                                squeeze=False, figsize=(5 + 2.7 * len(chosen), 10),
                                width_ratios=[2] + [1] * len(chosen))
    middle = (ny - 1) // 2
    row = details['points'][:, 0] * ny / 2 + middle
    u, offset = details['points'][:, 1:].T
    x = (u + 1) / 2 * (nx - 1)
    fitted = np.zeros(len(row))
    for y in np.unique(row):
        here = row == y
        fitted[here] = saltwave.pixel_to_wave(sol, x[here], y, ny) - \
            saltwave.pixel_to_wave(sol, x[here], middle, ny)
    top, bottom = axes[:, 0]
    y = np.arange(ny)
    for part, colour in enumerate((BLUE, GREEN, ORANGE)):
        inside = np.minimum(np.floor(1.5 * (u + 1)), 2) == part
        if not inside.any():
            continue
        at = x[inside].mean()
        top.plot(offset[inside], row[inside], '.', color=colour, ms=3,
                 label='%.0f-%.0f A' % tuple(np.interp(
                     [part * nx / 3, (part + 1) * nx / 3], np.arange(nx), wave)))
        top.plot([saltwave.pixel_to_wave(sol, at, line, ny) -
                  saltwave.pixel_to_wave(sol, at, middle, ny) for line in y], y,
                 color=colour, lw=1)
        bottom.plot((offset - fitted)[inside], row[inside], '.', color=colour, ms=4)
    top.legend(frameon=False, loc='best', title='lines at', markerscale=3)
    top.set_title(title, loc='left', color=INK)
    top.set_xlabel('offset from the central row (A), with the fit')
    bottom.set_title('what the fit leaves, rms %.2f A' % sol['z_rms'], loc='left',
                     color=INK, fontsize=10)
    bottom.set_xlabel('offset minus fit (A)')
    bottom.axvline(0, color=GREY, lw=1)
    limit = max(1.0, 1.1 * np.percentile(np.abs(offset - fitted), 99))
    bottom.set_xlim(-limit, limit)
    for axis in (top, bottom):
        axis.set_ylabel('row')
        axis.set_ylim(-0.5, ny - 0.5)
        axis.spines[['top', 'right']].set_visible(False)
        axis.tick_params(colors=GREY)
    _cutouts(axes[:, 1:], data, saltwave.rectify(data, sol), sol, chosen)
    skywave.finish_plot(figure, filename)


def plot_sky(filename, title, sol, original, rectified):
    """Plot sky lines of a science frame in 2D, before and after the rectification.

    It is an independent check: they have to be straight, but can have a small shift,
    because the spectrograph bends a little between the frame and its arc.
    Returns False if there are no sky lines to show.
    """
    ny, nx = rectified.shape
    w1, dw = saltwave.output_grid(sol)
    wave = w1 + dw * np.arange(nx)
    xbin = sol['setting']['xbin']
    bad = np.zeros(nx, dtype=int)
    for strip in saltwave.dead_columns(sol, ny, xbin, ()):
        bad[strip] = 1
    sky, good = skywave.sky_spectrum(rectified, np.tile(bad, (ny, 1)))
    flux = sky - median_filter(percentile_filter(sky, 20, 101), 51)
    twave, tflux = skywave.load_template()
    # The strongest lines, at their true wavelengths
    width = max(int(round(6 / (twave[1] - twave[0]))), 1)
    smooth = np.convolve(tflux, np.ones(width) / width, mode='same')
    peaks, info = find_peaks(smooth, distance=2 * width, prominence=1e-3)
    # Emission lines, not the sky between two absorption lines
    inside = (twave[peaks] > wave[0]) & (twave[peaks] < wave[-1]) & \
        (info['prominences'] > 0.3 * smooth[peaks])
    peaks = peaks[inside]
    noise = 1.4826 * np.median(np.abs(np.diff(sky[good], 2))) / np.sqrt(6)
    height = np.array([flux[np.abs(wave - w) < 3].max(initial=0)
                       for w in twave[peaks]])
    seen = height > 15 * noise
    chosen = _spread(twave[peaks][seen], height[seen], wave, sol, xbin)
    if not chosen:
        return False
    plt = pyplot(filename)
    figure, axes = plt.subplots(2, len(chosen), layout='constrained', squeeze=False,
                                figsize=(1.5 + 3 * len(chosen), 10))
    _cutouts(axes, original, rectified, sol, chosen)
    figure.suptitle('%s\nArc solution: rms %.2f A in the middle of the slit%s' % (
        title, sol['w_rms'], ', %.2f A along it' % sol['z_rms']
        if np.isfinite(sol['z_rms']) else ''), x=0.01, ha='left', color=INK)
    skywave.finish_plot(figure, filename)
    return True
