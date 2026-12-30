"""Use the wavelength solutions made by the SALT (MIDAS-based) RSS pipeline.

SALT delivers science frames that are already on a linear wavelength scale
(``mbxgpP*_wr.fits``) but leaves standard stars in original pixels.  The solutions
themselves are in ``wavelength_solutions_nm_spec_ls_img.json``, one per
instrument setting, so the standard can be put on exactly the same scale.

A solution has two parts (x and y are pixels counted from 0):

* ``w_coef``: Legendre coefficients giving the wavelength along the centre
  row.  Their domain runs from the first to the last arc line used (``pm``).
* ``z_coef``: a polynomial z(y) giving the slit curvature.

        wavelength(x, y) = Legendre(x) + z(y) - z(y_centre)

* ``zx_coef``: only in our own solutions (arcwave.py). More polynomials like z(y).
  The first is multiplied by the position along the frame, from -1 to 1, the second
  by its square, and they are added. SALT takes the curvature to be the same at all
  wavelengths.

Each row is then linearly interpolated onto NAXIS1 equal steps between
``w_min`` and ``w_max``.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import json
import os
import re
from glob import glob

import numpy as np
from astropy.io import fits
from numpy.polynomial import legendre, polynomial

import runlog

# Unbinned-by-SALT CCD gap positions (first, last pixel) for each x binning,
# used when there is no ccd_gaps_*.json next to the data.
DEFAULT_GAPS = {1: ((2034, 2157), (4184, 4301)),
                2: ((1017, 1078), (2092, 2150)),
                4: ((503, 541), (1043, 1077))}
# Copies of SALT's bad pixel masks
BAD_PIXELS = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'data', 'bpm')
# Our additions to them, and the rows of the frames that these were measured in
EXTRA_BAD = os.path.join(BAD_PIXELS, 'bad_pixels_additional_2x4.txt')
EXTRA_ROWS = 1026
# First dead column at the red end of chip 3, for 2-pixel binning
CHIP3_EDGE = 3167

SETTING = re.compile(r'^(?P<mode>[A-Z]+)(?P<xbin>\d)x(?P<ybin>\d)'
                     r'(?P<optics>.*?)(?P<grating>P[CG]\d{4})'
                     r'GA(?P<ga>[\d.]+)CA(?P<ca>[\d.]+?)(?:BV(?P<block>\d+))?$')


class WaveError(Exception):
    """No usable wavelength solution."""


def binning(header):
    """Binning of a frame in x (wavelength) and y (along the slit)."""
    xbin, ybin = header['CCDSUM'].split()[:2]
    return int(xbin), int(ybin)


def _load(pattern, folders):
    """Yield (filename, contents) for the JSON files matching pattern."""
    for folder in folders:
        for name in sorted(glob(os.path.join(folder, pattern))):
            with open(name) as fin:
                yield name, json.load(fin)


def load_solutions(folders):
    """Return a list of solutions, each a dict with its setting added."""
    found = []
    for name, contents in _load('wavelength_solutions_*.json', folders):
        for key, sol in contents['solutions'].items():
            match = SETTING.match(key)
            if match is None:
                runlog.say('WARNING: cannot read the setting name ' + key)
                continue
            found.append(dict(sol, key=key, file=name,
                              night=str(contents.get('obs_date', '')),
                              setting=match.groupdict()))
    return found


def _same_setting(setting, header):
    """Does a solution's setting match a frame's header?"""
    # GRTILT and CAMANG are the commanded angles, which repeat exactly.
    # GR-ANGLE and AR-ANGLE are encoder readings and vary slightly.
    xbin, ybin = binning(header)
    return (int(setting['xbin']) == xbin and int(setting['ybin']) == ybin and
            setting['grating'] == header['GRATING'].strip() and
            abs(float(setting['ga']) - float(header['GRTILT'])) < 0.01 and
            abs(float(setting['ca']) - float(header['CAMANG'])) < 0.01)


def find_solution(header, solutions, npix):
    """Pick the solution for a frame.

    The setting (binning, grating, grating angle, camera angle) must match.
    If several do, prefer the frame's own block, then the closest night, then
    the closest block.
    """
    good = [s for s in solutions
            if _same_setting(s['setting'], header) and s['n'] == npix]
    if not good:
        raise WaveError(
            'no wavelength solution for %s, grating angle %s, camera angle %s, '
            'binning %s. A solution for another angle cannot be used.' % (
                header['GRATING'].strip(), header['GRTILT'], header['CAMANG'],
                header['CCDSUM'].strip()))
    night = night_of(header)
    block = int(str(header.get('BVISITID', 0)).strip() or 0)

    def distance(sol):
        """Nights, then blocks, between a solution and the frame."""
        dnight = abs(days(sol['night']) - days(night))
        return dnight, abs(int(sol['setting']['block'] or 0) - block)
    return min(good, key=distance)


def night_of(header):
    """The night (yyyymmdd) of a frame.

    The sorting stage takes it from the file's name. DATE-OBS is in UTC, so it
    can change during the night.
    """
    return header.get('NIGHT') or header['DATE-OBS'].replace('-', '')


def days(yyyymmdd):
    """A yyyymmdd date as a number of days, to compare nights."""
    try:
        return np.datetime64('%s-%s-%s' % (yyyymmdd[:4], yyyymmdd[4:6],
                                           yyyymmdd[6:8])).astype(int)
    except ValueError:
        return 0


def pixel_to_wave(sol, x, y, ny):
    """Wavelength of pixel (x, y), counting from 0, in a frame of ny rows."""
    lo, hi = min(sol['pm']), max(sol['pm'])
    wave = legendre.legval(2.0 * (np.asarray(x) - lo) / (hi - lo) - 1.0,
                           sol['w_coef'])
    rows = np.array([y, (ny - 1) // 2], dtype=float)
    z = polynomial.polyval(rows, sol['z_coef'])
    wave = wave + z[0] - z[1]
    along = 2.0 * np.asarray(x) / (sol['n'] - 1) - 1.0
    for power, coef in enumerate(sol.get('zx_coef', []), 1):
        z = polynomial.polyval(rows, coef)
        wave = wave + along ** power * (z[0] - z[1])
    return wave


def output_grid(sol):
    """Return the first wavelength and the step of the rectified frame."""
    return sol['w_min'], (sol['w_max'] - sol['w_min']) / (sol['n'] - 1)


def rectify(data, sol):
    """Put a frame in original pixels on the solution's linear wavelength scale."""
    ny, nx = data.shape
    w1, dw = output_grid(sol)
    grid = w1 + dw * np.arange(nx)
    x = np.arange(nx)
    out = np.zeros((ny, nx), dtype=np.float32)
    for y in range(ny):
        out[y] = np.interp(grid, pixel_to_wave(sol, x, y, ny), data[y],
                           left=0.0, right=0.0)
    return out


def chip_gaps(xbin, folders):
    """CCD gaps as ((first, last), (first, last)) in original pixels."""
    for _, contents in _load('ccd_gaps_*.json', folders):
        for section in ('wrk', 'db'):
            for key, gaps in contents.get(section, {}).items():
                if int(key.split('x')[0]) == xbin:
                    return tuple((gaps[i]['x0'], gaps[i]['x1'])
                                 for i in ('1', '2'))
    return DEFAULT_GAPS[xbin]


def dead_columns(sol, ny, xbin, folders):
    """Columns of the rectified frame to mask: the two gaps and the red edge.

    The gaps are curved after rectification.  As in the old pipeline, each is
    widened to a straight strip that covers it in the rows around the target.
    """
    w1, dw = output_grid(sol)
    rows = (ny // 4, ny // 2, 3 * ny // 4)
    strips = []
    for first, last in chip_gaps(xbin, folders):
        lo = min(pixel_to_wave(sol, first, y, ny) for y in rows)
        hi = max(pixel_to_wave(sol, last, y, ny) for y in rows)
        strips.append(slice(int(np.floor((lo - w1) / dw)),
                            int(np.ceil((hi - w1) / dw)) + 1))
    edge = min(pixel_to_wave(sol, CHIP3_EDGE * 2 // xbin, y, ny) for y in rows)
    strips.append(slice(int(np.floor((edge - w1) / dw)), None))
    return strips


def filled_gaps(data):
    """Find the columns to mask in a _wr frame without knowing its solution.

    SALT fills the chip gaps by linear interpolation, so there the flux has no
    noise. Returns None if there are not two such strips.
    """
    ny, nx = data.shape
    bend = np.abs(np.diff(data[ny // 4:3 * ny // 4 + 1], 2, axis=1))
    smooth = np.where((bend < 0.02 * np.median(bend)).mean(axis=0) > 0.5)[0]
    runs = np.split(smooth, np.where(np.diff(smooth) > 3)[0] + 1)
    # leave out the blank ends of the frame
    runs = [r for r in runs if len(r) > nx // 160 and
            nx // 10 < r[0] and r[-1] < 9 * nx // 10]
    if len(runs) != 2:
        return None
    # Widened for the curvature, to match dead_columns
    strips = [slice(max(r[0] - nx // 300, 0), r[-1] + nx // 450) for r in runs]
    return strips + [slice(nx - nx // 200, None)]


def solution_from_wr(filename, folders=()):
    """Work out the solution from a science _wr frame alone.

    Its header gives the wavelengths of the first and last pixel, and the edges of
    the two filled chip gaps, whose pixels are known, give four more points in
    every row.  A cubic through these, with a quadratic slit curvature, is within
    1.5 A of SALT's solution everywhere and 0.3 A typically (PG0900).
    """
    with fits.open(filename) as hdul:
        header = hdul[0].header
        data = hdul['SCI'].data.astype(np.float64)
        w1, dw = hdul['SCI'].header['CRVAL1'], hdul['SCI'].header['CDELT1']
    ny, nx = data.shape
    xbin, ybin = binning(header)
    middle = (ny - 1) // 2
    strips = filled_gaps(data)
    if strips is None:
        raise WaveError('the chip gaps could not be found in ' + filename)
    bend = np.abs(np.diff(data, 2, axis=1))
    limit = 0.01 * np.median(bend)
    points = []                          # pixel, row, wavelength
    for strip, (first, last) in zip(strips, chip_gaps(xbin, folders)):
        start = max(strip.start - 60, 0)
        for y in range(ny // 20, ny - ny // 20):
            # The gap is the longest straight piece of the row
            noisy = np.where(bend[y, start:strip.stop + 60] >= limit)[0]
            if len(noisy) < 2:
                continue
            longest = np.diff(noisy).argmax()
            left, right = start + noisy[longest:longest + 2] + 1
            if right - left > 0.6 * (last - first):
                # SALT's interpolation makes the piece about a pixel longer
                points += [(first, y, w1 + dw * (left - 0.5)),
                           (last, y, w1 + dw * (right + 0.5))]
    if len(points) < ny:
        raise WaveError('the chip gaps could not be measured in ' + filename)
    x, y, wave = np.array(points).T
    # The ends of the centre row are exact, so they get a very large weight
    x = np.append(x, [0, nx - 1])
    y = np.append(y, [middle, middle]) - middle
    wave = np.append(wave, [w1, w1 + dw * (nx - 1)])
    weight = np.ones(len(x))
    weight[-2:] = 1000
    terms = np.column_stack([legendre.legvander(2 * x / (nx - 1) - 1, 3),
                             y / ny, (y / ny) ** 2])
    good = np.ones(len(x), dtype=bool)
    for _ in range(4):
        fit = np.linalg.lstsq((terms * weight[:, None])[good],
                              (wave * weight)[good], rcond=None)[0]
        off = np.abs(wave - terms @ fit)
        good = off <= 3 * np.sqrt(np.mean(off[good] ** 2)) + dw / 10
        good[-2:] = True
    if good.mean() < 0.7 or np.sqrt(np.mean(off[good] ** 2)) > 2 * dw:
        raise WaveError('the chip gaps do not fit together in ' + filename)
    slope, curve = fit[4] / ny, fit[5] / ny ** 2
    return {'w_coef': list(fit[:4]), 'pm': [0, nx - 1], 'n': nx,
            'z_coef': [0.0, slope - 2 * curve * middle, curve],
            'w_min': w1, 'w_max': w1 + dw * (nx - 1), 'reference': '',
            'key': 'from ' + os.path.basename(filename).split('_')[0],
            'file': filename,
            'night': night_of(header),
            'setting': {'xbin': xbin, 'ybin': ybin,
                        'grating': header['GRATING'].strip(),
                        'ga': header['GRTILT'], 'ca': header['CAMANG'],
                        'block': str(header.get('BVISITID', 0)).strip()}}


def find_in_wr(header, wrfiles, npix, folders=()):
    """Like find_solution, but from science _wr frames instead of SALT's file."""
    solutions = []
    for filename in wrfiles:
        other = fits.getheader(filename)
        if str(other.get('OBSTYPE', '')).strip() == 'OBJECT' and \
                all(other.get(key) == header.get(key) for key in
                    ('CCDSUM', 'GRATING', 'GRTILT', 'CAMANG')):
            try:
                solutions.append(solution_from_wr(filename, folders))
            except WaveError as error:
                runlog.say('  WARNING: %s' % error)
    return find_solution(header, solutions, npix)


def gain_corrections(header, folders):
    """SALT's amplifier corrections for this setting, if there are any.

    SALT multiplies the matching science frames (``_ag`` in the name) by these,
    so the standard star needs them too.
    """
    for _, contents in _load('auto_gain_correct_*.json', folders):
        for section in ('wrk', 'db'):
            for key, amps in contents.get(section, {}).items():
                match = SETTING.match(key)
                if match is None:
                    continue
                optics = (header['GAINSET'].strip()[:2] +
                          header['ROSPEED'].strip()[:2] +
                          header['FILTER'].strip())
                if (_same_setting(match.groupdict(), header) and
                        match['optics'] == optics):
                    return amps
    return []


def apply_gain(data, amps):
    """Multiply each amplifier's columns by its correction, in place."""
    for amp in amps:
        data[:, amp['x0']:amp['x1']] *= amp['correction']


def extra_bad_pixels(header, shape):
    """Our own additions to SALT's bad pixel mask, as a mask of this shape.

    They were measured in frames binned 2x4. For another binning along the slit the
    rows are scaled. There are none for other binnings in wavelength.
    """
    mask = np.zeros(shape, dtype=bool)
    xbin, ybin = binning(header)
    if xbin != 2 or shape[0] != EXTRA_ROWS * 4 // ybin:
        return mask
    for x, first, last in np.loadtxt(EXTRA_BAD, dtype=int, ndmin=2):
        mask[first * 4 // ybin:-(-(last + 1) * 4 // ybin), x] = True
    return mask


def bad_pixels(header, shape, folders):
    """SALT's bad pixel mask and our additions to it, as two masks.

    Without SALT's mask next to the data (quicklook data have none), the copy that
    comes with the pipeline is used, if there is one for this binning.
    """
    name = 'mRSSBpm%dx%d.fits' % binning(header)
    paths = [os.path.join(folder, name) for folder in folders]
    paths.append(os.path.join(BAD_PIXELS, name + '.gz'))
    for path in paths:
        if os.path.exists(path):
            with fits.open(path) as hdul:
                salt = [h.data for h in hdul if h.data is not None][0] > 0
            break
    else:
        runlog.say("WARNING: %s not found, SALT's bad pixels are left as they are" %
                   name)
        salt = np.zeros(shape, dtype=bool)
    return salt, extra_bad_pixels(header, shape) & ~salt


def interpolate_over(data, mask):
    """Replace the masked pixels by interpolating along each row, in place."""
    x = np.arange(data.shape[1])
    for y in np.where(mask.any(axis=1))[0]:
        good = ~mask[y] & (data[y] != 0)
        bad = mask[y] & (data[y] != 0)
        if good.any():
            data[y, bad] = np.interp(x[bad], x[good], data[y, good])


def replace_bad_pixels(data, header, folders):
    """Interpolate over SALT's bad pixels and ours, in a frame in original pixels."""
    salt, extra = bad_pixels(header, data.shape, folders)
    interpolate_over(data, salt | extra)


def replace_extra_in_wr(data, header, sol, folders, margin=0):
    """Interpolate over our additions to the bad pixels in SALT's _wr frame.

    SALT has already interpolated over its own bad pixels there. Those that touch one of
    ours were filled with its wrong value, so they are replaced too. sol is the solution
    of the frame, and margin is how many pixels it may be off.
    """
    if not extra_bad_pixels(header, data.shape).any():
        return
    salt, mask = bad_pixels(header, data.shape, folders)
    for _ in range(data.shape[1]):
        # grow along the rows, through SALT's bad pixels only
        beside = np.zeros_like(mask)
        beside[:, 1:] |= mask[:, :-1]
        beside[:, :-1] |= mask[:, 1:]
        grown = mask | (beside & salt)
        if (grown == mask).all():
            break
        mask = grown
    mask = rectify(mask.astype(float), sol) > 0
    for _ in range(margin):
        wider = mask.copy()
        wider[:, 1:] |= mask[:, :-1]
        wider[:, :-1] |= mask[:, 1:]
        mask = wider
    interpolate_over(data, mask)
