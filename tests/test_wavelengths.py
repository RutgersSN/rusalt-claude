# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Checks that need no IRAF.  Run with:  python -m pytest tests

Set RUSALT_SAMPLE to a folder of SALT product files to also check that our
rectified arcs match the ones SALT delivers.
"""
import os
import sys

import numpy as np
import pytest
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cosmics
import rusalt_claude
import saltcal
import saltwave
import skywave

SAMPLE = os.environ.get('RUSALT_SAMPLE', '')

SOL = {'w_coef': [6000.0, 1400.0, -20.0], 'z_coef': [5970.0, 0.12, -1.17e-4],
       'pm': [100.0, 2900.0], 'n': 3172, 'w_min': 4400.0, 'w_max': 7500.0,
       'night': '20261109', 'reference': 'arc',
       'setting': {'xbin': '2', 'ybin': '4', 'grating': 'PG0900',
                   'ga': '20.0', 'ca': '40.0', 'block': '7'}}


def header(**changes):
    h = fits.Header({'CCDSUM': '2 4', 'GRATING': 'PG0900', 'GRTILT': 20.0,
                     'CAMANG': 40.0, 'DATE-OBS': '2026-11-09',
                     'BVISITID': '7'})
    h.update(changes)
    return h


def test_line_lands_at_its_wavelength_in_every_row():
    ny, nx, line = 1026, 3172, 6123.4
    data = np.array([np.exp(-0.5 * ((saltwave.pixel_to_wave(
        SOL, np.arange(nx), y, ny) - line) / 3.0) ** 2) for y in range(ny)])
    out = saltwave.rectify(data, SOL)
    w1, dw = saltwave.output_grid(SOL)
    grid = w1 + dw * np.arange(nx)
    centre = (out * grid).sum(axis=1) / out.sum(axis=1)
    assert abs(centre - line).max() < 0.02


def test_setting_must_match():
    assert saltwave.find_solution(header(), [SOL], 3172) is SOL
    for change in ({'GRTILT': 21.125}, {'CAMANG': 42.25}, {'CCDSUM': '2 2'},
                   {'GRATING': 'PG1300'}):
        with pytest.raises(saltwave.WaveError):
            saltwave.find_solution(header(**change), [SOL], 3172)


def test_nearest_night_is_preferred():
    other = dict(SOL, night='20261020')
    assert saltwave.find_solution(header(), [other, SOL], 3172) is SOL


def test_calibrating_with_own_sensitivity_returns_the_smoothed_input():
    wave = np.linspace(5000, 6000, 500)
    x = np.linspace(-1, 1, 500)
    curve = 1e18 * (1 + 0.3 * x - 0.2 * x ** 2)
    fit = saltcal.smooth_curve(wave, curve, np.full(500, 1e-6), wave)
    assert abs(fit / curve - 1).max() < 1e-3


def sky_frame(offset, first=6400.0):
    """A frame whose wavelengths are wrong by offset(true wavelength)."""
    twave, tflux = skywave.load_template()
    tflux = gaussian_filter1d(tflux, 6.0 / 2.3548 / (twave[1] - twave[0]))
    wave = first + 0.95 * np.arange(3000)
    row = np.interp(wave, twave + offset(twave), tflux)
    noise = np.random.default_rng(1).normal(0, 0.01 * row.std(), (300, 3000))
    data = row + noise
    data[150] += 5 * row.max()                       # the target
    bpm = np.zeros(data.shape)
    data[:, 1000:1060], bpm[:, 1000:1060] = 0, 1     # a chip gap
    return wave, fits.HDUList([
        fits.PrimaryHDU(), fits.ImageHDU(data, name='SCI', header=fits.Header(
            {'CRVAL1': first, 'CD1_1': 0.95})), fits.ImageHDU(bpm, name='BPM')])


def measured(wave, frame):
    return skywave.measure(wave, *skywave.sky_spectrum(frame['SCI'].data,
                                                       frame['BPM'].data))


@pytest.mark.parametrize('kind, offset', [
    ('linear', lambda w: 0.0 * w), ('shift', lambda w: 0.0 * w - 1.5),
    ('linear', lambda w: 1.5 * (w - 7000) / 1000)])
def test_sky_offsets_are_measured_and_removed(kind, offset):
    wave, frame = sky_frame(offset)
    points = measured(wave, frame)
    assert len(points) > 10
    assert abs(points[:, 1] - offset(points[:, 0])).max() < 0.1
    assert skywave.suggest(points) == 'linear'
    correction = skywave.fit(points, kind)
    skywave.write_keywords(frame['SCI'].header, correction)
    again = skywave.read_keywords(frame['SCI'].header)
    skywave.correct_frame(frame, again)
    assert abs(measured(wave, frame)[:, 1]).max() < 0.1


@pytest.mark.parametrize('number, offset, kind', [
    (6, lambda x: 0 * x, 'linear'), (6, lambda x: 0 * x + 1, 'linear'),
    (9, lambda x: 3 * x ** 2, 'linear'), (5, lambda x: 0 * x + 0.3, 'keep'),
    (5, lambda x: 0 * x + 1, 'shift'), (5, lambda x: 2 * x, 'linear'),
    (3, lambda x: 2 * x, 'shift'), (1, lambda x: 0 * x, 'keep')])
def test_linear_is_suggested_with_enough_pieces(number, offset, kind):
    x = np.arange(number) / 5
    points = np.column_stack([6000 + 500 * x, offset(x), 0 * x + 0.05, 0 * x + 6])
    assert skywave.suggest(points) == kind


def test_correction_is_held_constant_beyond_the_sky_lines():
    points = np.array([[w, 0.01 * (w - 6000), 0.05, 6.0]
                       for w in (6000, 6100, 6200, 6300, 6400.0)])
    ends = skywave.offset_at(skywave.fit(points, 'linear'),
                             np.array([4000, 6000, 6400, 9000.0]))
    assert np.allclose(ends, [0, 0, 4, 4])


def curve_points(wrong):
    """Offsets along a bend with some noise; wrong is {index: extra offset}."""
    wave = np.arange(6900.0, 9400, 100)
    offset = 0.4 * ((wave - 8000) / 1000) ** 2 + 0.3 * (wave - 8000) / 1000 + \
        np.random.default_rng(3).normal(0, 0.05, len(wave))
    for index, extra in wrong.items():
        offset[index] += extra
    return np.column_stack([wave, offset, 0 * wave + 0.04, 0 * wave + 6.0])


@pytest.mark.parametrize('wrong', [{}, {24: 1.0}, {0: -1.0}, {12: 1.5},
                                   {8: 2.0, 9: 1.6}, {3: -1.2, 20: 1.2}])
def test_strong_outliers_are_ignored(wrong):
    points = curve_points(wrong)
    bad = skywave.outliers(points)
    assert list(np.where(bad)[0]) == sorted(wrong)
    lines = skywave.table(points, bad)
    assert sum('ignored' in line for line in lines) == len(wrong)


def test_few_pieces_or_a_real_step_are_not_outliers():
    assert not skywave.outliers(curve_points({2: 3.0})[:5]).any()
    # the offsets of our example at 15.125 degrees, which jump in the middle
    wave = [5600, 5800, 5900, 6191, 6400, 6900, 7000, 7100, 7196]
    offset = [-.04, -.46, -.27, -.38, -.29, .86, .92, .78, .44]
    error = [.02, .16, .04, .09, .15, .02, .03, .05, .01]
    assert not skywave.outliers(np.column_stack(
        [wave, offset, error, 9 * [6.7]])).any()


def cleaned_frame(cuts):
    """A target on sky, cleaned of cosmic rays, with cuts into the target."""
    rng = np.random.default_rng(2)
    rows = np.arange(1026)[:, None]
    frame = 100 + 5000 * np.exp(-0.5 * ((rows - 506) / 2.0) ** 2) * np.ones(3000)
    original = frame + rng.normal(0, 5, frame.shape)
    cleaned = original.copy()
    for y, x in zip(rng.integers(0, 1026, 4000), rng.integers(0, 3000, 4000)):
        original[y, x] += 3000                       # real cosmic rays
    for x in cuts:
        cleaned[504:509, x] *= 0.6
    return original, cleaned, np.ones(3000, dtype=bool)


@pytest.mark.parametrize('cuts, bad', [((), False),
                                       (range(1000, 1100), True)])
def test_only_cuts_into_the_target_are_significant(cuts, bad):
    result = cosmics.check(*cleaned_frame(cuts))
    assert result['significant'] == bad
    assert result['row'] == 506
    ranges = [r for r in cosmics.worst_ranges(np.arange(3000.0), result)
              if r[2] > 0.3]                  # a real one is ~0.12
    assert [r[:2] for r in ranges] == ([(1000, 1099)] if bad else [])


def test_frames_that_differ_everywhere_are_not_compared():
    original, cleaned, good = cleaned_frame(())
    assert cosmics.check(original, 1.02 * cleaned, good) is None


@pytest.mark.parametrize('cuts, choice, original', [
    (range(1000, 1100), 'suggested', True), (range(1000, 1100), 'salt', False),
    ((), 'suggested', False)])
def test_the_original_is_only_used_if_it_is_needed(monkeypatch, cuts, choice,
                                                   original):
    monkeypatch.setattr(rusalt_claude.runlog, 'ask', None)       # no questions
    monkeypatch.setattr(rusalt_claude, 'warnings', [])
    monkeypatch.setattr(skywave, 'save_and_show', lambda *args, **kwargs: None)
    before, cleaned, good = cleaned_frame(cuts)
    assert rusalt_claude.use_original(
        'frame', cleaned, before, np.arange(3000.0), good, 'out', choice) == original
    assert len(rusalt_claude.warnings) == (choice == 'salt')


@pytest.mark.parametrize('options, choice', [
    ([], 'ask'), (['--noninteractive'], 'suggested'),
    (['--noninteractive', '--cosmics', 'salt'], 'salt')])
def test_default_for_cosmic_rays(monkeypatch, options, choice):
    given = {}
    for name in ('interactive', 'interactive_standards', 'workdir'):
        monkeypatch.setattr(rusalt_claude, name, None, raising=False)
    monkeypatch.setattr(rusalt_claude.runlog, 'start', lambda: None)
    monkeypatch.setattr(rusalt_claude, 'find_work', lambda name: 'work/SN')
    monkeypatch.setattr(rusalt_claude, 'run', lambda **kwargs: given.update(kwargs))
    monkeypatch.setattr(sys, 'argv', ['rusalt_claude.py', '--stages', 'clean',
                                      *options])
    rusalt_claude.main()
    assert given['cosmicchoice'] == choice
    assert given['skychoice'] == ('suggested' if options else 'ask')


def test_no_sky_lines_keeps_the_wavelengths():
    assert skywave.suggest(np.empty((0, 4))) == 'keep'


@pytest.mark.skipif(not SAMPLE, reason='RUSALT_SAMPLE is not set')
def test_rectified_arcs_match_salt():
    checked = 0
    for sol in saltwave.load_solutions([SAMPLE]):
        raw = os.path.join(SAMPLE, sol['reference'] + '.fits')
        done = os.path.join(SAMPLE, sol['reference'] + '_wr.fits')
        if not (os.path.exists(raw) and os.path.exists(done)):
            continue
        ours = saltwave.rectify(fits.getdata(raw, 1).astype(float), sol)
        salt = fits.getdata(done, 1)
        rows = np.r_[50:480, 560:1000]
        # SALT sets the shift to zero in ~30 rows by the centre (< 0.05 A)
        assert abs(ours[rows] - salt[rows]).max() < 1e-5 * salt.max()
        checked += 1
    assert checked


@pytest.mark.skipif(not SAMPLE, reason='RUSALT_SAMPLE is not set')
def test_solution_from_a_wr_frame_alone():
    solutions = saltwave.load_solutions([SAMPLE])
    names = [n for n in os.listdir(SAMPLE) if n.endswith('_cg_wr.fits')]
    assert names
    for name in names:
        name = os.path.join(SAMPLE, name)
        ours = saltwave.solution_from_wr(name)
        ny = fits.getheader(name, 'SCI')['NAXIS2']
        salt = saltwave.find_solution(fits.getheader(name), solutions, ours['n'])
        x = np.arange(ours['n'])
        for y in (ny // 10, ny // 2, 9 * ny // 10):
            off = (saltwave.pixel_to_wave(ours, x, y, ny) -
                   saltwave.pixel_to_wave(salt, x, y, ny))
            assert abs(off).max() < 2.0 and abs(np.median(off)) < 0.5
