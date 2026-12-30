# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The plot of the finished spectrum. Needs no IRAF and no display."""
import os
import sys

import numpy as np
import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cleanup2d
import finalplot
import rusalt_claude

WAVE = np.arange(3495.9, 9401.0, 0.94)
FLUX = 1e-15 * (2 + np.sin(WAVE / 300))
ERROR = 0 * WAVE + 2e-17
COMBINED = {
    'OBJECT': 'SN2026xyz', 'RA': '03:41:55.51', 'DEC': '-47:13:39.40',
    'EQUINOX': 2000.0, 'PROPID': '2026-1-MLT-004', 'PROPOSER': 'Jha', 'PA': 134.6,
    'DATE-OBS': '2026-11-09T23:40:00.000', 'MJD-OBS': 61353.98611, 'EXPTIME': 1800.0,
    'AIRMASS': 1.25, 'OBSERVAT': 'SALT', 'INSTRUME': 'RSS', 'GRATING': 'PG0900',
    'MASKID': 'PL0150N004', 'CCDSUM': '2 4', 'CRVAL1': WAVE[0], 'CDELT1': 0.94}


def exposure(angle, start, length=600.0, **more):
    return dict({'GR-ANGLE': angle, 'UTC-OBS': start, 'DATE-OBS': '2026-11-09',
                 'EXPTIME': length, 'GRATING': 'PG0900', 'MASKID': 'PL0150N004'},
                **more)


EXPOSURES = [exposure(13.25, '23:55:00.0'), exposure(20.0, '23:30:00.0'),
             exposure(20.0, '23:42:00.0')]


def rows(header=COMBINED, exposures=EXPOSURES, error=ERROR):
    return dict(row for column in finalplot.summary(header, exposures, WAVE, FLUX, error)
                for row in column)


@pytest.fixture
def night(tmp_path, monkeypatch):
    """A folder with a finished reduction, which has the headers that are used."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(rusalt_claude, 'workdir', 'work/SN2026xyz')
    monkeypatch.setattr(rusalt_claude, 'load_modules',
                        lambda: pytest.fail('IRAF is not needed'))
    monkeypatch.delenv('DISPLAY', raising=False)
    for folder in ('rec', 'trm'):
        os.makedirs('work/SN2026xyz/' + folder)
    for number, header in enumerate(EXPOSURES):
        frame = fits.Header(dict(header, NIGHT='20261109', OBJECT='SN2026xyz'))
        for name in ('rec/sci%05.2frec%04d.fits', 'trm/sci%05.2ftrm%04dc1.fits'):
            fits.PrimaryHDU(np.zeros((5, 5)), frame).writeto(
                'work/SN2026xyz/' + name % (header['GR-ANGLE'], number))
    fits.PrimaryHDU(FLUX, fits.Header(COMBINED)).writeto('work/SN2026xyz/clean.fits')
    rusalt_claude.write_uncertainty('work/SN2026xyz/clean.fits', ERROR)
    return tmp_path


def check_files():
    with open('SN2026xyz-SALT-20261109.png', 'rb') as png:
        assert png.read(8) == b'\x89PNG\r\n\x1a\n'
    with open('SN2026xyz-SALT-20261109.pdf', 'rb') as pdf:
        assert pdf.read(5) == b'%PDF-'


def test_plot_by_itself(night):
    rusalt_claude.run('plot')
    check_files()


def test_plot_after_cleanup2d(night):
    for path in cleanup2d.frames_2d('work/SN2026xyz'):
        cleanup2d.keep_header(path)
    rusalt_claude.run('plot')
    check_files()


def test_plot_with_almost_empty_headers(night):
    for path in list(night.glob('work/SN2026xyz/trm/*')):
        os.remove(path)
    fits.PrimaryHDU(FLUX, fits.Header({key: COMBINED[key] for key in (
        'OBJECT', 'CRVAL1', 'CDELT1')})).writeto(
            'work/SN2026xyz/clean.fits', overwrite=True)
    os.remove('work/SN2026xyz/clean_err.fits')
    rusalt_claude.run('plot')
    check_files()


@pytest.mark.parametrize('stages, expected', [
    ('clean', ['clean', 'plot']), ('telluric-clean', ['telluric', 'clean', 'plot']),
    ('fluxcal+', ['fluxcal', 'trim', 'speccombine', 'mktelluric', 'savestandard',
                  'telluric', 'clean', 'plot']), ('telluric', ['telluric'])])
def test_a_new_spectrum_gets_a_new_plot(night, monkeypatch, stages, expected):
    done = []
    monkeypatch.setattr(rusalt_claude, 'load_modules', lambda: None)
    monkeypatch.setattr(rusalt_claude, 'choose_standard', lambda *_: '.')
    for stage in rusalt_claude.allstages:
        monkeypatch.setattr(rusalt_claude, stage,
                            lambda *_, stage=stage: done.append(stage))
    rusalt_claude.run(stages)
    assert done == expected


def test_nothing_to_plot(night, capsys):
    os.remove('work/SN2026xyz/clean.fits')
    rusalt_claude.run('plot')
    assert 'to plot' in capsys.readouterr().out
    assert not list(night.glob('*.p*'))


def test_summary():
    found = rows()
    assert found['RA, Dec (J2000)'] == '03:41:55.51  -47:13:39.40'
    assert found['in degrees'] == '55.48129  -47.22761'
    # The first start and the last end, which is the next day
    assert found['Observed (UTC)'] == '2026-11-09 23:30 to 2026-11-10 00:05'
    assert found['MJD-OBS'] == '61353.98611 (mean start)'
    assert found['Exposure'] == '1800 s (3 x 600 s)'
    assert found['Grating angles'] == '13.25°, 20.00°\N{NO-BREAK SPACE}(2x)'
    assert found['Slit width'] == '1.5"'
    assert found['Sampling'] == '0.94 \N{ANGSTROM SIGN} per binned pixel (2x4)'
    assert found['Signal/noise'].endswith(' per pixel (median)')


def test_date_in_the_title():
    # Of the first exposure, also if the average is after midnight
    after = dict(COMBINED, **{'DATE-OBS': '2026-11-10T00:01:00.000'})
    assert finalplot.ut_date(after, EXPOSURES) == '2026-11-09'
    assert finalplot.ut_date(after, []) == '2026-11-10'
    assert finalplot.ut_date({}, []) == ''
    assert finalplot.full_title('SN', after, EXPOSURES) == 'SN   SALT/RSS   UT 2026-11-09'
    assert finalplot.full_title('SN', {}, []) == 'SN   SALT/RSS'
    assert finalplot.ut_date({'DATE-OBS': 'unknown'}, [{}]) == ''


def test_summary_with_different_settings():
    found = rows(exposures=[
        exposure(15.125, '20:00:00', 300.0),
        exposure(48.0, '20:10:00', 900.0, GRATING='PG2300', MASKID='PL0100N001')])
    assert found['Grating'] == 'PG0900, PG2300'
    assert found['Exposure'] == '1800 s (300 + 900 s)'
    assert found['Slit width'] == '1.5", 1"'


@pytest.mark.parametrize('key', list(COMBINED))
def test_any_keyword_can_be_missing_or_wrong(key):
    rows({k: v for k, v in COMBINED.items() if k != key})
    rows(dict(COMBINED, **{key: 'unknown'}))


@pytest.mark.parametrize('key', list(EXPOSURES[0]))
def test_any_keyword_of_an_exposure_can_be_missing_or_wrong(key):
    for bad in ({k: v for k, v in EXPOSURES[0].items() if k != key},
                dict(EXPOSURES[0], **{key: 'unknown'}), {}):
        rows(exposures=[bad] + EXPOSURES[1:])


@pytest.mark.parametrize('first, last, limits', [
    (3495.9, 9401.0, (3400, 9500)), (3500.0, 9400.0, (3500, 9400)),
    (4012.3, 5099.9, (4000, 5100))])
def test_wavelengths_end_at_round_numbers(first, last, limits):
    assert finalplot.wavelength_limits(np.array([first, last])) == limits


def test_flux_starts_at_zero_and_fits_the_spectrum():
    low, high = finalplot.flux_limits(FLUX, ERROR)
    assert low == 0 and FLUX.max() < high < 1.15 * FLUX.max()


def test_bad_pixels_do_not_set_the_flux_limits():
    flux, error = FLUX.copy(), ERROR.copy()
    flux[1000], flux[2000] = 1e-12, np.nan
    flux[:20], error[:20] = 3e-14, 3e-14         # a very noisy end
    assert finalplot.flux_limits(flux, error) == pytest.approx(
        finalplot.flux_limits(FLUX, ERROR), rel=0.01)


def test_negative_and_empty_flux():
    low, high = finalplot.flux_limits(FLUX - 2e-15, ERROR)
    assert low < -1e-15 and high > 1e-15
    for flux in (0 * WAVE, 0 * WAVE + np.nan):
        assert finalplot.flux_limits(flux, None) == (0, 1)


def test_real_lines_are_not_cut_off():
    line = 2e-14 * np.exp(-0.5 * ((WAVE - 6563) * 2.3548 / 5) ** 2)
    assert finalplot.flux_limits(FLUX + line, ERROR + line / 20)[1] > (FLUX + line).max()
