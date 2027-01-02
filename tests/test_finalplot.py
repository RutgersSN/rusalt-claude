# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The plot of the finished spectrum. Needs no IRAF and no display."""
import os
import sys
import types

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
    assert found['RA, Dec (J2000)'] == '03:41:55.51  \N{MINUS SIGN}47:13:39.40'
    assert found['in degrees'] == '55.48129  \N{MINUS SIGN}47.22761'
    north = rows(dict(COMBINED, DEC='+07:13:39.40'))
    assert north['RA, Dec (J2000)'] == '03:41:55.51  +07:13:39.40'
    assert north['in degrees'] == '55.48129  +7.22761'
    # The first start and the last end, which is the next day
    assert found['Observed (UTC)'] == '2026-11-09 23:30 to 2026-11-10 00:05'
    assert found['MJD-OBS'] == '61353.98611 (mean start)'
    assert found['Exposure'] == '1800 sec (3 x 600 sec)'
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
    assert found['Exposure'] == '1800 sec (300 + 900)'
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


@pytest.fixture
def star(night, monkeypatch):
    """The same for a standard star, calibrated with its own curve."""
    work = 'work/LTT7987'
    monkeypatch.setattr(rusalt_claude, 'workdir', work)
    monkeypatch.setattr(rusalt_claude, 'warnings', [])
    for folder in ('rec', 'trm', 'x1d', 'flx', 'std', 'tel'):
        os.makedirs(work + '/' + folder)
    header = fits.Header(dict(EXPOSURES[0], OBJECT='LTT7987', NIGHT='20261109',
                              AIRMASS=1.2))
    for name in ('rec/sci13.25rec0036', 'trm/sci13.25trm0036c1'):
        fits.PrimaryHDU(header=header).writeto('%s/%s.fits' % (work, name))
    wave = np.arange(4000.0, 5000.0)
    header.update(CRVAL1=wave[0], CDELT1=1.0, CRPIX1=1.0, CD1_1=1.0)
    data = np.ones((4, 1, len(wave)))
    curve = 1e16 + 1e12 * wave
    np.savetxt(work + '/std/std13.25sens0036c1.dat', np.transpose([wave, curve]))
    np.savetxt(work + '/tel/telcor.dat', np.ones((3, 2)))
    fits.PrimaryHDU(data, header).writeto(work + '/x1d/sci13.25x1d0036c1.fits')
    calibrated, _ = rusalt_claude.saltcal.flux_calibrate(
        wave, data[0, 0], data[3, 0], wave, curve, rusalt_claude.extfile, 1.2, 600.0)
    data[0, 0] = calibrated
    fits.PrimaryHDU(data, header).writeto(work + '/flx/sci13.25flx0036c1.fits')
    refwave, refflux = rusalt_claude.saltcal.read_standard(
        rusalt_claude.standard_table('LTT7987'))
    fits.PrimaryHDU(np.interp(WAVE, refwave, refflux), fits.Header(
        dict(COMBINED, OBJECT='LTT7987'))).writeto(work + '/final.fits')
    return night


NAME = 'LTT7987-SALT-20261109'


def notes(monkeypatch):
    """What the plot says about the curves."""
    found, make = [], finalplot.make
    monkeypatch.setattr(finalplot, 'make', lambda *args: (found.append(args[9]),
                                                          make(*args)))
    return found


def test_a_standard_star_is_plotted_with_its_curves(star, monkeypatch):
    folder = star / 'saved'
    rusalt_claude.standards.save(rusalt_claude.workdir, folder)
    before = rusalt_claude.standards.best(folder, {('PG0900', 13.25)}, '20261109')
    found = notes(monkeypatch)
    for _ in range(2):
        rusalt_claude.run('plot', savedfolder=str(folder))
    saved = folder / '20261109.900'
    assert sorted(os.listdir(saved)) == [NAME + '.pdf', NAME + '.png', 'std', 'tel']
    assert not list(star.glob('*.p*'))
    assert 'not an independent test' in found[0]
    # It changes nothing for the saved star
    assert rusalt_claude.standards.best(
        folder, {('PG0900', 13.25)}, '20261109') == before
    assert rusalt_claude.standards.save(rusalt_claude.workdir, folder) == []


def test_other_curves_are_not_called_its_own(star, monkeypatch):
    curve = 'work/LTT7987/std/std13.25sens0036c1.dat'
    np.savetxt(curve, np.loadtxt(curve) * [1, 1.1])
    rusalt_claude.standards.save(rusalt_claude.workdir, star / 'saved')
    found = notes(monkeypatch)
    rusalt_claude.run('plot', savedfolder=str(star / 'saved'))
    assert not list(star.glob('saved/*/*.p*'))
    assert os.path.exists('work/LTT7987/%s.png' % NAME)
    assert found[0].startswith('Not calibrated with')


def test_the_newest_version_with_the_same_curves_gets_the_plot(star):
    folder, work = star / 'saved', rusalt_claude.workdir
    curve = work + '/tel/telcor.dat'
    rusalt_claude.standards.save(work, folder)
    np.savetxt(curve, np.zeros((3, 2)))
    rusalt_claude.standards.save(work, folder)
    assert rusalt_claude.standards.saved_as(work, folder) == [
        str(folder / '20261109.900_2')]
    np.savetxt(curve, np.ones((3, 2)))
    assert rusalt_claude.standards.saved_as(work, folder) == [
        str(folder / '20261109.900')]


def test_a_star_that_is_not_saved_is_plotted_in_its_work_folder(star):
    rusalt_claude.run('plot', savedfolder=str(star / 'none'))
    assert os.path.exists('work/LTT7987/%s.pdf' % NAME)
    assert not (star / 'none').exists()


def test_standards_that_cannot_be_written(star, monkeypatch):
    folder = star / 'saved'
    rusalt_claude.standards.save(rusalt_claude.workdir, folder)
    make = finalplot.make

    def refuse(places, *args):
        if str(folder) in places[0]:
            raise PermissionError('no')
        make(places, *args)
    monkeypatch.setattr(finalplot, 'make', refuse)
    rusalt_claude.run('plot', savedfolder=str(folder))
    assert os.path.exists('work/LTT7987/%s.png' % NAME)
    assert len(rusalt_claude.warnings) == 1


def test_an_unfinished_standard_star(star, capsys):
    os.remove('work/LTT7987/final.fits')
    rusalt_claude.run('plot', savedfolder=str(star / 'saved'))
    assert 'to plot' in capsys.readouterr().out


@pytest.mark.parametrize('step', [50.0, 16.0, 2.0])
def test_comparison_with_the_reference(step):
    refwave = np.arange(3300.0, 10000.0, step)
    # A line that is much narrower than the steps of most tables
    flux = 1.02 * WAVE ** -2.0 * (1 - 0.5 * np.exp(-((WAVE - 6000) / 10) ** 2))
    wave, reference, ratio = finalplot.compare(WAVE, flux, refwave, refwave ** -2.0)
    assert wave[0] > WAVE[0] and wave[-1] < WAVE[-1] and len(wave) > 100
    far = np.abs(wave - 6000) > 80
    assert ratio[far] == pytest.approx(1.02, abs=2e-3)
    assert ratio.min() < 0.95


def test_reference_elsewhere_is_left_out(tmp_path):
    table = 'far.dat', np.array([1000.0, 1050.0, 1100.0]), np.ones(3)
    finalplot.make([str(tmp_path / 'a.png')], 'S', 's', WAVE, FLUX, None, {}, [], table)
    assert (tmp_path / 'a.png').exists()


def test_all_tables_of_standard_stars_can_be_compared():
    tables = rusalt_claude.glob(os.path.join(rusalt_claude.stdspath, 'm*.dat'))
    for table in tables:
        found = finalplot.compare(WAVE, FLUX, *rusalt_claude.saltcal.read_standard(table))
        assert found.shape[1] > 50 and np.isfinite(found).all(), table


def test_resolution_in_the_summary():
    quality = finalplot.Quality(np.linspace(7, 6, len(WAVE)), 134.2)

    def found(**more):
        return dict(row for column in finalplot.summary(
            dict(COMBINED, **more), [], WAVE, FLUX, ERROR, quality) for row in column)
    narrow, wide = found(), found(MASKID='PL0400N002')
    assert narrow['Resolution'] == '6.0 — 7.0 \N{ANGSTROM SIGN} FWHM (sky lines)'
    assert narrow['Resolving power'] == \
        '500 (3500 \N{ANGSTROM SIGN}) — 1600 (9400 \N{ANGSTROM SIGN})'
    assert narrow['Signal/noise'] == '134 per resolution element'
    assert wide['Resolution'] == '≤ 7.0 \N{ANGSTROM SIGN} FWHM (sky lines)'
    assert wide['Resolving power'] == \
        '≥ 500 (3500 \N{ANGSTROM SIGN}) — 1600 (9400 \N{ANGSTROM SIGN})'
    assert wide['Signal/noise'] == '134 per 6 \N{ANGSTROM SIGN} (median)'
    assert 'Resolution' not in rows() and 'per pixel' in rows()['Signal/noise']


@pytest.fixture
def exposures(tmp_path, monkeypatch):
    """Two exposures with sky lines of 6 and 8 A FWHM, which overlap at 6500-7500 A."""
    monkeypatch.setattr(rusalt_claude, 'workdir', str(tmp_path))
    skywave = rusalt_claude.skywave
    twave, tflux = skywave.load_template()
    rng = np.random.default_rng(1)
    for folder in ('x1d', 'trm', 'flx', 'rec'):
        (tmp_path / folder).mkdir()
    for angle, first, fwhm in (('13.25', 5500.0, 6.0), ('20.00', 6500.0, 8.0)):
        wave = first + np.arange(2000.0)
        sigma = fwhm / 2.3548 / (twave[1] - twave[0])
        sky = np.interp(wave, twave, rusalt_claude.ndimage.gaussian_filter1d(tflux, sigma))
        data = np.ones((5, 1, len(wave)))
        data[0, 0] += rng.normal(0, 0.1, len(wave))
        data[2, 0], data[3, 0] = sky, 0.1
        header = fits.Header({'CRVAL1': first, 'CDELT1': 1.0, 'CRPIX1': 1.0, 'CD1_1': 1.0})
        for name in ('x1d/sci%sx1d0001', 'trm/sci%strm0001c1'):
            fits.PrimaryHDU(data, header).writeto(tmp_path / (name % angle + '.fits'))
        fits.PrimaryHDU(header=fits.Header({'SKYFWHM': 7.5})).writeto(
            tmp_path / ('rec/sci%srec0001.fits' % angle))
    np.savetxt(tmp_path / 'flx' / 'scales.dat', [1.0, 1.0])
    return tmp_path


GRID = np.arange(5500.0, 8500.0)


def test_resolution_is_that_of_the_sky_lines(exposures):
    width = rusalt_claude.resolution(GRID)
    for at, expected in ((5600, 6), (7000, 7), (8400, 8)):
        assert np.interp(at, GRID, width) == pytest.approx(expected, rel=0.05)


def test_resolution_from_the_header_or_unknown(exposures):
    for path in exposures.glob('x1d/*'):
        os.remove(path)
    assert rusalt_claude.resolution(GRID) == pytest.approx(7.5)
    for path in exposures.glob('rec/*'):
        os.remove(path)
    assert rusalt_claude.resolution(GRID) is None
    assert rusalt_claude.element_signal_to_noise(GRID, 0 * GRID + 1, GRID, None) is None


def test_only_noise_averages_out(exposures):
    flux, width = 0 * GRID + 1, 0 * GRID + 9.0
    noise = np.where((GRID >= 6500) & (GRID < 7500), 0.1 / np.sqrt(2), 0.1)
    snr = rusalt_claude.element_signal_to_noise
    assert snr(GRID, flux, noise, width) == pytest.approx(30, rel=0.01)
    # Fringes of 10%, which do not
    fringes = np.hypot(noise, 0.1)
    assert snr(GRID, flux, fringes, width) == pytest.approx(9.5, rel=0.02)
    np.savetxt(exposures / 'flx' / 'scales.dat', [1.0])      # not of these spectra
    assert snr(GRID, flux, noise, width) is None


def account(monkeypatch, name):
    monkeypatch.setattr(rusalt_claude.pwd, 'getpwuid',
                        lambda _: types.SimpleNamespace(pw_name=name))


def test_when_by_whom_and_with_what_it_was_reduced(monkeypatch):
    account(monkeypatch, 'me')
    monkeypatch.setenv('USER', 'iraf')           # PyRAF needs it, so it can be made up
    monkeypatch.setattr(rusalt_claude.socket, 'gethostname', lambda: 'here.rutgers.edu')
    monkeypatch.setattr(rusalt_claude.time, 'gmtime', lambda: (
        2026, 12, 30, 23, 20, 5, 2, 364, 0))
    header = fits.Header(COMBINED)
    rusalt_claude.record_reduction(header)
    expected = ('reduced 2026-12-30 23:20 UTC by me@here with rusalt_claude ' +
                rusalt_claude.VERSION)
    assert finalplot.reduction(header) == expected
    # Later and elsewhere, it is still that of the reduction
    account(monkeypatch, 'other')
    assert finalplot.reduction(header) == expected


def test_a_computer_without_a_user_name(monkeypatch):
    def fail(_):
        raise KeyError('uid')
    monkeypatch.setattr(rusalt_claude.pwd, 'getpwuid', fail)
    header = fits.Header()
    rusalt_claude.record_reduction(header)
    assert 'by unknown@' in finalplot.reduction(header)


def test_an_earlier_reduction_does_not_get_a_guess():
    text = finalplot.reduction(fits.Header(COMBINED))
    assert 'not recorded' in text and 'UTC' not in text and '1.' not in text


def test_the_version_is_the_newest_in_the_readme():
    readme = os.path.join(os.path.dirname(rusalt_claude.__file__), 'README.md')
    with open(readme, encoding='utf-8') as lines:
        newest = next(line for line in lines if line.startswith('### Version '))
    assert newest.split()[2] == rusalt_claude.VERSION
