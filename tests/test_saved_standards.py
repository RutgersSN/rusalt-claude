# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Saving and choosing standard stars. Needs no IRAF."""
import os
import sys

import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import standards


def reduce(work, value, grating='PG0900'):
    """A work folder as the pipeline leaves it for a standard star."""
    for folder in ('rec', 'std', 'tel'):
        (work / folder).mkdir(parents=True, exist_ok=True)
    header = fits.Header({'GRATING': grating, 'NIGHT': '20261109',
                          'DATE-OBS': '2026-11-10'})
    fits.PrimaryHDU(header=header).writeto(
        work / 'rec' / 'sci13.25rec0036.fits', overwrite=True)
    (work / 'std' / 'std13.25sens0036c1.dat').write_text(value)
    (work / 'tel' / 'telcor.dat').write_text('1 1')


def test_results_are_kept_and_never_overwritten(tmp_path):
    work, folder = tmp_path / 'work', tmp_path / 'standards'
    reduce(work, 'first')
    assert standards.save(work, folder) == [str(folder / '20261109.900')]
    assert standards.save(work, folder) == []            # the same again
    reduce(work, 'second')
    assert standards.save(work, folder) == [str(folder / '20261109.900_2')]
    curve = folder / '20261109.900' / 'std' / 'std13.25sens0036c1.dat'
    assert curve.read_text() == 'first'
    assert sorted(os.listdir(folder)) == ['20261109.900', '20261109.900_2']
    found, _ = standards.best(folder, {('PG0900', 13.25)}, '20261112')
    assert found.endswith('_2')


def test_the_uncertainty_of_the_telluric_correction_is_kept(tmp_path):
    work, folder = tmp_path / 'work', tmp_path / 'standards'
    reduce(work, 'first')
    standards.save(work, folder)
    (work / 'tel' / 'telerr.dat').write_text('1 0.1')
    assert standards.save(work, folder) == [str(folder / '20261109.900_2')]
    assert (folder / '20261109.900_2' / 'tel' / 'telerr.dat').exists()


@pytest.mark.parametrize('settings, night, name, lacking', [
    ({('PG0900', 13.25)}, '20261201', '20261130.900', 0),
    ({('PG0900', 13.25)}, '20261110', '20261109.900', 0),
    # having all the settings comes before the date
    ({('PG0900', 13.25), ('PG0900', 20.0)}, '20261201', '20261109.900', 0),
    ({('PG0900', 20.01), ('PG0900', 15.12)}, '20261201', '20261109.900', 1),
    ({('PG0300', 13.25)}, '20261201', None, 1)])
def test_best(tmp_path, settings, night, name, lacking):
    for path in ('20261109.900/std/std13.25sens0036c1.dat',
                 '20261109.900/std/std20.00sens0041c1.dat',
                 '20261130.900/std/std13.25sens0011c1.dat',
                 '20261201.900.partial/std/std13.25sens0011c1.dat',
                 '20261201.900/tel/telcor.dat', 'notes/a.txt'):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_text('')
    found, missing = standards.best(tmp_path, settings, night)
    assert (found and os.path.basename(found)) == name
    assert len(missing) == lacking


def test_the_closest_standards_folder_above_is_used(tmp_path, monkeypatch):
    here = tmp_path / 'salt' / 'night' / 'SN2026a'
    here.mkdir(parents=True)
    monkeypatch.chdir(here)
    assert standards.find_folder() == str(tmp_path / 'salt/night/standards')
    (tmp_path / 'salt' / 'standards').mkdir()
    assert standards.find_folder() == str(tmp_path / 'salt/standards')
