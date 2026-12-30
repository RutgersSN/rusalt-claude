# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Where the results go, and finding them again. Needs no IRAF."""
import os
import sys

import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import inputs
import rusalt_claude


@pytest.fixture
def here(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(rusalt_claude, 'interactive', False)

    def make(*files):
        for name in files:
            (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / name).write_text('')
    return make


@pytest.fixture
def reduced(here):
    """Makes a work folder with frames of an object, as sorting does."""
    def make(folder, objname, *nights):
        for number, night in enumerate(nights, 1):
            name = '%s/rec/sci13.25rec%04d.fits' % (folder, number)
            here(name)
            fits.PrimaryHDU(header=fits.Header(
                {'OBJECT': objname, 'NIGHT': night})).writeto(name, overwrite=True)
    return make


def frames(*nights):
    return ['mbxgpP%s0054' % night for night in nights]


def test_work_folders_have_the_name_of_the_object(here):
    assert inputs.work_folder('SN 2026a', frames('20261109')) == 'work/SN_2026a'


def test_a_second_night_gets_its_own_folder(reduced):
    reduced('work/SN-1', 'SN-1', '20261109')
    assert inputs.work_folder('SN-1', frames('20261109')) == 'work/SN-1'
    for night in ('20261103', '20261112'):              # earlier or later
        assert inputs.work_folder('SN-1', frames(night)) == 'work/SN-1-' + night
    reduced('work/SN-1-20261112', 'SN-1', '20261112')
    assert inputs.work_folder('SN-1', frames('20261109')) == 'work/SN-1'
    assert inputs.work_folder('SN-1', frames('20261112')) == 'work/SN-1-20261112'
    # Another object with a similar name
    assert inputs.work_folder('SN', frames('20261109')) == 'work/SN'


def test_the_first_of_several_nights_counts(reduced):
    reduced('work/SN', 'SN', '20261109', '20261103')
    assert inputs.work_folder('SN', frames('20261109', '20261103')) == 'work/SN'
    assert inputs.work_folder('SN', frames('20261109')) == 'work/SN-20261109'


def test_folders_of_version_1_1_are_used_again(reduced):
    reduced('work/SN-20261109', 'SN', '20261109')
    assert inputs.work_folder('SN', frames('20261109')) == 'work/SN-20261109'
    assert inputs.work_folder('SN', frames('20261112')) == 'work/SN-20261112'


def test_leftovers_without_frames_are_not_mixed_in(here):
    os.makedirs('work/SN/rec')
    assert inputs.work_folder('SN', frames('20261109')) == 'work/SN'
    here('work/SN/bkg/sci13.25bkg0054.fits')
    assert inputs.work_folder('SN', frames('20261109')) == 'work/SN-20261109'


def test_finding_an_earlier_reduction(reduced, monkeypatch):
    with pytest.raises(SystemExit):
        rusalt_claude.find_work()
    reduced('work/SN-1', 'SN-1', '20261109')
    for name in (None, 'SN-1', 'SN-1-20261109'):
        assert rusalt_claude.find_work(name) == 'work/SN-1'
    reduced('work/SN-1-20261103', 'SN-1', '20261103')
    reduced('work/LTT', 'LTT', '20261109')
    assert rusalt_claude.find_work('LTT') == 'work/LTT'
    assert rusalt_claude.find_work('SN-1-20261103') == 'work/SN-1-20261103'
    assert rusalt_claude.find_work('SN-1-20261109') == 'work/SN-1'
    for name in (None, 'SN-1', 'SN'):
        with pytest.raises(SystemExit):
            rusalt_claude.find_work(name)
    monkeypatch.setattr(rusalt_claude, 'interactive', True)
    answers = ['', '7', '2']
    monkeypatch.setattr('builtins.input', lambda _: answers.pop(0))
    assert rusalt_claude.find_work('SN-1') == 'work/SN-1-20261103'


def test_finding_a_reduction_of_version_1_1(reduced):
    reduced('work/SN-20261109', 'SN', '20261109')
    for name in (None, 'SN', 'SN-20261109'):
        assert rusalt_claude.find_work(name) == 'work/SN-20261109'


def test_the_standard_star_with_its_night(here, reduced):
    reduced('work/LTT', 'LTT', '20261109')
    here('work/LTT/std/a')
    for name in ('LTT', 'LTT-20261109'):
        assert rusalt_claude.find_std_folder(name, 'std') == \
            os.path.abspath('work/LTT')


def test_folders_of_version_1_0_still_work(here):
    here('work/rec/sci13.25rec0054.fits')
    assert rusalt_claude.find_work() == 'work'


@pytest.mark.parametrize('made, given, found', [
    ('work/LTT-20261109/std/a', 'work/LTT-20261109', 'work/LTT-20261109'),
    ('work/LTT-20261109/std/a', 'LTT-20261109', 'work/LTT-20261109'),
    ('other/work/LTT-20261109/std/a', 'other', 'other/work/LTT-20261109'),
    ('LTT/work/std/a', 'LTT', 'LTT/work'),
    ('standards/20261109.900/std/a', 'standards/20261109.900',
     'standards/20261109.900')])
def test_finding_the_standard_star(here, made, given, found):
    here(made)
    assert rusalt_claude.find_std_folder(given, 'std') == os.path.abspath(found)
