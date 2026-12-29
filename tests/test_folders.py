"""Where the results go, and finding them again. Needs no IRAF."""
import os
import sys

import pytest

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


def test_every_object_and_night_has_a_work_folder():
    assert inputs.work_folder('SN 2026a', [
        'mbxgpP202611090054', 'mbxgpP202611080012']) == 'work/SN_2026a-20261108'


def test_finding_an_earlier_reduction(here, monkeypatch):
    with pytest.raises(SystemExit):
        rusalt_claude.find_work()
    here('work/SN-1-20261109/rec/sci13.25rec0054.fits')
    assert rusalt_claude.find_work() == 'work/SN-1-20261109'
    here('work/SN-1-20261103/rec/sci13.25rec0054.fits',
         'work/LTT-20261109/rec/sci13.25rec0036.fits')
    assert rusalt_claude.find_work('LTT') == 'work/LTT-20261109'
    assert rusalt_claude.find_work('SN-1-20261103') == 'work/SN-1-20261103'
    for name in (None, 'SN-1', 'SN'):
        with pytest.raises(SystemExit):
            rusalt_claude.find_work(name)
    monkeypatch.setattr(rusalt_claude, 'interactive', True)
    answers = ['', '7', '2']
    monkeypatch.setattr('builtins.input', lambda _: answers.pop(0))
    assert rusalt_claude.find_work('SN-1') == 'work/SN-1-20261109'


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
