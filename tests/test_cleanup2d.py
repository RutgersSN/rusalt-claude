# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Deleting the 2D frames of finished reductions. Needs no IRAF."""
import os
import sys
import tarfile

import numpy as np
import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cleanup2d
import inputs
import rusalt_claude

NAME = '2026-1-MLT-004.20261109'


@pytest.fixture
def night(tmp_path, monkeypatch):
    """A folder with a finished reduction, and SALT's files with their archive."""
    folder = tmp_path / '20261109'
    folder.mkdir()
    monkeypatch.chdir(folder)
    frame = fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({'OBJECT': 'SN', 'NIGHT': '20261109'})),
        fits.ImageHDU(np.zeros((20, 30)), name='SCI', header=fits.Header(
            {'CRVAL1': 5000.0, 'CD1_1': 1.0})),
        fits.ImageHDU(np.zeros((20, 30)), name='BPM')])
    for stage in cleanup2d.STAGE_FOLDERS:
        os.makedirs('work/SN/' + stage)
        frame.writeto('work/SN/%s/sci13.25%s0061.fits' % (stage, stage))
    frame.writeto('work/SN/rec/arc13.25rec0062.fits')
    os.makedirs('work/SN/x1d')
    for name in ('', 'c1', 'c2', 'c3'):
        write('work/SN/x1d/sci13.25x1d0061%s.fits' % name)
    write('work/SN/rec/sci13.25rec0061_sky.png')
    write('work/SN/final.fits')
    write(NAME + '/product/mbxgpP202611090061.fits')
    write(NAME + '/product/a.json')
    with tarfile.open('../%s.tar.bz2' % NAME, 'w:bz2') as tar:
        tar.add(NAME + '/product', '2026/product')
    return folder


def write(path, text='abc'):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w') as fout:
        fout.write(text)


def files():
    return sorted(os.path.relpath(os.path.join(folder, name))
                  for folder, _, names in os.walk('.') for name in names)


def cleanup(monkeypatch, *args, answer='yes'):
    monkeypatch.setattr(sys, 'argv', ['cleanup2d.py', *args])
    monkeypatch.setattr('builtins.input', lambda _: answer)
    cleanup2d.main()


KEPT = sorted(['work/SN/final.fits', 'work/SN/rec/sci13.25rec0061.fits',
               'work/SN/rec/sci13.25rec0061_sky.png'] +
              ['work/SN/x1d/sci13.25x1d0061%s.fits' % c for c in ('', 'c1', 'c2', 'c3')])


def test_only_small_files_are_left(night, monkeypatch):
    cleanup(monkeypatch)
    assert files() == KEPT
    assert os.path.exists('../%s.tar.bz2' % NAME)
    with fits.open('work/SN/rec/sci13.25rec0061.fits') as hdu:
        assert len(hdu) == 1 and hdu[0].header['OBJECT'] == 'SN'
    cleanup(monkeypatch)                     # nothing left to do
    assert files() == KEPT


def test_the_reduction_is_still_found(night, monkeypatch):
    cleanup(monkeypatch)
    assert rusalt_claude.find_work('SN') == 'work/SN'
    assert inputs.work_folder('SN', ['mbxgpP202611090061']) == 'work/SN'


def test_stages_that_need_the_frames_say_so(night, monkeypatch):
    monkeypatch.setattr(rusalt_claude, 'workdir', 'work/SN')
    stages = rusalt_claude.choose_stages
    rusalt_claude.check_frames(stages('extract+'))
    cleanup(monkeypatch)
    for allowed in ('all', 'sorting', 'fluxcal+', 'stdsensfunc+', 'clean'):
        rusalt_claude.check_frames(stages(allowed))
    for refused in ('skylines+', 'extract', 'split1d,clean'):
        with pytest.raises(SystemExit, match='cleanup2d'):
            rusalt_claude.check_frames(stages(refused))


@pytest.mark.parametrize('args, answer', [
    ((), 'no'), ((), ''), (('--dry-run',), 'yes'), (('--dry-run', '--yes'), 'yes')])
def test_nothing_is_deleted_without_a_yes(night, monkeypatch, args, answer):
    before = files()
    cleanup(monkeypatch, *args, answer=answer)
    assert files() == before


def test_yes_from_the_folder_above(night, monkeypatch):
    monkeypatch.chdir('..')
    cleanup(monkeypatch, '--yes', '20261109', '20261109/', answer='no')
    monkeypatch.chdir('20261109')
    assert files() == KEPT


def test_an_unfinished_object_is_kept(night, monkeypatch):
    os.remove('work/SN/x1d/sci13.25x1d0061c2.fits')
    cleanup(monkeypatch)
    assert len([f for f in files() if f.startswith('work')]) == 13


def test_files_of_the_user_are_kept(night, monkeypatch):
    mine = ['mbxgpP202611090061.fits', 'work/SN/rec/mine.fits', 'work/SN/fix/a.txt',
            NAME + '/product/notes.txt']
    for path in mine:
        write(path)
    cleanup(monkeypatch)
    assert files() == sorted(KEPT + mine)


@pytest.mark.parametrize('change', [
    lambda: os.remove('../%s.tar.bz2' % NAME),
    lambda: write('../%s.tar.bz2' % NAME, 'damaged'),
    lambda: write(NAME + '/product/mbxgpP202611090061.fits', 'other size'),
    lambda: write(NAME + '/product/mbxgpP202611090099.fits')])
def test_salts_files_stay_if_they_are_not_in_the_archive(night, monkeypatch, change):
    change()
    before = [f for f in files() if f.startswith(NAME)]
    cleanup(monkeypatch)
    assert [f for f in files() if f.startswith(NAME)] == before


def test_the_archive_is_found_from_the_log(night, monkeypatch, tmp_path):
    away = tmp_path / 'some where'
    away.mkdir()
    os.rename('../%s.tar.bz2' % NAME, away / (NAME + '.tar.bz2'))
    write('rusalt_claude.log', "\n%s\n2026-11-10 01:02:03 EST\nrusalt_claude.py "
          "'../some where/%s.tar.bz2' --noninteractive\nin %s\n\n" % (
              '=' * 70, NAME, night))
    cleanup(monkeypatch)
    assert files() == sorted(KEPT + ['rusalt_claude.log'])
    with open('rusalt_claude.log') as log:
        assert 'cleanup2d: deleted' in log.read()
