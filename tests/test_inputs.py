# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Checks of how the input is found. They need no IRAF."""
import io
import os
import sys
import tarfile

import numpy as np
import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import inputs
import saltwave

SAMPLE = os.environ.get('RUSALT_SAMPLE', '')
NIGHT = 'mbxgpP20261109'


def frame(objname, angle=20.0, obstype='OBJECT'):
    buffer = io.BytesIO()
    fits.PrimaryHDU(header=fits.Header({
        'OBJECT': objname, 'OBSTYPE': obstype, 'GRATING': 'PG0900',
        'GRTILT': angle, 'CAMANG': 2 * angle})).writeto(buffer)
    return buffer.getvalue()


FILES = {'product/' + NIGHT + '0010.fits': frame('LTT7987'),
         'product/' + NIGHT + '0020.fits': frame('SN2026a'),
         'product/' + NIGHT + '0020_bp_cr_cg_wr.fits': frame('SN2026a'),
         'product/' + NIGHT + '0021.fits': frame('ARC', obstype='ARC'),
         'product/' + NIGHT + '0021_wr.fits': frame('ARC', obstype='ARC'),
         'product/' + NIGHT + '0030.fits': frame('SN 2026b', 15.125),
         'product/wavelength_solutions_x.json': b'{"solutions": {}}',
         'product/mRSSBpm2x4.fits': b'',
         'product/plot.png': b'', 'raw/P202611090010.fits': frame('LTT7987'),
         '../../product/' + NIGHT + '0040.fits': frame('SN2026a')}


@pytest.fixture
def archive(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with tarfile.open('2026-1-X.20261109.tar.bz2', 'w:bz2') as tar:
        for name, content in FILES.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            tar.addfile(info, io.BytesIO(content))
    return '2026-1-X.20261109.tar.bz2'


def test_archive_is_unpacked_once_and_nothing_leaves_its_folder(archive):
    product = inputs.unpack(archive)
    assert os.path.normpath(product) == '2026-1-X.20261109/product'
    names = os.listdir(product)
    assert len(names) == 9 and 'plot.png' not in names
    assert sorted(os.listdir('.')) == ['2026-1-X.20261109', archive]
    os.remove(os.path.join(product, 'wavelength_solutions_x.json'))
    assert inputs.unpack(archive) == product
    assert len(os.listdir(product)) == 8


def test_broken_archive_leaves_nothing_behind(archive):
    with open(archive, 'rb+') as f:
        f.truncate(os.path.getsize(archive) // 2)
    with pytest.raises(SystemExit):
        inputs.unpack(archive)
    assert not os.path.exists('2026-1-X.20261109/product')


def test_objects_and_their_standard(archive):
    _, frames, chosen = inputs.collect([archive])
    targets = inputs.targets_in(frames, chosen)
    assert sorted(targets) == ['LTT7987', 'SN 2026b', 'SN2026a']
    standards = {'LTT7987': targets['LTT7987']}
    assert inputs.best_standard(targets['SN2026a'], standards) == (
        'LTT7987', set())
    assert inputs.best_standard(targets['SN 2026b'], standards)[0] is None
    assert inputs.folder_name('SN 2026b') == 'SN_2026b'


def test_named_files(archive):
    product = inputs.unpack(archive)
    original = os.path.join(product, NIGHT + '0020.fits')
    cleaned = os.path.join(product, NIGHT + '0020_bp_cr_cg_wr.fits')
    _, frames, chosen = inputs.collect([original])
    assert chosen == {NIGHT + '0020'}
    assert set(frames[NIGHT + '0020']) == {'original'}
    _, frames, _ = inputs.collect([cleaned])
    assert set(frames[NIGHT + '0020']) == {'original', 'wr'}
    with pytest.raises(SystemExit):
        inputs.collect(['raw_P202611090010.fits'])


@pytest.mark.skipif(not SAMPLE, reason='RUSALT_SAMPLE is not set')
def test_gaps_are_found_without_the_solution():
    solutions = saltwave.load_solutions([SAMPLE])
    for name, files in inputs.frames_in(SAMPLE).items():
        if '_cg' not in files.get('wr', ''):
            continue                # SALT does not fill the gaps of arcs
        with fits.open(files['wr']) as hdul:
            data, header = hdul['SCI'].data, hdul[0].header
        sol = saltwave.find_solution(header, solutions, data.shape[1])
        masks = []
        for strips in (saltwave.filled_gaps(data.astype(float)),
                       saltwave.dead_columns(sol, data.shape[0], 2, [SAMPLE])):
            masks.append(np.zeros(data.shape[1], dtype=bool))
            for strip in strips:
                masks[-1][strip] = True
        assert not (masks[1] & ~masks[0]).sum() > 3
        assert (masks[0] & ~masks[1]).sum() < 25


def test_only_the_solutions_are_unpacked_for_wavesol(archive):
    source, = inputs.wavelength_sources([archive])
    assert sorted(os.listdir(source)) == [
        'mRSSBpm2x4.fits', NIGHT + '0021.fits', 'wavelength_solutions_x.json']
    assert source.endswith('2026-1-X.20261109/wavelengths')
    # does not count as the unpacked archive
    assert len(os.listdir(inputs.unpack(archive))) == 9
    with pytest.raises(SystemExit):
        inputs.wavelength_sources(['nothing_there'])
