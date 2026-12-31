# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Checks of our own wavelength solutions from arcs. They need no IRAF.

The arcs are made up here, on a frame of the size that SALT delivers.
"""
import os
import sys

import numpy as np
import pytest
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import arcwave
import inputs
import rusalt_claude
import saltwave

SAMPLE = os.environ.get('RUSALT_SAMPLE', '')
NX, NY = 3172, 1026
MIDDLE = (NY - 1) // 2


def header(lamp='Ne', angle=20.0, grating='PG0900', obstype='ARC'):
    return fits.Header({
        'OBJECT': obstype, 'OBSTYPE': obstype, 'LAMPID': lamp, 'GRATING': grating,
        'GRTILT': angle, 'GR-ANGLE': angle, 'CAMANG': 2 * angle, 'CCDSUM': '2 4',
        'DATE-OBS': '2026-12-21', 'BVISITID': '1'})


def truth(head, shift=2.5):
    """A solution that is a few A away from the model, with a curved slit."""
    x = np.arange(NX)
    u = 2 * x / (NX - 1) - 1
    wave = arcwave.model_wave(head, x) + shift + 0.8 * u + 0.4 * u ** 2
    bend = 1.2e-4
    return {'w_coef': list(np.polynomial.legendre.legfit(u, wave, 6)),
            'pm': [0, NX - 1], 'n': NX, 'z_coef': [0.0, 2 * bend * 520, -bend],
            'zx_coef': [[0.0, 0.012, -1.2e-5]]}


def make_arc(folder, head, sol, lamp=None, name='mbxgpP202612210010.fits'):
    """Write an arc with this solution and the lines of a lamp."""
    lines = arcwave.read_lines(lamp or head['LAMPID'])
    rng = np.random.default_rng(1)
    strength = np.minimum(lines[:, 1], np.percentile(lines[:, 1], 90)) ** 0.7
    strength *= 5000 / strength.max()
    centre = saltwave.pixel_to_wave(sol, np.arange(NX), MIDDLE, NY)
    fine = np.arange(centre[0] - 60, centre[-1] + 60, 0.3)
    flux = np.zeros(len(fine))
    for wave, height in zip(lines[:, 0], strength):
        near = np.abs(fine - wave) < 15
        flux[near] += height * np.exp(-0.5 * ((fine[near] - wave) / 2.6) ** 2)
    data = np.array([np.interp(saltwave.pixel_to_wave(sol, np.arange(NX), y, NY),
                               fine, flux) for y in range(NY)])
    data += rng.normal(20, 3, data.shape)
    for first, last in saltwave.DEFAULT_GAPS[2]:
        data[:, first:last + 1] = 0
    path = os.path.join(folder, name)
    fits.HDUList([fits.PrimaryHDU(header=head), fits.ImageHDU(
        data.astype(np.float32), name='SCI')]).writeto(path)
    return path


@pytest.mark.parametrize('lamp, angle', [('Ne', 20.0), ('Ar', 13.25)])
def test_an_arc_is_solved_from_its_header_alone(tmp_path, lamp, angle):
    head = header(lamp, angle)
    sol = truth(head)
    ours = arcwave.solve(make_arc(tmp_path, head, sol))
    assert ours['problems'] == []
    lines = ours['details']['x']
    x = np.linspace(lines.min(), lines.max(), 30)
    for row in (100, 300, MIDDLE, 800, 950):
        off = saltwave.pixel_to_wave(ours, x, row, NY) - \
            saltwave.pixel_to_wave(sol, x, row, NY)
        assert abs(off).max() < 0.3
    assert ours['reference'] == 'mbxgpP202612210010'
    # The plots are made, and sorting can use the solution
    arcwave.plot_lines(str(tmp_path / 'lines.png'), 'lines', ours)
    arcwave.plot_slit(str(tmp_path / 'slit.png'), 'slit', ours)
    assert len(os.listdir(tmp_path)) == 3
    assert len(saltwave.dead_columns(ours, NY, 2, [])) == 3
    assert any('identified' not in line for line in arcwave.describe(ours))


def test_a_wrong_lamp_is_not_trusted(tmp_path):
    head = header('Ar')
    path = make_arc(tmp_path, head, truth(head), lamp='Ne')
    try:
        assert arcwave.solve(path)['problems']
    except arcwave.ArcError:
        pass


@pytest.mark.parametrize('lamp, scale', [('Ne', 0), ('NONE', 1)])
def test_no_lines_or_no_lamp_is_an_error(tmp_path, lamp, scale):
    head = header(lamp)
    path = make_arc(tmp_path, head, truth(head), lamp='Ne')
    with fits.open(path, mode='update') as hdul:
        hdul['SCI'].data = scale * hdul['SCI'].data
    with pytest.raises(saltwave.WaveError):
        arcwave.solve(path)


def test_another_night_helps_with_an_unknown_grating(tmp_path, monkeypatch):
    head = header()
    sol = truth(head)
    path = make_arc(tmp_path, head, sol)
    monkeypatch.delitem(arcwave.GRATINGS, 'PG0900')
    earlier = dict(sol, night='20261109', key='earlier', setting={
        'xbin': 2, 'ybin': 4, 'grating': 'PG0900', 'ga': 20.0, 'ca': 40.0,
        'block': '1'})
    ours = arcwave.solve(path, [earlier])
    assert ours['guess'] == 'the solution of night 20261109'
    assert ours['problems'] == []
    # and without it, the model still works, from further away
    ours = arcwave.solve(path)
    assert ours['guess'] == 'the grating equation' and ours['problems'] == []


def test_the_closest_arc_with_the_same_setting_is_used(tmp_path):
    def write(name, head):
        path = str(tmp_path / (name + '.fits'))
        fits.PrimaryHDU(header=head).writeto(path)
        return {'original': path}
    frames = {name: write(name, head) for name, head in {
        'mbxgpP202612210066': header(angle=21.125),
        'mbxgpP202612210069': header(),
        'mbxgpP202612210060': header(),
        'mbxgpP202612210067': header(obstype='OBJECT'),
        'mbxgpP202612220068': header()}.items()}

    def numbers(samenight):
        return [os.path.basename(path)[6:18] for path in inputs.arcs_for(
            'mbxgpP202612210068', header(), frames, samenight)]
    assert numbers(True) == ['202612210069', '202612210060']
    assert numbers(False) == ['202612210069', '202612210060', '202612220068']


def test_bad_pixels_come_with_the_pipeline(tmp_path):
    with fits.open(os.path.join(saltwave.BAD_PIXELS, 'mRSSBpm2x4.fits.gz')) as hdul:
        mask = hdul['BPM'].data > 0
    data = np.where(mask, 1000.0, 5.0)
    saltwave.replace_bad_pixels(data, header(), [str(tmp_path)])
    partly = ~mask.all(axis=1)
    assert mask.shape == (NY, NX) and (data[partly] == 5).all()


def test_our_bad_pixels_are_added_to_those_of_salt(tmp_path):
    """Also next to SALT's own mask, and for another binning along the slit."""
    empty = np.zeros((NY, NX), dtype=np.uint8)
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(empty, name='BPM')]).writeto(
        tmp_path / 'mRSSBpm2x4.fits')
    extra = saltwave.extra_bad_pixels(header(), (NY, NX))
    assert extra[238:536, 460].all() and not extra[237, 460] and not extra[536, 460]
    data = np.where(extra, 1000.0, 5.0)
    saltwave.replace_bad_pixels(data, header(), [str(tmp_path)])
    assert (data == 5).all()

    head = header()
    head['CCDSUM'] = '2 2'
    finer = saltwave.extra_bad_pixels(head, (2 * NY, NX))
    assert (finer[::2] == extra).all() and (finer[1::2] == extra).all()
    head['CCDSUM'] = '4 4'
    assert not saltwave.extra_bad_pixels(head, (NY, NX // 2)).any()


def test_our_bad_pixels_are_replaced_in_a_wr_frame():
    """With the values that SALT filled in from them."""
    head = header(angle=13.25)
    sol = truth(head)
    ends = saltwave.pixel_to_wave(sol, np.array([0, NX - 1]), MIDDLE, NY)
    sol.update(w_min=ends[0], w_max=ends[1])
    salt, extra = saltwave.bad_pixels(head, (NY, NX), [])
    data = np.where(extra, 6.0, 5.0)
    saltwave.interpolate_over(data, salt)
    frame = saltwave.rectify(data, sol).astype(float)
    there = frame > 0
    assert (frame[there] > 5.01).any()
    saltwave.replace_extra_in_wr(frame, head, sol, [])
    assert abs(frame[there] - 5).max() < 1e-5


def test_cosmic_rays_on_a_bright_target_are_noticed():
    sci = np.ones((NY, NX))
    sci[505:515] = 1000
    bpm = np.zeros((NY, NX))
    found = np.zeros((NY, NX))
    found[::20, ::20] = 1
    assert not rusalt_claude.cuts_into_target(sci, bpm, found)
    found[508, ::4] = 1
    assert rusalt_claude.cuts_into_target(sci, bpm, found)


@pytest.mark.skipif(not SAMPLE, reason='RUSALT_SAMPLE is not set')
def test_our_solutions_agree_with_those_of_salt():
    checked = 0
    for salt in saltwave.load_solutions([SAMPLE]):
        path = os.path.join(SAMPLE, salt['reference'] + '.fits')
        if not os.path.exists(path):
            continue
        ours = arcwave.solve(path)
        assert ours['problems'] == []
        # In the central row, where both have lines. SALT's argon line at 3799.4 A
        # is 1.5 A off, so not below 4000 A
        first, last = ours['details']['x'].min(), ours['details']['x'].max()
        line = np.array([p for p, w in zip(salt['pm'], salt['wm'])
                         if w > 4000 and first - 1 < p < last + 1])
        off = saltwave.pixel_to_wave(ours, line, MIDDLE, NY) - \
            saltwave.pixel_to_wave(salt, line, MIDDLE, NY)
        assert abs(off).max() < 1.0 and abs(np.median(off)) < 0.3
        checked += 1
    assert checked
