# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Checks of the comparison of SALT's wavelengths with our own. They need no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.dirname(__file__))
import arcwave
import rusalt_claude
import saltwave
import skywave
import wavecheck
from test_arcwave import MIDDLE, NX, NY, header, make_arc, truth

ARC = 'mbxgpP202612210010'
SETTING = {'xbin': 2, 'ybin': 4, 'grating': 'PG0900', 'ga': 20.0, 'ca': 40.0,
           'block': '1'}


def solution(sol, blue=0.0):
    """Like one of SALT's: curved the same everywhere, and blue A off at one end."""
    u = 2 * np.arange(NX) / (NX - 1) - 1
    wave = saltwave.pixel_to_wave(sol, np.arange(NX), MIDDLE, NY)
    wave = wave + blue * ((1 - u) / 2) ** 6
    return dict(sol, zx_coef=[], night='20261221', key='SALT', reference=ARC,
                w_coef=list(np.polynomial.legendre.legfit(u, wave, 8)),
                w_min=wave[0], w_max=wave[-1], setting=SETTING)


def sky_pixels(sol, flexure=0.0):
    """A science frame in original pixels, with sky lines."""
    wave, flux = skywave.load_template()
    smooth = np.convolve(flux / flux.max(), np.ones(25) / 25, mode='same')
    data = np.array([np.interp(saltwave.pixel_to_wave(sol, np.arange(NX), y, NY) -
                               flexure, wave, smooth) for y in range(NY)])
    data += np.random.default_rng(2).normal(0.1, 1e-4, data.shape)
    data[500:510] += 0.5
    return data


@pytest.fixture(scope='module')
def night(tmp_path_factory):
    """The true solution, one of SALT's, ours, and the arc."""
    head = header()
    true = truth(head)
    path = make_arc(tmp_path_factory.mktemp('arc'), head, true, name=ARC + '.fits')
    return true, solution(true, blue=4.0), arcwave.solve(path), path


def test_remap_is_the_same_as_rectifying_again(night):
    _, salt, ours, _ = night
    # Something smooth, for which it does not matter how often it is interpolated
    data = np.array([np.sin(np.arange(NX) / 40 + y / 100) + 2 for y in range(NY)])
    once = saltwave.rectify(data, ours)
    twice = wavecheck.remap(saltwave.rectify(data, salt).astype(float), salt, ours)
    # Except at the ends, where one of them is blank
    assert np.abs(once - twice)[:, 60:-60].max() < 0.01
    there = twice != 0
    assert np.abs(once - twice)[there].max() < 0.01 and there.mean() > 0.97


@pytest.mark.parametrize('flexure', [0.0, 1.5])
def test_ours_is_suggested_if_it_fits_the_sky(night, flexure, tmp_path):
    true, salt, ours, _ = night
    data = saltwave.rectify(sky_pixels(true, flexure), salt).astype(float)
    result = wavecheck.compare(salt, ours, data)
    assert result['largest'] == pytest.approx(4, abs=1.5)
    for key in ('line_rms', 'slit_rms', 'sky_rms'):
        assert result[key][1] < 0.6 * result[key][0], key
    assert wavecheck.suggest(result)[0] == 'ours'
    assert wavecheck.suggest(dict(result, problems=['few lines']))[0] == 'salt'
    assert wavecheck.suggest(dict(result, sky_rms=[0.2, 0.4]))[0] == 'salt'
    assert wavecheck.suggest(dict(result, sky_rms=[None, None]))[0] == 'ours'
    assert len(wavecheck.table(result)) == 14
    wavecheck.plot(str(tmp_path / 'waves.png'), 'title', result)
    assert os.listdir(tmp_path) == ['waves.png']


@pytest.mark.parametrize('choice, answers, ours_used', [
    ('ask', [''], True), ('ask', ['what', 's'], False), ('suggested', [], True),
    ('ours', [], True), ('salt', [], False)])
def test_the_answer_is_followed(night, tmp_path, monkeypatch, choice, answers,
                                ours_used):
    true, salt, ours, path = night
    monkeypatch.setattr(rusalt_claude.runlog, 'ask', lambda _: answers.pop(0))
    monkeypatch.setattr(rusalt_claude, 'warnings', [])
    monkeypatch.setattr(skywave, 'save_and_show', lambda *args, **kwargs: None)
    data = saltwave.rectify(sky_pixels(true), salt).astype(float)
    head, decided = header(obstype='OBJECT'), {}
    for _ in range(2):                   # the second time, nothing is asked
        used = rusalt_claude.update_wavelengths(
            'frame', head, data, salt, {ARC: {'original': path}}, [], {path: ours},
            decided, choice, str(tmp_path / 'waves.png'))
        assert (used is ours) if ours_used else used is None
    assert not answers and head['WAVEDIFF'] > 1
    assert len(rusalt_claude.warnings) == (choice == 'salt')


def test_nothing_is_asked_without_an_arc_or_a_difference(night, monkeypatch):
    true, salt, ours, path = night
    monkeypatch.setattr(rusalt_claude.runlog, 'ask', None)
    data = saltwave.rectify(sky_pixels(true), ours).astype(float)
    same = {key: value for key, value in ours.items() if key != 'problems'}
    for frames, sol in (({}, salt), ({ARC: {'original': path}}, same)):
        assert rusalt_claude.update_wavelengths(
            'frame', header(), data, sol, frames, [], {path: ours}, {}, 'ask',
            'waves.png') is None
