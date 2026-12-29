"""The clean stage, with made-up spectra. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cleaning
import rusalt_claude

WAVE = np.arange(4000.0, 9000.0)
WIDTH = 6.5


def line(centre, fwhm):
    return np.exp(-0.5 * ((WAVE - centre) * 2.3548 / fwhm) ** 2)


def spectrum(noise=0.005):
    """A supernova-like spectrum, its sky lines and the telluric correction."""
    smooth = 10 + 3 * np.sin(WAVE / 60) + 2 * np.sin(WAVE / 170)
    rng = np.random.default_rng(4)
    flux = smooth * (1 + rng.normal(0, noise, len(WAVE)))
    return smooth, flux


def run(flux, sky=0 * WAVE, transmission=0 * WAVE + 1):
    return cleaning.clean(WAVE, flux, sky, transmission, WIDTH)


@pytest.mark.parametrize('noise', [0.002, 0.02, 0.1])
def test_a_clean_spectrum_is_left_alone(noise):
    _, flux = spectrum(noise)
    cleaned, done = run(flux)
    assert (done > 0).sum() <= 8
    assert np.array_equal(cleaned[done == 0], flux[done == 0])


@pytest.mark.parametrize('size, height', [(1, 0.2), (2, -0.15), (3, 0.5)])
def test_spikes_are_removed(size, height):
    smooth, flux = spectrum()
    for start in range(500, 4500, 400):
        flux[start:start + size] *= 1 + height
    cleaned, done = run(flux)
    for start in range(500, 4500, 400):
        assert (done[start:start + size] == 1).all()
    assert np.abs(cleaned / smooth - 1).max() < 0.03


@pytest.mark.parametrize('fwhm', [5.5, 6.5, 9.0, 20.0])
@pytest.mark.parametrize('height', [-0.5, 0.1, 3.0])
def test_real_lines_are_kept(fwhm, height):
    _, flux = spectrum()
    for centre in range(4500, 8500, 400):
        flux *= 1 + height * line(centre + 0.3, fwhm)
    cleaned, done = run(flux)
    for centre in range(4500, 8500, 400):
        assert not done[np.abs(WAVE - centre) < fwhm].any()


def test_residuals_are_removed_only_where_expected():
    smooth, flux = spectrum()
    sky, transmission = 20 * line(5577, WIDTH), 1 - 0.7 * line(7605, 30)
    flux *= 1 + 0.2 * line(5577, WIDTH) - 0.2 * line(7600, 8) + \
        0.2 * line(7615, 8) + 0.2 * line(6300, WIDTH)
    cleaned, done = run(flux, sky, transmission)
    assert (done[np.abs(WAVE - 5577) < 5] == 2).all()
    assert (done[np.abs(WAVE - 7607) < 12] == 3).all()
    for pixels, _ in cleaning.changes(done):
        first, last = WAVE[pixels[0]], WAVE[pixels[-1]]
        assert 5560 < first <= last < 5594 or 7550 < first <= last < 7660
    near = np.abs(WAVE - 6300) < 20
    assert np.array_equal(cleaned[near], flux[near])
    assert np.abs(cleaned / smooth - 1)[~near].max() < 0.04


@pytest.mark.parametrize('answers, chosen', [
    ([''], {1, 2, 3}), (['y'], {1, 2, 3}), (['NO'], None), ([], None),
    (['2'], {1, 3}), (['1, 3'], {2}), (['4', 'maybe', '1 2 3'], set())])
def test_go_ahead(monkeypatch, answers, chosen):
    def answer(_):
        if not answers:
            raise EOFError
        return answers.pop(0)
    monkeypatch.setattr('builtins.input', answer)
    assert rusalt_claude.ask_cleaning(3) == chosen
