# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The clean stage, with made-up spectra. Needs no IRAF."""
import multiprocessing
import os
import socket
import sys
import threading
import time

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cleaning
import rusalt_claude
import skywave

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


def exposures(flux, noise=0.005):
    """Two exposures. Both have 4600-7000 A, and the rest is in one of them only."""
    rng = np.random.default_rng(5)
    both = [flux * (1 + rng.normal(0, noise, len(WAVE))) for _ in range(2)]
    both[0][WAVE > 7000], both[1][WAVE < 4600] = np.nan, np.nan
    return both


def run_exposures(both, sky=0 * WAVE):
    """Clean their average."""
    return cleaning.clean(WAVE, np.nanmean(both, axis=0), sky, 0 * WAVE + 1, WIDTH, both)


@pytest.mark.parametrize('size, height', [(5, -0.3), (6, 0.2), (8, -0.4)])
@pytest.mark.parametrize('which', [0, 1])
def test_wide_spikes_in_one_exposure_are_removed(which, size, height):
    smooth, _ = spectrum()
    both = exposures(smooth)
    places = range(800, 2900, 300)
    for start in places:
        both[which][start:start + size] *= 1 + height
    cleaned, done = run_exposures(both)
    for start in places:
        assert (done[start:start + size] == 1).all()
    assert (done > 0).sum() < len(places) * (size + 10)
    assert np.abs(cleaned / smooth - 1).max() < 0.03


@pytest.mark.parametrize('fwhm', [5.5, 6.5, 9.0])
@pytest.mark.parametrize('height', [-0.5, 0.1, 3.0])
def test_real_lines_in_all_exposures_are_kept(fwhm, height):
    """Also if they differ in strength, or are cut off where an exposure ends."""
    smooth, _ = spectrum()
    both = exposures(smooth)
    centres = [4300, 4590, 4603, 5000, 5400, 5406, 6200, 6990, 7003, 7800]
    for flux, strength in zip(both, (1, 0.75)):
        for centre in centres:
            flux *= 1 + strength * height * line(centre + 0.3, fwhm)
    _, done = run_exposures(both)
    for centre in centres:
        assert not done[np.abs(WAVE - centre) < fwhm].any()


def test_steep_edges_are_found_in_a_single_exposure():
    smooth, _ = spectrum()
    both = exposures(smooth)
    both[1][3500:3507] *= 0.7
    cleaned, done = run_exposures(both)
    assert (done[3500:3507] == 1).all() and (done > 0).sum() < 17
    assert np.abs(cleaned / smooth - 1).max() < 0.03


def test_differences_at_bright_sky_lines_are_left_to_their_own_limits():
    """3% is less than what is expected at such a sky line."""
    smooth, _ = spectrum()
    both = exposures(smooth, 0.001)
    both[0] *= 1 + 0.06 * line(5577, WIDTH)
    assert run_exposures(both)[1].any()
    assert not run_exposures(both, 20 * line(5577, 2 * WIDTH))[1].any()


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


def proposal(flux, **kwargs):
    return cleaning.Edits(WAVE, flux, *run(flux, **kwargs), WIDTH)


def spiky():
    """A spectrum with three spikes that are found, and its Edits."""
    smooth, flux = spectrum(0.002)
    for start in (1000, 2000, 3000):
        flux[start:start + 2] *= 1.5
    edits = proposal(flux)
    assert len(edits.items) == 3
    return smooth, flux, edits


@pytest.mark.parametrize('answers, chosen', [
    ([''], [1, 2, 3]), (['y'], [1, 2, 3]), (['NO'], None), ([], None),
    (['2', ''], [1, 3]), (['1, 3', 'yes'], [2]), (['2', '2', ''], [1, 2, 3]),
    (['4', 'maybe', '1 2 3', ''], []), (['4500-4510', ''], [1, 2, 3, 4]),
    (['4500-4510, 1', '4', ''], [2, 3]), (['2', 'no'], None)])
def test_go_ahead(monkeypatch, answers, chosen):
    def answer(_):
        if not answers:
            raise EOFError
        return answers.pop(0)
    monkeypatch.setattr('builtins.input', answer)
    _, _, edits = spiky()
    assert rusalt_claude.ask_cleaning(edits) == (chosen is not None)
    assert chosen is None or edits.numbers() == chosen


def test_changes_from_the_plot_are_used(monkeypatch):
    ours, plot = multiprocessing.Pipe()
    _, _, edits = spiky()
    _, _, other = spiky()
    other.toggle(1)
    other.add(4500, 4510)
    plot.send(other.state())
    answers = ['6000-6010', '']
    monkeypatch.setattr('builtins.input', lambda _: answers.pop(0))
    window = skywave.Listener(ours)
    time.sleep(0.2)
    assert rusalt_claude.ask_cleaning(edits, window)
    assert edits.numbers() == [2, 3, 4, 5]
    assert len(plot.recv()[0]) == 5


def test_the_plot_never_waits_for_an_answer():
    """On a Mac, a connection that is not read is full after 8 kB."""
    ours, plot = multiprocessing.Pipe()
    with socket.socket(fileno=os.dup(plot.fileno())) as end:
        end.setsockopt(socket.SOL_SOCKET, socket.SO_SNDBUF, 4096)
    window = skywave.Listener(ours)
    _, _, edits = spiky()

    def click():
        for _ in range(500):
            edits.toggle(1)
            plot.send(edits.state())
    thread = threading.Thread(target=click, daemon=True)
    thread.start()
    thread.join(5)
    assert not thread.is_alive()
    time.sleep(0.2)
    assert len(window.received) == 500


def test_changes_that_are_left_out_restore_the_spectrum():
    smooth, flux, edits = spiky()
    cleaned, done = edits.result()
    assert np.abs(cleaned / smooth - 1).max() < 0.03
    edits.toggle(2)
    cleaned, done = edits.result()
    near = np.abs(WAVE - WAVE[2000]) < 20
    assert np.array_equal(cleaned[near], flux[near]) and not done[near].any()


@pytest.mark.parametrize('height, fwhm', [(0.1, 7), (-0.1, 7), (0.05, 10), (0.5, 3)])
@pytest.mark.parametrize('off', [-6, 0, 6])
def test_a_feature_is_found_near_the_wavelength(height, fwhm, off):
    smooth, flux = spectrum()
    flux *= 1 + height * line(6200, fwhm)
    edits = cleaning.Edits(WAVE, flux, flux.copy(), np.zeros(len(flux), int), WIDTH)
    number = edits.add(6200 + off)
    pixels = edits.items[number - 1][0]
    assert WAVE[pixels[0]] < 6200 < WAVE[pixels[-1]] and len(pixels) < 4 * fwhm + 4
    cleaned, done = edits.result()
    assert np.abs(cleaned / smooth - 1)[done > 0].max() < 0.02
    assert np.array_equal(cleaned[done == 0], flux[done == 0])


def test_ranges():
    smooth, flux = spectrum()
    edits = cleaning.Edits(WAVE, flux, flux.copy(), np.zeros(len(flux), int), WIDTH)
    assert edits.add(100) is None and edits.add(100, 200) is None
    assert edits.add(4100, 8900) is None
    for first, last in ((4000, 4010), (6000, 6020), (6015, 6030), (8990, 9100)):
        assert edits.add(first, last)
    cleaned, done = edits.result()
    assert done.sum() == cleaning.ADDED * (11 + 31 + 10)
    assert np.abs(cleaned / smooth - 1).max() < 0.05


def test_zoom():
    whole, home = (4000, 9000), (4000, 5250)
    first, last = cleaning.zoomed(home, 4500, 2, whole, home)
    assert last - first == 625
    assert (4500 - first) / (last - first) == pytest.approx(500 / 1250)
    assert cleaning.zoomed((4400, 4500), 4450, 0.01, whole, home) == home
    first, last = cleaning.zoomed((4400, 4440), 4420, 5, whole, home)
    assert last - first == cleaning.CLOSEST
    assert cleaning.zoomed((4000, 4100), 4100, 0.5, whole, home)[0] == 4000


def test_finding_the_change_at_a_click():
    _, _, edits = spiky()
    place = WAVE[2000]
    assert edits.at(place, 1) == 2 and edits.at(place + 9, 10) == 2
    assert edits.at(place + 50, 10) is None
    edits.add(place - 10, place + 10)
    assert edits.at(place, 1) == 4


def test_reading_places():
    assert cleaning.read_places('') == []
    assert cleaning.read_places('5461, 6352 - 6340.5 7000') == [
        (5461, None), (6340.5, 6352), (7000, None)]
    for text in ('a', '5461-', '-3', '1-2-3'):
        with pytest.raises(ValueError):
            cleaning.read_places(text)
