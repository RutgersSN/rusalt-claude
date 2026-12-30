# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Flux calibration at the ends of the sensitivity curve. Needs no IRAF."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import saltcal

WAVE = np.arange(3500.0, 4500.0, 0.976)
STEEP = 1e15 * np.exp((WAVE - 4000) / 200)       # falls about as fast as RSS's


def test_curve_without_its_ends_is_continued():
    found = saltcal.curve_at(WAVE, WAVE[40:-40], STEEP[40:-40])
    assert np.allclose(found, STEEP, rtol=1e-3)


def test_inside_the_curve_nothing_changes():
    curve = STEEP * (1 + 0.1 * np.sin(WAVE / 30))
    found = saltcal.curve_at(WAVE[40:-40], WAVE, curve)
    assert np.array_equal(found, np.interp(WAVE[40:-40], WAVE, curve))


def test_curve_is_not_continued_far():
    far = saltcal.curve_at(np.array([3000.0, 3440.0]), WAVE, STEEP)
    assert np.allclose(far, STEEP[0] * np.exp(-60 / 200), rtol=1e-3)


def test_flux_is_right_at_the_blue_end(tmp_path):
    extinction = tmp_path / 'extinction.dat'
    extinction.write_text('3000 0.0\n9000 0.0\n')
    counts = 2e-15 * STEEP * 60 * 0.976
    flux, _ = saltcal.flux_calibrate(
        WAVE, counts, np.sqrt(counts), WAVE[40:-40], STEEP[40:-40],
        str(extinction), 1.2, 60)
    assert np.allclose(flux, 2e-15, rtol=1e-2)
