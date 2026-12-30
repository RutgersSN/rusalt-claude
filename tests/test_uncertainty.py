# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The uncertainty of the combined spectrum. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import uncertainty

SIZE = 4000
WAVE = np.arange(SIZE)


def exposures(noise=1.0, fringes=0.0, slope=0.0, count=2, seed=1):
    """Spectra of the same target, each with its own noise and fringes."""
    rng = np.random.default_rng(seed)
    specs = 100 + rng.normal(0, noise, (count, SIZE))
    for i in range(count):
        specs[i] += fringes * np.sqrt(2) * np.sin(WAVE / 6 + 2 * np.pi * i / count)
        specs[i] += slope * i * WAVE / SIZE
    return specs, np.full((count, SIZE), noise)


@pytest.mark.parametrize('count', [2, 4])
def test_only_noise(count):
    error, _ = uncertainty.combine(1.0, *exposures(count=count))
    assert np.median(error) == pytest.approx(1 / np.sqrt(count), rel=0.05)
    assert error.max() < 1.3 / np.sqrt(count)


def test_fringes_are_added():
    # opposite fringes: each spectrum is off by 5, and noise is negligible
    error, text = uncertainty.combine(1.0, *exposures(noise=0.1, fringes=5.0))
    assert np.median(error) == pytest.approx(5.0, rel=0.1)
    assert 'disagree' in text


def test_wide_differences_are_not_counted():
    error, _ = uncertainty.combine(1.0, *exposures(slope=20.0))
    assert np.median(error) == pytest.approx(1 / np.sqrt(2), rel=0.05)


def test_one_spectrum_uses_the_closest_overlap():
    specs, errors = exposures(noise=0.1, fringes=5.0)
    specs[1, 2000:] = np.nan
    error, _ = uncertainty.combine(1.0, specs, errors)
    # fringes of 5 in one spectrum, and of 5 * sqrt(2) / sqrt(2) in the average
    assert np.median(error[2500:]) == pytest.approx(
        np.sqrt(2) * np.median(error[500:1500]), rel=0.15)


def test_no_overlap_and_no_data():
    specs, errors = exposures()
    specs[0, 1900:] = np.nan
    specs[1, :2100] = np.nan
    error, text = uncertainty.combine(1.0, specs, errors)
    assert 'noise only' in text
    assert np.isnan(error[1900:2100]).all()
    assert error[:1900] == pytest.approx(1.0)
    assert error[2100:] == pytest.approx(1.0)
