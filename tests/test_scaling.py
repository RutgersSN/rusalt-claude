# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Scaling the spectra before they are combined. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import scaling

EXPOSURES = ['0061'] * 3 + ['0058'] * 3 + ['0057'] * 3
START = [0, 1000, 2000, 700, 1700, 2700, 1500, 2500, 3500]


def spectra(flux, loss, noise=1.0, seed=1):
    """Nine chips of three exposures, each with its own loss of light."""
    rng = np.random.default_rng(seed)
    specs, errors = np.zeros((9, 4600)), np.ones((9, 4600)) * noise
    for i, start in enumerate(START):
        there = slice(start, start + 900)
        true = flux * (1 + 0.3 * np.sin(np.arange(4600) / 300))[there]
        specs[i, there] = true * loss[EXPOSURES[i]] + rng.normal(0, noise, 900)
    return specs, errors


LOSS = {'0061': 0.6, '0058': 1.0, '0057': 1.2}


def test_bright_spectra_are_matched_exactly():
    specs, errors = spectra(1000.0, LOSS)
    factor, error = scaling.factors(specs, errors, EXPOSURES)
    matched = factor * [LOSS[e] for e in EXPOSURES]
    assert matched == pytest.approx(np.full(9, matched.mean()), rel=0.002)
    assert np.log(factor).mean() == pytest.approx(0, abs=1e-9)
    assert error.max() < 0.01


@pytest.mark.parametrize('seed', range(5))
def test_noise_does_not_change_the_scale(seed):
    specs, errors = spectra(0.01, dict.fromkeys(LOSS, 1.0), seed=seed)
    factor, error = scaling.factors(specs, errors, EXPOSURES)
    assert np.all((factor > 0.7) & (factor < 1.4))
    assert error.max() > 0.05


def test_spectra_without_overlap_are_not_scaled():
    specs, errors = spectra(100.0, LOSS)
    factor, _ = scaling.factors(specs[[0, 4]], errors[[0, 4]], ['0061', '0058'])
    assert factor == pytest.approx([1, 1])
