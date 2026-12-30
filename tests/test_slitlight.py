# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The slit response from sky lines. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import slitlight

WAVE = 6000 + 0.97 * np.arange(3172)
FWHM = 6.0


def frame(ybin, lines=slitlight.LINES):
    """A sky frame with a known loss of light, a bright target and its halo."""
    ny = 4104 // ybin
    rows = np.arange(ny)
    loss = 1 - 0.4 * (2 * rows / ny - 1) ** 2 - 0.05 * (2 * rows / ny - 1)
    sky = np.full(len(WAVE), 100.0)
    for line in lines:
        sky += 400 * np.exp(-0.5 * ((WAVE - line) / (FWHM / 2.355)) ** 2)
    away = abs(rows - ny // 2) * ybin
    star = 50000 * np.exp(-0.5 * (away / 8.0) ** 2) + 300 / (1 + (away / 200) ** 2)
    data = (sky + star[:, None]) * loss[:, None]
    data += np.random.default_rng(1).normal(0, 1, data.shape) * np.sqrt(data)
    return data, np.zeros(data.shape), loss / loss[ny // 2]


@pytest.mark.parametrize('ybin', [2, 4])
def test_the_loss_is_measured_and_not_the_target(ybin):
    data, bpm, loss = frame(ybin)
    response, _ = slitlight.response(data, bpm, WAVE, ybin, FWHM)
    first, last = slitlight.ROWS[0] // ybin, slitlight.ROWS[1] // ybin
    assert response[len(data) // 2] == pytest.approx(1)
    assert np.abs(response / loss - 1)[first:last].max() < 0.02


def test_no_response_without_usable_lines():
    data, bpm, _ = frame(4, lines=())
    assert slitlight.response(data, bpm, WAVE, 4, FWHM)[0] is None
    data, bpm, _ = frame(4)
    assert slitlight.response(data, bpm, WAVE, 4, 14.0)[0] is None
    bpm[:] = 1
    assert slitlight.response(data, bpm, WAVE, 4, FWHM)[0] is None
