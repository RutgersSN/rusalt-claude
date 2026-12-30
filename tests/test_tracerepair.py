# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Restoring the trace where a cosmic ray was replaced badly. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import tracerepair

ROW = 51                 # counted from 1
COLUMNS = np.arange(900)


def frame(line=0.0, center=450.0, width=6.5, offset=0.0, slope=0.002):
    """A star on a galaxy, and a line of the star or of something next to it."""
    rows = np.arange(100)[:, None]
    middle = ROW - 1 + slope * (COLUMNS - 450)

    def light(shift, sigma):
        return np.exp(-0.5 * ((rows - middle - shift) / sigma) ** 2)
    shape = np.exp(-4 * np.log(2) * ((COLUMNS - center) / width) ** 2)
    truth = (150 + 2000 * light(0, 1.4) + 300 * light(2, 7)
             + 2000 * line * light(offset, 1.4) * shape)
    noise = np.random.default_rng(3).normal(size=truth.shape)
    return truth, truth + 0.7 * np.sqrt(truth) * noise


def repair(data, bad=None):
    bad = np.zeros(data.shape) if bad is None else bad
    return tracerepair.repair(data, bad, [(0, data.shape[1])], [ROW], 4)


def light(data):
    return (data - 150)[ROW - 6:ROW + 5].sum(axis=0)


def test_a_good_trace_is_not_changed():
    data = frame()[1]
    new, places = repair(data)
    assert places == []
    assert np.array_equal(new, data)


def test_a_badly_replaced_cosmic_ray_is_restored():
    truth, data = frame()
    hit = np.s_[ROW - 2:ROW + 1, 300:306]
    data[hit] = 600 + 0.02 * data[hit]
    assert (light(data) / light(truth))[300:306].max() < 0.75
    new, places = repair(data)
    assert len(places) == 1
    row, first, last, change = places[0]
    assert row == ROW and abs(first - 300) <= 1 and abs(last - 305) <= 1 and change < -0.2
    assert (light(new) / light(truth))[298:308] == pytest.approx(1, abs=0.06)
    # and nothing else has changed
    assert np.array_equal(new[:, :297], data[:, :297])
    assert np.array_equal(new[:, 309:], data[:, 309:])


@pytest.mark.parametrize('step', [0.0, 0.25, 0.5, 0.75])
def test_resampling_does_not_hide_it(step):
    truth, data = frame()
    hit = np.s_[ROW - 2:ROW + 1, 300:306]
    data[hit] = 600 + 0.02 * data[hit]
    # as the correction with sky lines does
    data[:, 1:] = (1 - step) * data[:, 1:] + step * data[:, :-1]
    new, places = repair(data)
    assert len(places) == 1
    assert (light(new) / light(truth))[298:309] == pytest.approx(1, abs=0.06)


def test_a_remaining_cosmic_ray_is_removed():
    truth, data = frame()
    data[ROW - 3, 500:502] += 1500
    new, places = repair(data)
    assert len(places) == 1
    assert (light(new) / light(truth))[498:504] == pytest.approx(1, abs=0.06)


@pytest.mark.parametrize('line', [-0.8, -0.3, 0.5, 3.0])
@pytest.mark.parametrize('width', [4.9, 6.5, 12.0])
@pytest.mark.parametrize('offset', [0.0, 3.0])
def test_real_lines_are_kept(line, width, offset):
    if offset and line < 0:
        line *= 0.1      # only the light of the galaxy can be absorbed there
    data = frame(line, 450.4, width, offset)[1]
    new, places = repair(data)
    assert places == []
    assert np.array_equal(new, data)


def test_bad_columns_and_the_end_of_the_frame():
    data = frame()[1]
    bad = np.zeros(data.shape)
    bad[:, 200:210] = 1
    data[:, 200:210] = 0
    new, places = repair(data, bad)
    assert places == []
    assert tracerepair.repair(data, bad, [(0, 900)], [3, 98], 4)[1] == []
    assert np.array_equal(new, data)
