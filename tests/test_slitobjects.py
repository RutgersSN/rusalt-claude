# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The warnings about other objects on the slit. Needs no IRAF."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import slitobjects


def frame(ybin, stars):
    """A frame with stars, given as {row without binning: height}."""
    rows = np.arange(4104 // ybin) * ybin
    profile = 100 + 30 * np.exp(-0.5 * ((rows - 2200) / 400) ** 2)   # sky, galaxy
    for row, height in stars.items():
        profile = profile + height * np.exp(-0.5 * ((rows - row) / 8) ** 2)
    noise = np.random.default_rng(1).normal(0, 5, (len(rows), 1600))
    return profile[:, None] + noise


@pytest.mark.parametrize('ybin', [2, 4])
def test_a_brighter_star_is_reported(ybin):
    objects = slitobjects.find(frame(ybin, {2032: 316, 3116: 375}), ybin)
    assert [row for row, _ in objects] == [3116 // ybin + 1, 2032 // ybin + 1]
    text = slitobjects.before_extraction('f', objects, ybin)
    assert 'near row %d' % (2000 // ybin) in text and '84% as bright' in text
    text = slitobjects.after_extraction('f', 3118 / ybin, objects, ybin)
    assert 'Also on the slit: row %d' % (2032 // ybin + 1) in text
    assert slitobjects.after_extraction('f', 2034 / ybin, objects, ybin) is None


def test_quiet_with_only_a_faint_star():
    objects = slitobjects.find(frame(4, {2032: 5000, 3116: 200}), 4)
    assert len(objects) == 2
    assert slitobjects.before_extraction('f', objects, 4) is None
    assert slitobjects.after_extraction('f', 508, objects, 4) is None


def test_a_much_fainter_target_is_mentioned():
    objects = slitobjects.find(frame(4, {2032: 40, 3116: 5000}), 4)
    assert slitobjects.before_extraction('f', objects, 4) is None
    text = slitobjects.after_extraction('f', 780, objects, 4)
    assert 'row 509 (less than 1% as bright)' in text


def test_only_a_star_far_from_the_usual_row():
    objects = slitobjects.find(frame(4, {3116: 400}), 4)
    text = slitobjects.after_extraction('f', 780, objects, 4)
    assert 'row 780' in text and 'Also' not in text


def test_nothing_on_the_slit():
    objects = slitobjects.find(frame(4, {}), 4)
    assert objects == [] and slitobjects.before_extraction('f', objects, 4) is None
