# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The choice of the object on the slit, and the messages about it. Needs no IRAF."""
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


def choose(objects, ybin=4):
    chosen = slitobjects.nearest(objects, ybin)
    return chosen, slitobjects.before_extraction('f', chosen, objects, ybin)


@pytest.mark.parametrize('ybin', [2, 4])
def test_the_target_is_chosen_beside_a_brighter_star(ybin):
    objects = slitobjects.find(frame(ybin, {2032: 316, 3116: 375}), ybin)
    assert [row for row, _ in objects] == [3116 // ybin + 1, 2032 // ybin + 1]
    chosen, text = choose(objects, ybin)
    assert chosen[0] == 2032 // ybin + 1
    assert 'nearest row %d, at row %d (84%% as bright)' % (2000 // ybin, chosen[0]) in text
    assert 'Also on the slit: row %d (the brightest)' % (3116 // ybin + 1) in text
    text = slitobjects.after_extraction('f', 3118 / ybin, objects, ybin)
    assert 'Also on the slit: row %d' % (2032 // ybin + 1) in text
    assert slitobjects.after_extraction('f', 2034 / ybin, objects, ybin) is None


def test_a_faint_star_elsewhere_is_not_mentioned():
    objects = slitobjects.find(frame(4, {2032: 5000, 3116: 200}), 4)
    assert len(objects) == 2
    chosen, text = choose(objects)
    assert chosen[0] == 509 and 'Also' not in text
    assert slitobjects.after_extraction('f', 508, objects, 4) is None


def test_a_much_fainter_target_is_chosen():
    objects = slitobjects.find(frame(4, {2032: 40, 3116: 5000}), 4)
    chosen, text = choose(objects)
    assert chosen[0] == 509 and 'less than 1% as bright' in text
    text = slitobjects.after_extraction('f', 780, objects, 4)
    assert 'row 509 (less than 1% as bright)' in text


def test_only_a_star_far_from_the_usual_row():
    objects = slitobjects.find(frame(4, {3116: 400}), 4)
    chosen, text = choose(objects)
    assert chosen[0] == 780 and 'Nothing was found within 25 rows of row 500' in text
    text = slitobjects.after_extraction('f', 780, objects, 4)
    assert 'row 780' in text and 'Also' not in text


def test_nothing_on_the_slit():
    objects = slitobjects.find(frame(4, {}), 4)
    chosen, text = choose(objects)
    assert objects == [] and chosen is None and 'no clear object' in text


def test_the_entry_for_apall():
    entry = slitobjects.aperture_entry('start', 507, 3172)
    assert entry.startswith('begin\taperture start 1 1586. 507\n\timage\tstart\n')
    assert '\tlow\t-1585. -5.\n\thigh\t1586. 5.\n' in entry
