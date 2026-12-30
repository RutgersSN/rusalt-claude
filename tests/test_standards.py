# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Which objects count as standard stars. Needs no IRAF."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import rusalt_claude


@pytest.mark.parametrize('name, table', [
    ('LTT7987', 'mltt7987.dat'), ('LTT 7987', 'mltt7987.dat'),
    ('G24-9', 'mg24_9.dat'), ('EG21', 'meg21.dat'), ('SN2026ahvu', None),
    ('LTT', None), ('d', None), ('', None)])
def test_only_whole_names_match(name, table):
    found = rusalt_claude.standard_table(name)
    assert (found and os.path.basename(found)) == table


def test_mjd_includes_the_time_of_day():
    header = {'DATE-OBS': '2026-11-09', 'UTC-OBS': '18:23:29.202'}
    assert abs(rusalt_claude.start_mjd(header) - 61353.76631021) < 1e-8
