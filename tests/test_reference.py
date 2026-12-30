# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The README and --help describe every stage and option. Needs no IRAF."""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import rusalt_claude

with open(os.path.join(os.path.dirname(__file__), '..', 'README.md'),
          encoding='utf-8') as fin:
    README = fin.read()


def section(title):
    """The text below a heading of the README, up to the next one like it."""
    return re.search(r'^## %s\n(.*?)^## ' % title, README, re.M | re.S).group(1)


def test_every_stage_is_a_function():
    assert all(callable(getattr(rusalt_claude, s)) for s in rusalt_claude.allstages)


def test_readme_has_all_stages_in_order():
    assert re.findall(r'^\| `(\w+)` \|', section('Stages'), re.M) == \
        rusalt_claude.allstages


def test_readme_has_all_options():
    options = {option for action in rusalt_claude.make_parser()._actions
               for option in action.option_strings} - {'-h', '--help'}
    assert set(re.findall(r'^\| `(--[\w-]+)', section('Options'), re.M)) == options


def test_help_describes_the_stages():
    text = rusalt_claude.make_parser().format_help()
    for name, description in rusalt_claude.STAGES.items():
        assert re.search(r'^  %s +%s$' % (name, re.escape(description)), text, re.M)


def test_links_within_the_readme_work():
    anchors = {re.sub(r'[^\w -]', '', title.lower()).replace(' ', '-')
               for title in re.findall(r'^#+ (.*)$', README, re.M)}
    assert set(re.findall(r'\]\(#([^)]+)\)', README)) <= anchors
