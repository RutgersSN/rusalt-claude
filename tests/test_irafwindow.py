# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Tests of the questions in PyRAF's window."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import irafwindow


@pytest.mark.parametrize('question, short', [
    ('Trace apertures for fix/sci13.25fix0061[SCI]?', 'Trace apertures?'),
    ('Fit curve to aperture 1 of fix/sci13.25fix0061[SCI] interactively',
     'Fit curve to aperture 1 interactively?'),
    ('Write apertures for fix/sci13.25fix0061[SCI] to database',
     'Write apertures to database?'),
    ('', '')])
def test_questions_are_shortened(question, short):
    assert irafwindow.shorten(question) == short


class FakeWindow:
    """Just enough of PyRAF's window for keep_keyboard."""

    def __init__(self, focus, typing=False):
        self.taken = 0
        self.focus = focus
        self.gwidget = self.top = self.tk = self
        self.status = self
        self._entryTyping = self
        self.typing = typing

    def __str__(self):
        return '.plot'

    def get(self):
        return self.typing

    def call(self, *args):
        return {'focus': self.focus, 'winfo': '.plot', 'tk': 'aqua'}[args[0]]

    def after(self, *args):
        pass

    def focus_force(self):
        self.taken += 1

    def forceFocus(self, cursorToo=True):
        self.taken += 1


@pytest.mark.parametrize('in_front, seconds, focus, typing, taken', [
    (True, 9, '.plot', False, 0),           # all is well
    (True, 9, '.plot.button', False, 1),    # elsewhere in the window
    (True, 9, '', False, 1),                # nowhere
    (True, 9, '.plot.box', True, 0),        # the user types in the box
    (False, 0, '', False, 1),               # another program took it at the start
    (False, 9, '', False, 0)])              # the user went to another program
def test_plot_keeps_the_keyboard(monkeypatch, in_front, seconds, focus, typing, taken):
    monkeypatch.setattr(irafwindow, 'app_is_active', lambda: in_front)
    window = FakeWindow(focus, typing)
    window.waiting_since = irafwindow.time.monotonic() - seconds
    irafwindow.keep_keyboard(window, window.waiting_since)
    assert window.taken == taken


@pytest.mark.parametrize('x, y, inside', [
    (0.5, 0.5, True), (0.1, 0.9, True),
    (0, 0.4, False), (1, 0.4, False), (0.4, 0, False), (0.4, 1, False)])
def test_pointer_is_not_moved_to_the_edge(x, y, inside):
    assert irafwindow.in_plot(x, y) == inside
