"""Changes to PyRAF's plot window, in which apall is used.

It is placed at the right edge of the screen, and ds9 at the left edge.

It is also kept from ignoring the keyboard while apall asks something.  The answer
is typed in a small box below the plot.  PyRAF has two problems there, which make
the window look frozen:

* When the mouse enters the plot, the keyboard moves from the box to the plot,
  which ignores it until the question is answered.
* The question itself is only printed in the terminal, where typing does nothing.

With fix(), the box keeps the keyboard, the question is shown next to it, and it
can also be answered in the terminal.

While apall waits for a key in the plot, such as q, the plot needs the keyboard too.
On a Mac, PyRAF asks for it only once, and does not notice if another program comes to
the front at the same moment.  fix() asks again, and a click in the plot does as well.

It also keeps the mouse pointer free.  apall moves the pointer to the current aperture
after each key.  PyRAF repeats that whenever it draws the plot again, such as when the
window is moved or comes to the front.  If the aperture is outside the part that is
shown, the pointer is even pulled to the edge of the window, so that a click misses the
plot.  With fix(), the pointer is moved only once, and never to the edge.

PyRAF's own files are not changed.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import os
import re
import sys
import termios
import time
import tkinter

import runlog

WIDTH = 620              # room for PyRAF's window, which is 600 pixels wide
TOP = 40                 # below the menu bar of a Mac
CHECK = 100              # how often to check that the plot has the keyboard (ms)
INSIST = 1.0             # how long to take it back from another program (s)
EDGE = 0.01              # this close to the edge, a position is not in the plot (0 to 1)

_question = ''           # the last thing that the IRAF task printed


def ds9_geometry():
    """Size and place of the ds9 window, to the left of PyRAF's window."""
    from pyraf.tools import irafutils
    try:
        irafutils.init_tk_default_root()
        root = tkinter._default_root
        width, height = root.winfo_screenwidth(), root.winfo_screenheight()
    except (AttributeError, tkinter.TclError):
        width, height = 1440, 900
    return '%dx%d+0+%d' % (min(max(width - WIDTH, 500), 1000),
                           min(height - TOP - 80, 800), TOP)


def shorten(question):
    """Leave out the file name, so that the question fits in the window."""
    question = re.sub(r' (for|of) \S+\[\w+\]', '', question.strip())
    return question if not question or question.endswith('?') else question + '?'


def in_plot(x, y):
    """Is this position in the plot? IRAF moves one that is not to the edge."""
    return EDGE < x < 1 - EDGE and EDGE < y < 1 - EDGE


def app_is_active():
    """Is this program in front? Always true if it is not a Mac window."""
    from pyraf import wutil
    if not getattr(wutil, '_has_aqutil', 0):
        return True
    return bool(wutil.aqutil.guiHasFocus())


def keep_keyboard(window, start):
    """Give the plot the keyboard back if it is lost while waiting for a key.

    Another program can only have taken it by accident just after the start. Later, the
    user went there. It is also left alone if it is in the box, or in another window of
    PyRAF, such as a dialog.
    """
    if window.waiting_since != start or not window.gwidget:
        return
    top, plot = window.top, window.gwidget
    typing = getattr(top.status, '_entryTyping', None)
    if not (typing and typing.get()):
        if not app_is_active():
            if time.monotonic() - start < INSIST:
                window.forceFocus(cursorToo=False)
        else:
            focus = str(top.tk.call('focus'))
            # An empty name is no window at all on a Mac, or another program on X11
            if focus != str(plot) and (
                    str(top.tk.call('winfo', 'toplevel', focus)) == str(top) if focus
                    else top.tk.call('tk', 'windowingsystem') == 'aqua'):
                plot.focus_force()
    top.after(CHECK, keep_keyboard, window, start)


def finish():
    """Let PyRAF give the keyboard back to the terminal, when a task is done.

    Otherwise that only happens when the next plot opens, which then can lose it.
    """
    root = tkinter._default_root
    end = time.monotonic() + 0.3
    while root is not None and time.monotonic() < end:
        try:
            root.update()
        except tkinter.TclError:
            break
        time.sleep(0.02)


def fix():
    """Change PyRAF's window. Call it after PyRAF is loaded, before any plot."""
    from pyraf import gki, gkigcur, gkitkbase, gkitkplot, msgiowidget
    window, box = gkitkbase.GkiInteractiveTkBase, msgiowidget.MsgIOWidget
    if getattr(box, 'fixed_by_rusalt', False):
        return
    box.fixed_by_rusalt = True
    create, wait_for_key = window.__init__, gkigcur.Gcursor.startCursorMode
    mouse_enters, readline = window.focusOnGwidget, box.readline
    plot = gkitkplot.GkiTkplotKernel
    draw_again, move_pointer = plot.redraw, plot.tkplot_setcursor
    write_error, write_status = gki.FilterStderr.write, gki.StatusLine.write

    def __init__(self, *args, **kwargs):
        """The window is made. After that, it stays where the user moves it."""
        create(self, *args, **kwargs)
        self.top.update_idletasks()
        left = self.top.winfo_screenwidth() - self.top.winfo_reqwidth() - 5
        self.top.geometry('+%d+%d' % (max(left, 0), TOP))

    def focusOnGwidget(self, event):
        """The mouse enters the plot."""
        status = self.top.status
        if isinstance(status, box) and status._entryTyping.get():
            status._entry.focus_set()
        else:
            mouse_enters(self, event)

    def startCursorMode(self):
        """The task waits for a key in the plot."""
        # (PyRAF binds the click itself, but only to remember where it was)
        click = self.top.bind(
            '<Button-1>', lambda event: event.widget is self.gwidget and
            self.gwidget.focus_force(), add='+')
        start = self.window.waiting_since = time.monotonic()
        self.top.after(CHECK, keep_keyboard, self.window, start)
        try:
            return wait_for_key(self)
        finally:
            self.window.waiting_since = None
            try:
                self.top.unbind('<Button-1>', click)
            except tkinter.TclError:
                pass                             # the window was closed

    def redraw(self, *args):
        """Draw the whole plot again."""
        self.drawing_again = True
        try:
            draw_again(self, *args)
        finally:
            self.drawing_again = False

    def tkplot_setcursor(self, number, x, y):
        """The task moves the pointer to x, y, which are from 0 to 1."""
        if not getattr(self, 'drawing_again', False) and in_plot(x, y):
            move_pointer(self, number, x, y)

    def remember(self, text):
        """The task prints a question in the terminal."""
        global _question
        _question = text
        write_error(self, text)

    def show(self, text):
        """PyRAF shows only the default answer, such as ('yes'):"""
        global _question
        if re.fullmatch(r"\(.*\):", text.strip()) and _question:
            text = shorten(_question) + ' ' + text
            _question = ''
        write_status(self, text)

    def answer(self):
        """Wait for an answer in the box or in the terminal."""
        terminal, in_terminal = None, []
        try:
            if os.isatty(sys.__stdin__.fileno()):
                terminal = sys.__stdin__.fileno()
                # what was typed before the question is not an answer to it
                termios.tcflush(terminal, termios.TCIFLUSH)
        except (AttributeError, OSError, ValueError, termios.error):
            terminal = None

        def typed(*_):
            """A line was typed in the terminal."""
            line = os.read(terminal, 1000)
            if not line:                         # end of file
                self.tk.deletefilehandler(terminal)
                return
            in_terminal.append(line)
            self._entry.delete(0, 'end')
            self._entry.insert(0, line.decode(errors='replace').strip())
            self._enteredText()

        if terminal is not None:
            self.tk.createfilehandler(terminal, 2, typed)       # 2: readable
        try:
            line = readline(self)
        finally:
            if terminal is not None:
                self.tk.deletefilehandler(terminal)
        shown = ' ' + (line.strip() or '(Return)')
        if in_terminal:
            runlog.write(shown + '\n')          # it is on the screen already
        else:
            print(shown, file=sys.__stdout__, flush=True)
        return line

    window.__init__ = __init__
    window.focusOnGwidget = focusOnGwidget
    gkigcur.Gcursor.startCursorMode = startCursorMode
    plot.redraw = redraw
    plot.tkplot_setcursor = tkplot_setcursor
    gki.FilterStderr.write = remember
    gki.StatusLine.write = show
    box.readline = answer
