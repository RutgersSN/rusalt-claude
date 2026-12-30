"""Keep a log file of everything that the pipeline shows in the terminal.

The log, rusalt_claude.log, is in the folder in which the pipeline runs.  Each run is added at its end, with the date and the command.  It has the
output of the stages, of IRAF and of error messages, and the answers that were typed.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import os
import re
import shlex
import sys
import textwrap
import time

NAME = 'rusalt_claude.log'
WIDTH = 72               # columns, for sentences in the terminal

_file = None             # the open log, if there is one


def write(text):
    """Add text to the log only, not to the terminal."""
    global _file
    if _file is not None:
        try:
            _file.write(text)
            _file.flush()
        except (OSError, ValueError) as error:
            # A full disk, for example, should not stop the reduction
            _file = None
            say('WARNING: the log file is no longer written: %s' % error)


class Logged:
    """A terminal stream that also writes what passes through it to the log."""

    def __init__(self, stream):
        self._stream = stream

    def write(self, text):
        """Show text, and log it."""
        count = self._stream.write(text)
        write(text if isinstance(text, str) else text.decode(errors='replace'))
        return count

    @property
    def buffer(self):
        """The stream for bytes, to which PyRAF writes what IRAF's tasks print."""
        return Logged(self._stream.buffer)

    def readline(self, *args):
        """Read a line that the user types, and log it."""
        line = self._stream.readline(*args)
        write(line if line != '\n' else '(Return)\n')
        return line

    def __getattr__(self, name):
        """Everything else is as in the stream itself."""
        return getattr(self._stream, name)


def wrap(text):
    """Break the lines of a text that are longer than WIDTH, between words.

    What follows is indented a little more than the line itself, also after the # of
    a comment. A file name or a number is never broken, so it can stick out.
    """
    lines = []
    for line in text.split('\n'):
        indent = re.match(r'(# )? *', line).group()
        lines += textwrap.wrap(
            line, WIDTH, subsequent_indent=indent + '  ', expand_tabs=False,
            break_long_words=False, break_on_hyphens=False) or ['']
    return '\n'.join(lines)


def say(text):
    """Print sentences, wrapped. Use print for tables, commands and lists."""
    print(wrap(text))


def stop(text):
    """End the program with a message, wrapped."""
    sys.exit(wrap(text))


def ask(question):
    """Like input(), which does not use the streams above in a terminal.

    A long question is wrapped, and only its last line is given to input.
    """
    global _file
    space = question[len(question.rstrip()):]
    above, newline, question = (wrap(question) + space).rpartition('\n')
    if newline:
        print(above)
    write(question)
    # Without a terminal, it does use them. Then it would be logged twice
    log, _file = _file, None
    try:
        answer = input(question)
    finally:
        _file = log
    write((answer or '(Return)') + '\n')
    return answer


def start():
    """Start logging in the current folder. Call it before PyRAF is loaded."""
    global _file
    try:
        _file = open(NAME, 'a', encoding='utf-8', errors='replace')
    except OSError as error:
        say('WARNING: there will be no log file: %s' % error)
        return
    write('\n%s\n%s\n%s\nin %s\n\n' % (
        '=' * 70, time.strftime('%Y-%m-%d %H:%M:%S %Z'), shlex.join(sys.argv),
        os.getcwd()))
    # PyRAF uses both names of each stream, and compares them
    for name in ('stdin', 'stdout', 'stderr'):
        stream = getattr(sys, name)
        if stream is not None:
            logged = Logged(stream)
            setattr(sys, name, logged)
            setattr(sys, '__%s__' % name, logged)
