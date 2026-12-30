# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The log file has what was shown and typed, and the runs one after the other."""
import os
import subprocess
import sys

import pytest

CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import runlog

SCRIPT = """
import sys
sys.path.insert(0, %r)
import runlog
runlog.start()
print('a result')
print(runlog.ask('keep it? '))
print(repr(sys.stdin.readline()))
assert sys.stdin.readline() == '\\n'
print('a warning', file=sys.stderr)
sys.stdout.flush()
sys.stdout.buffer.write(b'from IRAF\\n')
assert sys.stdout is sys.__stdout__
sys.exit('stopped')
""" % CODE


def run(folder):
    """Run the script above with two typed answers."""
    return subprocess.run([sys.executable, '-c', SCRIPT], cwd=folder, text=True,
                          input='yes\nno\n\n', capture_output=True)


def test_log(tmp_path):
    """Everything is in the log, and still on the screen."""
    result = run(tmp_path)
    assert 'a result' in result.stdout and 'stopped' in result.stderr
    assert 'from IRAF' in result.stdout
    text = (tmp_path / 'rusalt_claude.log').read_text()
    for part in ('a result\n', 'keep it? ', 'yes\n', "'no\\n'", 'a warning\n', '(Return)\n',
                 'from IRAF\n', 'stopped'):
        assert part in text
    assert text.count('keep it?') == 1
    run(tmp_path)
    assert (tmp_path / 'rusalt_claude.log').read_text().startswith(text)


def test_wrap():
    """Long lines are broken between words, and what follows is indented."""
    message = 'WARNING: ' + 'some words ' * 20 + '\n  short\n\n' + '  a b' * 30
    text = runlog.wrap(message)
    lines = text.split('\n')
    assert max(map(len, lines)) <= runlog.WIDTH
    assert lines[0].startswith('WARNING: some') and lines[1].startswith('  words')
    assert '  short' in lines and '' in lines
    assert lines[-1].startswith('    a')
    assert text.split() == message.split()


def test_wrap_keeps_names_and_comments():
    """A long file name stays in one piece, and a comment stays a comment."""
    name = '/a-long/folder-name' * 6 + '/file.fits'
    assert name in runlog.wrap('No correction in %s , so none' % name).split()
    lines = runlog.wrap('# WARNING: ' + 'word ' * 40).split('\n')
    assert len(lines) > 1 and all(line.startswith('# ') for line in lines)


@pytest.mark.parametrize('question', ['Which? ', 'long question ' * 8 + '[yes]: '])
def test_only_the_last_line_is_asked(monkeypatch, capsys, question):
    asked = []
    monkeypatch.setattr('builtins.input', lambda text: asked.append(text) or 'yes')
    assert runlog.ask(question) == 'yes'
    assert '\n' not in asked[0] and asked[0].endswith(question[-2:])
    assert (capsys.readouterr().out + asked[0]).split() == question.split()
