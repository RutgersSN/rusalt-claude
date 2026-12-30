# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The log file has what was shown and typed, and the runs one after the other."""
import os
import subprocess
import sys

CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
