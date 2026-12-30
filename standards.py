"""Keep reduced standard stars, and find the best one for a target.

The curves of each night and grating are in a folder with the date and the grating:

    standards/20261109.900/std/std13.25sens0036c1.dat   sensitivity (angle, frame, chip)
    standards/20261109.900/tel/telcor.dat               telluric correction

A folder is never changed once it is there.  If the same night is reduced again
with another result, that is saved as 20261109.900_2, which is then preferred.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import os
import re
import shutil
from glob import escape, glob

from astropy.io import fits

import runlog
from saltwave import days, night_of

FOLDER = re.compile(r'(\d{8})\.(\d+)(?:_(\d+))?$')
CURVE = re.compile(r'std(\d\d\.\d\d)sens(\d{4})c\d\.dat$')
# Largest difference in grating angle, as in the fluxcal stage
ANGLE = 0.019


def find_folder(given=None):
    """The folder with the saved standard stars, which may not exist yet.

    Unless it is given, it is the closest folder called "standards" up to three
    levels above the current folder, or else a new one next to it.
    """
    if given:
        return os.path.abspath(given)
    parent = os.getcwd()
    for _ in range(3):
        parent = os.path.dirname(parent)
        if os.path.isdir(os.path.join(parent, 'standards')):
            return os.path.join(parent, 'standards')
    return os.path.abspath(os.path.join('..', 'standards'))


def grating_number(grating):
    """PG0900 as it is in the folder names: 900."""
    return str(int(re.sub(r'\D', '', grating)))


def _contents(files):
    """What is in {name: file}, to compare results."""
    found = {}
    for name, path in files.items():
        with open(path, 'rb') as fin:
            found[name] = fin.read()
    return found


def save(work, folder):
    """Copy a standard star's curves from its work folder; returns the new folders.

    There is one for each night and grating. Nothing is copied if the same result
    was saved before.
    """
    groups = {}
    for path in sorted(glob(os.path.join(work, 'std', '*.dat'))):
        curve = CURVE.match(os.path.basename(path))
        frame = curve and glob(os.path.join(
            work, 'rec', 'sci*rec%s.fits' % curve.group(2)))
        if frame:
            header = fits.getheader(frame[0])
            name = '%s.%s' % (night_of(header),
                              grating_number(header['GRATING']))
            groups.setdefault(name, {})[
                os.path.join('std', os.path.basename(path))] = path
    if not groups:
        print('WARNING: there are no sensitivity curves to save')
    telluric = os.path.join(work, 'tel', 'telcor.dat')
    telluric_error = os.path.join(work, 'tel', 'telerr.dat')
    saved = []
    for name, files in groups.items():
        if os.path.exists(telluric):
            files[os.path.join('tel', 'telcor.dat')] = telluric
            if os.path.exists(telluric_error):
                files[os.path.join('tel', 'telerr.dat')] = telluric_error
        else:
            print('WARNING: there is no telluric correction to save')
        versions = [name]
        while os.path.exists(os.path.join(folder, versions[-1])):
            versions.append('%s_%d' % (name, len(versions) + 1))
        new = os.path.join(folder, versions.pop())
        same = [v for v in versions if _contents(files) == _contents(
            {f: os.path.join(folder, v, f) for f in files
             if os.path.exists(os.path.join(folder, v, f))})]
        if same:
            print('Already saved in ' + os.path.join(folder, same[-1]))
            continue
        # Work in a temporary folder, so an interrupted run leaves no partial one
        partial = new + '.partial'
        shutil.rmtree(partial, ignore_errors=True)
        for target, path in files.items():
            target = os.path.join(partial, target)
            os.makedirs(os.path.dirname(target), exist_ok=True)
            shutil.copyfile(path, target)
        os.rename(partial, new)
        print('Saved the standard star in ' + new)
        if versions:
            runlog.say('  %s has another result for this night and was not changed. '
                       'The new one will be preferred.' %
                       os.path.join(folder, versions[-1]))
        saved.append(new)
    return saved


def best(folder, settings, night):
    """The saved standard star to use for a target.

    settings are the target's (grating, grating angle) pairs.  The standard with
    the most of them is taken, and of those the one from the closest night.
    Returns its folder (or None) and the settings that it lacks.
    """
    choices = []
    for path in glob(os.path.join(escape(folder), '*')):
        match = FOLDER.match(os.path.basename(path))
        if match is None:
            continue
        date, number, version = match.groups()
        curves = [CURVE.match(f) for f in (
            os.listdir(os.path.join(path, 'std'))
            if os.path.isdir(os.path.join(path, 'std')) else [])]
        angles = {float(c.group(1)) for c in curves if c}
        lacking = {(grating, angle) for grating, angle in settings
                   if grating_number(grating) != number or
                   not any(abs(angle - a) < ANGLE for a in angles)}
        if len(lacking) < len(settings):
            choices.append(((-len(lacking), -abs(days(date) - days(night)),
                             date, int(version or 1)), path, lacking))
    if not choices:
        return None, set(settings)
    return max(choices, key=lambda choice: choice[0])[1:]
