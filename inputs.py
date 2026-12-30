"""Find the frames to reduce: in a SALT archive, in a folder, or given by name.

A frame has a name such as mbxgpP202611090058 and up to two files: the original
(mbxgpP202611090058.fits) and SALT's calibrated one, which ends in _wr.fits.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import os
import re
import shutil
import sys
import tarfile
from glob import escape, glob

from astropy.io import fits

import runlog
import saltwave

ARCHIVE = re.compile(r'\.(tar(\.(bz2|gz|xz))?|tbz2?|tgz)$')
FRAME = re.compile(r'(mbxg?pP\d{12})(_\w+)?\.fits$')
# What is needed from an archive
WANTED = re.compile(r'(mbxg?pP\d{12}(_\w+)?\.fits|mRSSBpm\w*\.fits|.*\.json)$')
# What is needed if it is only used for its wavelength solutions: these, the other
# corrections of SALT, the bad pixels, and the arcs for solutions of our own
SOLUTIONS = re.compile(r'(mbxg?pP\d{12}\.fits|mRSSBpm\w*\.fits|.*\.json)$')


def frame_number(filename):
    """The 4-digit image number of an mbxgpPyyyymmddnnnn*.fits file."""
    match = re.match(r'mbxg?pP\d{8}(\d{4})', os.path.basename(filename))
    return match.group(1) if match else None


def unpack(archive, parent='.', solutions=False):
    """Copy the pipeline's files from an archive's product/ folder.

    They go to parent/<name of the archive>/product, which is returned. If that
    is there already, it is used as it is.  With solutions, only the files with
    the wavelength solutions, SALT's other corrections, the bad pixels and the original
    arcs are copied, to <name of the archive>/wavelengths.
    """
    name = ARCHIVE.sub('', os.path.basename(archive))
    folder = os.path.join(parent, name)
    product = os.path.join(folder, 'product')
    if os.path.isdir(product):
        runlog.say('Using %s, unpacked earlier from %s' % (product, archive))
        return product
    wanted = WANTED
    if solutions:
        wanted = SOLUTIONS
        product = os.path.join(folder, 'wavelengths')
        if os.path.isdir(product):
            return product
    runlog.say('Unpacking %s to %s (this can take a minute)' % (archive, product))
    # Work in a temporary folder, so an interrupted run leaves no partial one
    partial = product + '.partial'
    shutil.rmtree(partial, ignore_errors=True)
    os.makedirs(partial)
    count = 0
    try:
        with tarfile.open(archive, 'r|*') as tar:
            for member in tar:
                parts = member.name.split('/')
                if not member.isfile() or 'product' not in parts[:-1] or \
                        not wanted.match(parts[-1]):
                    continue
                # Only the file name is used, never the path in the archive
                path = os.path.join(partial, parts[-1])
                with tar.extractfile(member) as source, open(path, 'wb') as target:
                    shutil.copyfileobj(source, target)
                if solutions and FRAME.match(parts[-1]) and not is_arc(path):
                    os.remove(path)
                count += parts[-1].endswith('.json' if solutions else '.fits')
    except (tarfile.TarError, EOFError, OSError) as error:
        shutil.rmtree(partial, ignore_errors=True)
        runlog.stop('Could not unpack %s: %s' % (archive, error))
    if count == 0:
        shutil.rmtree(partial, ignore_errors=True)
        runlog.stop('%s has no %s in a product/ folder' % (
            archive, "wavelength solutions (.json)" if solutions else
            'RSS frames (mbxgpP*.fits)'))
    os.rename(partial, product)
    return product


def is_arc(path):
    """Is this frame an arc taken with a grating?"""
    try:
        header = fits.getheader(path)
    except OSError:
        return False
    return str(header.get('OBSTYPE', '')).strip() == 'ARC' and \
        str(header.get('GRATING', '')).startswith('P')


def frames_in(folder):
    """Return {frame name: {'original': file, 'wr': file}} for the RSS frames."""
    frames = {}
    for path in sorted(glob(os.path.join(folder, 'mbx*pP*.fits'))):
        match = FRAME.match(os.path.basename(path))
        if match is None:
            continue
        suffix = match.group(2) or ''
        if suffix == '':
            frames.setdefault(match.group(1), {})['original'] = path
        elif suffix.endswith('_wr'):
            frames.setdefault(match.group(1), {})['wr'] = path
    return frames


def frames_named(path):
    """Like frames_in, for one original frame. Empty if it is something else."""
    match = FRAME.match(os.path.basename(path))
    return {match.group(1): {'original': path}} if match and not match.group(2) \
        else {}


def arcs_for(name, header, frames, samenight=True):
    """The original arcs with a frame's setting and binning, the closest first.

    name is the frame, such as mbxgpP202611090058. With samenight, only arcs of its
    own night count.
    """
    found = []
    night, number = name[-12:-4], int(name[-12:])
    for arc, files in frames.items():
        if 'original' not in files or (samenight and arc[-12:-4] != night):
            continue
        other = fits.getheader(files['original'])
        if str(other.get('OBSTYPE', '')).strip() == 'ARC' and \
                other.get('CCDSUM') == header['CCDSUM'] and \
                str(other.get('GRATING', '')).startswith('P') and \
                setting(other) == setting(header):
            found.append((abs(saltwave.days(arc[-12:-4]) - saltwave.days(night)),
                          abs(int(arc[-12:]) - number), files['original']))
    return [path for _, _, path in sorted(found)]


def collect(paths):
    """Find the frames in archives, folders and files.

    Returns the folders, all their frames, and the names of the frames to
    reduce (None for all of them).
    """
    folders, frames, given = [], {}, {}
    for path in paths:
        if os.path.isdir(path):
            # SALT's unpacked archive has the frames in product/
            product = os.path.join(path, 'product')
            folder = product if os.path.isdir(product) else path
        elif not os.path.exists(path):
            sys.exit('There is no file or folder %s' % path)
        elif ARCHIVE.search(path):
            folder = unpack(path)
        else:
            match = FRAME.match(os.path.basename(path))
            suffix = match.group(2) or '' if match else None
            if suffix is None or (suffix and not suffix.endswith('_wr')):
                runlog.say('Ignoring %s: only mbxgpP*_wr.fits and mbxgpP*.fits '
                           'frames can be used' % path)
                continue
            given.setdefault(match.group(1), {})[
                'wr' if suffix else 'original'] = path
            folder = os.path.dirname(path) or '.'
        if folder not in folders:
            folders.append(folder)
            for name, files in frames_in(folder).items():
                frames.setdefault(name, {}).update(files)
    for name, files in given.items():
        frames[name].update(files)
        if 'wr' not in files:
            # the original was asked for, so do not use SALT's cleaned frame
            frames[name].pop('wr', None)
    if not folders:
        sys.exit('No frames to reduce')
    return folders, frames, set(given) or None


def wavelength_sources(paths):
    """Turn what was given with --wavesol into folders and _wr files.

    Each can be a folder, an archive, or a _wr frame or arc, whose folder is
    searched too.
    """
    sources = []
    for path in paths:
        if os.path.isdir(path):
            product = os.path.join(path, 'product')
            sources.append(product if os.path.isdir(product) else path)
        elif not os.path.exists(path):
            sys.exit('There is no file or folder %s' % path)
        elif ARCHIVE.search(path):
            sources.append(unpack(path, solutions=True))
        elif path.endswith('_wr.fits') or frames_named(path):
            sources.append(path)
        else:
            runlog.stop('--wavesol needs a folder, an archive, a _wr.fits frame or an '
                        'arc (mbxgpP*.fits), not %s' % path)
    return [os.path.abspath(source) for source in sources]


def setting(header):
    """What a standard star must share with the target."""
    return (header['GRATING'].strip(), round(float(header['GRTILT']), 3),
            round(float(header['CAMANG']), 3))


def targets_in(frames, chosen=None):
    """Return {object: {frame name: setting}} for the spectra."""
    targets = {}
    for name in sorted(chosen or frames):
        files = frames[name]
        header = fits.getheader(files.get('original') or files['wr'])
        if str(header.get('OBSTYPE', '')).strip() == 'OBJECT' and \
                str(header.get('GRATING', '')).startswith('P'):
            targets.setdefault(header['OBJECT'].strip(), {})[name] = \
                setting(header)
    return targets


def folder_name(objname):
    """The object's name with characters that are awkward in a folder replaced."""
    return re.sub(r'[^\w.+-]+', '_', objname)


def reductions(top='.'):
    """The objects that were reduced before, as {folder in work/: (object, night)}.

    Both are read from the frames. If there are several nights in a folder, the first
    one counts.
    """
    found = {}
    for path in sorted(glob(os.path.join(escape(top), 'work', '*', 'rec',
                                         'sci*rec*.fits'))):
        folder = os.path.normpath(os.path.dirname(os.path.dirname(path)))
        header = fits.getheader(path)
        objname, night = folder_name(header['OBJECT'].strip()), \
            saltwave.night_of(header)
        if folder in found:
            night = min(night, found[folder][1])
        found[folder] = objname, night
    return found


def work_folder(objname, names):
    """The folder for the intermediate files of an object, such as work/SN2026ahvu.

    names are its frames; the first night counts. Another night of the same object
    gets a folder with its date, such as work/SN2026ahvu-20261112, so that nights are
    never mixed. A folder with a date that is already there (version 1.1 always
    added it) is used again.
    """
    name, night = folder_name(objname), min(name[-12:-4] for name in names)
    plain = os.path.join('work', name)
    dated = '%s-%s' % (plain, night)
    earlier = reductions()
    if dated in earlier:
        return dated
    if earlier.get(plain) == (name, night):
        return plain
    # The name without a date is free if no other night has used it, also in part
    othernight = any(re.fullmatch(re.escape(plain) + r'-\d{8}', folder)
                     for folder in earlier)
    used = any(files for _, _, files in os.walk(plain))
    return dated if othernight or used else plain


def ask_targets(names, descriptions):
    """Let the user pick from a numbered list. Return means all of them."""
    for i, name in enumerate(names):
        print('  %d. %s' % (i + 1, descriptions[name]))
    while True:
        try:
            answer = runlog.ask('Which ones do you want to reduce? Numbers '
                                'separated by commas, or Return for all: ')
        except EOFError:
            sys.exit('Nothing was chosen')
        picks = [a.strip() for a in answer.split(',') if a.strip()]
        if not picks:
            return list(names)
        if all(p.isdigit() and 1 <= int(p) <= len(names) for p in picks):
            return [n for i, n in enumerate(names) if str(i + 1) in
                    [str(int(p)) for p in picks]]
        print('Type numbers from 1 to %d.' % len(names))


def best_standard(target, standards):
    """The standard star with the most of the target's settings.

    Returns its name (or None) and the target's settings that it lacks.
    """
    wanted = set(target.values())
    best = max(standards, default=None, key=lambda name: len(
        wanted & set(standards[name].values())))
    if best is None or not wanted & set(standards[best].values()):
        return None, wanted
    return best, wanted - set(standards[best].values())
