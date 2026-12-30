#!/usr/bin/env python3
"""cleanup2d: free the disk space of finished reductions.

Deletes the 2D frames that rusalt_claude.py made, and SALT's frames that it unpacked,
if the archive is still there with the same files in it.  Everything small stays: the
finished spectra, the extracted ones, apertures, standard star curves, plots and the log.

Of the science frames in rec/ the headers are kept, because the later stages read
them. So everything from stdsensfunc or fluxcal on can still be repeated, with the same
result. For the stages before that, start with the archive again.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""
import argparse
import os
import re
import shlex
import sys
import tarfile
import time
from glob import escape, glob

from astropy.io import fits

import inputs
import runlog
import skywave

# The folders with 2D frames in a work folder, and the names of those frames
STAGE_FOLDERS = ['rec', 'wav', 'nrm', 'bkg', 'lax', 'fix', 'fxb']
FRAME = r'(sci|arc)\d\d\.\d\d%s\d{4}\.fits$'


def size_text(size):
    """A number of bytes, to read."""
    return '%.1f GB' % (size / 1e9) if size >= 1e9 else '%.1f MB' % (size / 1e6)


def total(paths):
    """The size of files, in bytes."""
    return sum(os.path.getsize(path) for path in paths)


def work_folders(top):
    """The folders with reductions: work/<object>, or work itself (version 1.0)."""
    work = os.path.normpath(os.path.join(top, 'work'))
    return [folder for folder in [work] + sorted(glob(os.path.join(escape(work), '*')))
            if any(os.path.isdir(os.path.join(folder, stage))
                   for stage in STAGE_FOLDERS)]


def frames_2d(work):
    """The 2D frames that the pipeline made, without headers kept by an earlier cleanup."""
    found = []
    for stage in STAGE_FOLDERS:
        for path in sorted(glob(os.path.join(escape(work), stage, '*.fits'))):
            if re.match(FRAME % stage, os.path.basename(path)) and not (
                    stage == 'rec' and skywave.only_header(path)):
                found.append(path)
    return found


def not_extracted(work):
    """The science frames in rec/ without extracted spectra of all three chips."""
    return [os.path.basename(path) for path in sorted(
        glob(os.path.join(escape(work), 'rec', 'sci*rec*.fits')))
        if not all(os.path.exists(os.path.join(
            work, 'x1d', os.path.basename(path).replace('rec', 'x1d').replace(
                '.fits', 'c%d.fits' % chip))) for chip in (1, 2, 3))]


def keep_header(path):
    """Replace a science frame in rec/ by its header, for the later stages.

    The clean stage needs the width of the sky lines too, from the frame in wav/.
    """
    header = fits.getheader(path)
    rectified = os.path.join(os.path.dirname(os.path.dirname(path)), 'wav',
                             os.path.basename(path).replace('rec', 'wav'))
    if os.path.exists(rectified):
        width = skywave.line_width(rectified)
        if width is not None:
            header[skywave.WIDTH] = (width, 'FWHM of sky lines (A)')
    header[skywave.CLEANED_UP] = (True, 'Only the header was kept by cleanup2d')
    # Never without one of the two, also if this is interrupted
    fits.PrimaryHDU(header=header).writeto(path + '.partial', overwrite=True,
                                           output_verify='silentfix')
    os.replace(path + '.partial', path)


def logged_archives(top):
    """The archives in the commands in the log, as full paths."""
    try:
        with open(os.path.join(top, runlog.NAME), encoding='utf-8',
                  errors='replace') as log:
            text = log.read()
    except OSError:
        return []
    found = []
    for command, folder in re.findall(r'^={70}\n.*\n(.*)\nin (.*)$', text, re.M):
        try:
            words = shlex.split(command)
        except ValueError:
            continue
        found += [os.path.join(folder, word) for word in words
                  if inputs.ARCHIVE.search(word)]
    return found


def find_archive(top, name):
    """SALT's archive that was unpacked to the folder name, or None.

    It is looked for in the log, in the folder of the night and up to three above it.
    """
    places = [os.path.abspath(top)]
    for _ in range(3):
        places.append(os.path.dirname(places[-1]))
    near = [path for place in places
            for path in sorted(glob(os.path.join(escape(place), escape(name) + '.t*')))]
    for path in logged_archives(top) + near:
        base = os.path.basename(path)
        if inputs.ARCHIVE.search(base) and inputs.ARCHIVE.sub('', base) == name and \
                os.path.isfile(path):
            return os.path.normpath(path)
    return None


def unpacked(top):
    """The folders with SALT's files, as {folder: (its files, archive or None)}."""
    found = {}
    for kind in ('product', 'wavelengths'):
        for folder in sorted(glob(os.path.join(escape(top), '*', kind))):
            folder = os.path.normpath(folder)
            files = [os.path.join(folder, name) for name in sorted(os.listdir(folder))
                     if inputs.WANTED.match(name)]
            if files:
                name = os.path.basename(os.path.dirname(folder))
                found[folder] = files, find_archive(top, name)
    return found


def in_archive(archive, files):
    """Whether all files are in the archive's product/ folder, with the same size."""
    sizes = {}
    try:
        with tarfile.open(archive, 'r|*') as tar:
            for member in tar:
                parts = member.name.split('/')
                if member.isfile() and 'product' in parts[:-1]:
                    sizes[parts[-1]] = member.size
    except (tarfile.TarError, EOFError, OSError) as error:
        runlog.say('  Could not read %s: %s' % (archive, error))
        return False
    return all(sizes.get(os.path.basename(path)) == os.path.getsize(path)
               for path in files)


def remove(files):
    """Delete files, and their folders if nothing else is in them."""
    for path in files:
        os.remove(path)
    for folder in {os.path.dirname(path) for path in files}:
        if not os.listdir(folder):
            os.rmdir(folder)


def note(top, text):
    """Add a line to the log of the night, if it has one."""
    path = os.path.join(top, runlog.NAME)
    if os.path.exists(path):
        with open(path, 'a', encoding='utf-8') as log:
            log.write('\n%s  cleanup2d: %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S %Z'),
                                               text))


def plan(top):
    """List what can go from the folder of a night, and what stays.

    Returns {work folder: 2D frames} and {folder: (files, archive)}.
    """
    works, products = {}, {}
    print('\n%s:' % os.path.abspath(top))
    row = '  %-9s %9s  %s'
    for work in work_folders(top):
        frames = frames_2d(work)
        if not frames:
            continue
        missing = not_extracted(work)
        if missing:
            print(row % ('KEEP', size_text(total(frames)), work))
            runlog.say('      not finished: no extracted spectra of ' +
                       ', '.join(missing))
        elif not glob(os.path.join(escape(work), 'rec', 'sci*rec*.fits')):
            print(row % ('KEEP', size_text(total(frames)), work))
            print('      there are no science frames in rec/')
        else:
            works[work] = frames
            print(row % ('delete', size_text(total(frames)),
                         '%d 2D frames in %s' % (len(frames), work)))
    for folder, (files, archive) in unpacked(top).items():
        if archive:
            products[folder] = files, archive
            print(row % ('delete', size_text(total(files)),
                         "SALT's files in " + folder))
            print('      if they are all in ' + archive)
        else:
            print(row % ('KEEP', size_text(total(files)), "SALT's files in " + folder))
            print('      their archive was not found')
    loose = glob(os.path.join(escape(top), 'mbx*pP*.fits'))
    if loose:
        print(row % ('KEEP', size_text(total(loose)),
                     "%d of SALT's frames in %s" % (len(loose), top)))
        print('      not unpacked by the pipeline, so there may be no other copy')
    if not works and not products:
        print('  Nothing to delete')
    return works, products


def clean_up(top, works, products):
    """Delete what plan returned. Returns the number of bytes that are free now."""
    freed = 0
    for work, frames in works.items():
        size = total(frames)
        kept = [path for path in frames if os.path.basename(path).startswith('sci') and
                os.path.basename(os.path.dirname(path)) == 'rec']
        for path in kept:
            keep_header(path)
        remove([path for path in frames if path not in kept])
        size -= total(kept)
        print('Deleted the 2D frames in %s' % work)
        note(top, 'deleted the 2D frames in %s (%s)' % (work, size_text(size)))
        freed += size
    for folder, (files, archive) in products.items():
        print('Checking that %s has them all (this can take a minute)' % archive,
              flush=True)
        if not in_archive(archive, files):
            runlog.say('KEPT %s: not all of its files are in the archive' % folder)
            continue
        size = total(files)
        remove(files)
        parent = os.path.dirname(folder)
        if not os.listdir(parent):
            os.rmdir(parent)
        print("Deleted SALT's files in %s" % folder)
        note(top, "deleted SALT's files in %s (%s), which are in %s" % (
            folder, size_text(size), archive))
        freed += size
    return freed


def make_parser():
    """The command line options."""
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description='Delete the 2D frames of finished reductions, which take up '
        'nearly all the space.\n\n'
        "Also deletes SALT's files that the pipeline unpacked, if the archive is still\n"
        'there and has them all. Spectra, apertures, standard stars, plots and logs are\n'
        'kept. Objects that are not extracted yet are left alone. The list is shown\n'
        'first, and nothing is deleted until you type yes.',
        epilog='examples:\n  cleanup2d.py\n  cleanup2d.py 20261103 20261109\n'
        '  cleanup2d.py --dry-run 2026*')
    parser.add_argument('folder', nargs='*', default=['.'],
                        help='The folder of a night, in which rusalt_claude.py was '
                        'started. The default is the current folder.')
    parser.add_argument('--dry-run', action='store_true',
                        help='Only show what would be deleted.')
    parser.add_argument('--yes', action='store_true', help='Delete without asking.')
    return parser


def main():
    """Show what can be deleted, ask, and delete it."""
    args = make_parser().parse_args()
    plans = {}
    for top in args.folder:
        if not os.path.isdir(top):
            sys.exit('There is no folder %s' % top)
        top = os.path.normpath(top)
        # The same folder can be given twice
        if not any(os.path.samefile(top, other) for other in plans):
            plans[top] = plan(top)
    size = sum(total(frames) for works, _ in plans.values() for frames in works.values())
    size += sum(total(files) for _, products in plans.values()
                for files, _ in products.values())
    if not size:
        return
    print('\nIn total: ' + size_text(size))
    if any(works for works, _ in plans.values()):
        runlog.say('The stages from fluxcal on (for a standard star: from stdsensfunc) '
                   'can still be repeated afterwards. For the earlier ones, start with '
                   'the archive or frames again.')
    if args.dry_run:
        print('Nothing was deleted (--dry-run)')
        return
    if not args.yes:
        try:
            answer = input('Delete these permanently? yes or no [no]: ')
        except EOFError:
            answer = ''
        if answer.strip().lower() not in ('y', 'yes'):
            print('Nothing was deleted')
            return
    freed = sum(clean_up(top, *found) for top, found in plans.items())
    print('Freed ' + size_text(freed))


if __name__ == '__main__':
    main()
