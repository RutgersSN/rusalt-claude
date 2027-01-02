#!/usr/bin/env python3
"""rusalt_claude: reduce long-slit spectra from the RSS spectrograph on SALT.

Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)

Starts from the wavelength calibrated frames that SALT delivers
(mbxgpP*_wr.fits), or from the original ones (mbxgpP*.fits) and SALT's wavelength
solution.  We also work out our own from the arcs, which replaces SALT's if you want, or if
there is none yet.  The final products are flux calibrated and telluric corrected
spectra.

This is the Python 3 successor of rusaltF.py, and still uses its method and much
of its code.  IRAF is called through PyRAF.  See README.md for how to
install and run it, and for the bugs of rusaltF.py that were fixed.

Start in a folder for the night. Each object has its own work folder, work/<object>,
or work/<object>-<night> for a second night in the same place. The finished spectra
and the log are in the folder where the pipeline was started.

Stages, in order, with the folder in the work folder that each one writes:

    sorting        rec/   collect the frames, with SALT's wavelengths or our own
    skylines       wav/   compare the wavelengths with sky lines; correct if asked
    slitnormalize  nrm/   correct for light lost towards the ends of the slit
    background     bkg/   subtract the sky
    lax            lax/   find cosmic rays that SALT has not removed
    fixpix         fix/   replace cosmic rays (fxb/ is without the sky)
    extract        x1d/   extract the spectra with apall
    split1d        x1d/   split each spectrum into its three chips
    stdsensfunc    std/   sensitivity curves (standard stars only)
    fluxcal        flx/   flux calibrate
    trim           trm/   cut off the edges of the chips
    speccombine           sci_com.fits: all frames combined, barycentric
    mktelluric     tel/   telluric correction (standard stars only)
    savestandard          standards/: kept for other nights (standard stars only)
    telluric              final.fits: with the telluric bands divided out
    clean                 clean.fits: residuals and spikes removed (not for standard
                          stars). Copied to <object>-SALT-<night>.fits, _err.fits
                          and .dat, in the folder where the pipeline was started
    plot                  <object>-SALT-<night>.png and .pdf, in the same folder. For a
                          standard star in standards/, with its reference

The other modules are inputs.py (finding the frames), saltwave.py (SALT's
wavelength solutions), arcwave.py (our own, from arcs), wavecheck.py (comparing
the two), skywave.py (sky lines), slitlight.py (slit response), slitobjects.py
(warnings about other objects on the slit), cosmics.py (check of SALT's
cosmic ray cleaning), tracerepair.py (restoring pixels that such cleaning spoiled),
saltcal.py (sensitivity and flux calibration), scaling.py
(matching the spectra to combine), uncertainty.py (their uncertainty), standards.py
(saved standard stars), cleaning.py (removing residuals and spikes), finalplot.py (the
plot of the finished spectrum), runlog.py (the log file) and irafwindow.py (questions in
PyRAF's window).  cleanup2d.py is a separate command, which deletes the 2D frames of
finished reductions.
"""
import argparse
import functools
import os
import pwd
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
from glob import escape, glob

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy import interpolate, ndimage, optimize
from scipy.signal import savgol_filter

import arcwave
import cleaning
import cosmics
import finalplot
import inputs
import irafwindow
import runlog
import saltcal
import saltwave
import scaling
import skywave
import slitlight
import slitobjects
import standards
import tracerepair
import uncertainty
import wavecheck

# In the headers and on the plots. The same as the newest version in the README
VERSION = '1.3.1'

# Line lists, standard stars and the extinction curve
# (realpath, so that the script also works through a link)
datapath = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'data')
stdspath = os.path.join(datapath, 'standards', 'spectroscopic')
extfile = os.path.join(datapath, 'site', 'suth_extinct.dat')

# Correct for the light lost towards the ends of the slit, measured from sky lines
# (see slitlight.py).  It only changes targets that are not in the middle.
APPLY_SLIT_RESPONSE = True

# The stages, in order, as --help describes them
STAGES = {
    'sorting': "collect the frames, with wavelengths",
    'skylines': 'compare the wavelengths with sky lines; correct if asked',
    'slitnormalize': 'correct for light lost towards the ends of the slit',
    'background': 'subtract the sky',
    'lax': 'find cosmic rays that SALT has not removed',
    'fixpix': 'replace cosmic rays',
    'extract': 'extract the spectra with apall',
    'split1d': 'split each spectrum into its three chips',
    'stdsensfunc': 'make the sensitivity curves (standard stars only)',
    'fluxcal': 'calibrate the flux with the standard star',
    'trim': 'cut off the edges of the chips',
    'speccombine': 'combine all exposures and chips',
    'mktelluric': 'make the telluric correction (standard stars only)',
    'savestandard': 'save the results for other nights (standard stars only)',
    'telluric': 'divide out the telluric bands',
    'clean': 'remove residuals and spikes; save the finished spectrum',
    'plot': 'plot the finished spectrum, or a standard star and its reference'}
allstages = list(STAGES)

# Warn if the scaling between spectra is less certain than this (0.05 is 5%)
UNCERTAIN_SCALE = 0.05

# The names of the columns in the text file with the finished spectrum, just above the data
TEXT_HEADER = ('# wavelength_air_Ang flux_erg/cm2/s/Ang '
               'uncertainty_erg/cm2/s/Ang\n')

# Longest time to wait until ds9 shows an image (s)
DS9_WAIT = 20.0

# Run apall without its cursor window or ds9 (set by --noninteractive)
interactive = True

# Standard stars are the brightest things in the field, so apall extracts them by
# itself, unless this is set (by --interactive-standards)
interactive_standards = False

# The work folder of the object that is reduced, from where the pipeline was started
workdir = 'work'

# Printed again at the end, where they are not missed
warnings = []

iraf = None


def warn(message):
    """Print a warning now, and again at the end of the run."""
    runlog.say('WARNING: ' + message)
    warnings.append(message)


def in_work(stage):
    """Decorator: run a stage in the work folder, and come back afterwards.

    IRAF has its own idea of the current folder, so it is told too.
    """
    @functools.wraps(stage)
    def wrapped(*args, **kwargs):
        """The stage, in the work folder."""
        back = os.path.relpath('.', workdir)
        iraf.cd(workdir)
        try:
            return stage(*args, **kwargs)
        finally:
            iraf.cd(back)
    return wrapped


def find_files(pattern, missing):
    """The files that match pattern, in order, with a warning if there are none."""
    files = sorted(glob(pattern))
    if not files:
        runlog.say('WARNING: ' + missing)
    return files


def output_name(filename, old, new):
    """The name of a file for the next stage, whose folder is made if needed.

    The folder is also in the name: nrm/sci13.25nrm0061.fits is made from
    wav/sci13.25wav0061.fits.
    """
    os.makedirs(new, exist_ok=True)
    return filename.replace(old, new)


def load_modules():
    """Start IRAF. Only done when a stage is about to run."""
    global iraf
    if iraf is not None:
        return
    os.environ.setdefault('USER', 'iraf')
    if 'iraf' not in os.environ:
        for folder in ('/opt/homebrew/opt/iraf/libexec/',
                       '/usr/local/opt/iraf/libexec/', '/usr/local/lib/iraf/',
                       '/opt/homebrew/lib/iraf/', '/usr/lib/iraf/'):
            if os.path.isdir(folder):
                os.environ['iraf'] = folder
                break
        else:
            runlog.stop('IRAF was not found. Set the environment variable "iraf" '
                        'to its folder, ending in a slash.')
    # Loading PyRAF runs the user's login.cl, which can end with a cd to the home
    # folder (IRAF 2.18 for macOS does), so go back to where we were
    here = os.getcwd()
    from pyraf import iraf as _iraf
    iraf = _iraf
    iraf.cd(here)
    iraf.set(clobber='YES')
    for package in ('onedspec', 'twodspec', 'longslit', 'apextract', 'imutil'):
        getattr(iraf, package)(_doprint=0)
    if interactive:
        irafwindow.fix()


def tofits(filename, data, hdr=None, overwrite=False):
    """Write one array to a FITS file."""
    fits.PrimaryHDU(data, header=hdr).writeto(
        filename, overwrite=overwrite, output_verify='ignore')


def record_reduction(header):
    """Write in a header when and by whom it was reduced, and with which version.

    The plot shows this, also if that is made later or on another computer.
    """
    try:
        user = pwd.getpwuid(os.getuid()).pw_name
    except KeyError:                             # an account without a name
        user = 'unknown'
    header[finalplot.REDUCED] = (time.strftime('%Y-%m-%dT%H:%M:%S', time.gmtime()),
                                 'Reduction finished (UTC)')
    header[finalplot.REDUCER] = ('%s@%s' % (user, socket.gethostname().split('.')[0]),
                                 'Reduced by')
    header[finalplot.PIPELINE] = ('rusalt_claude ' + VERSION, 'Reduced with')


def error_file(filename):
    """The name of the file with the uncertainty of a spectrum.

    It is a separate file, because IRAF does not open one with an extension by its
    name alone.
    """
    return filename.replace('.fits', '_err.fits')


def write_uncertainty(filename, error):
    """Write the uncertainty (1 sigma) of the combined spectrum in filename."""
    header = fits.getheader(filename)
    header['ERRORS'] = (True, 'This is the uncertainty (1 sigma), not the flux')
    tofits(error_file(filename), np.asarray(error, dtype=np.float32), hdr=header,
           overwrite=True)


def read_uncertainty(filename):
    """The uncertainty of a combined spectrum, or None if it was made without."""
    if not os.path.exists(error_file(filename)):
        return None
    return fits.getdata(error_file(filename)).astype(float)


def ds9display(filename):
    """Show a file in ds9 if ds9 is installed; the pipeline works without it.

    A ds9 that is already open is used if xpa can reach it.  Otherwise a new one
    is started and returned, to be closed with ds9close.  Either way, this waits
    until the image is shown.
    """
    path = os.path.abspath(filename)
    commands = ['file ' + path, 'zoom to fit', 'zscale',
                'zscale contrast 0.1', 'raise']
    try:
        if shutil.which('xpaset') and subprocess.run(
                ['xpaget', 'ds9', 'version'], capture_output=True,
                timeout=10).returncode == 0:
            for command in commands:
                subprocess.run(['xpaset', '-p', 'ds9'] + command.split(' ', 1),
                               timeout=10)
        elif shutil.which('ds9'):
            # In its own process group, so that ds9close ends all of it even if
            # the ds9 command is a script that starts the real program
            with tempfile.TemporaryDirectory() as folder:
                # ds9 runs this script last, when the image is shown. Without
                # autosave, ds9 does not ask to restore this window next time
                script = os.path.join(folder, 'ready.tcl')
                ready = os.path.join(folder, 'ready')
                with open(script, 'w') as fout:
                    fout.write('global pds9\nset pds9(autosave) 0\n'
                               'update\nclose [open {%s} w]\n' % ready)
                process = subprocess.Popen(
                    # (SAMP is not needed, and can stop ds9 while it starts)
                    ['ds9', '-samp', 'no',
                     '-geometry', irafwindow.ds9_geometry(), '-zscale',
                     path, '-zoom', 'to', 'fit', '-source', script],
                    start_new_session=True)
                start = time.monotonic()
                while (not os.path.exists(ready) and process.poll() is None and
                       time.monotonic() - start < DS9_WAIT):
                    time.sleep(0.1)
            return process
        else:
            print('ds9 was not found, so the image is not displayed')
    except (OSError, subprocess.SubprocessError) as error:
        runlog.say('Could not display the image in ds9: %s' % error)
    return None


def ds9close(process):
    """Close a ds9 that ds9display started. Any other ds9 is left alone."""
    if process is None:
        return
    for kind in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, kind)
        except (ProcessLookupError, PermissionError):
            break                        # it was closed already
        try:
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            continue
        break


def choose_stages(dostages):
    """Turn "all", "a", "a,b", "a-c" or "a+" into a list of stages."""
    if dostages == 'all':
        return list(allstages)
    if ',' in dostages:
        stages = [s.strip() for s in dostages.split(',')]
    elif '-' in dostages:
        first, last = dostages.split('-')
        if first in allstages and last in allstages:
            return allstages[allstages.index(first):allstages.index(last) + 1]
        stages = [first, last]
    elif dostages.endswith('+'):
        stages = [dostages[:-1]]
        if stages[0] in allstages:
            return allstages[allstages.index(stages[0]):]
    else:
        stages = [dostages]
    for stage in stages:
        if stage not in allstages:
            runlog.stop('"%s" is not a stage. The stages are: %s' % (
                stage, ', '.join(allstages)))
    return stages


def matching_work(name, top='.'):
    """The work folders that name can mean, as {folder: object-night}.

    name is an object, an object with its night (also if the folder has no date), or
    the name of a folder. None means all of them.
    """
    found = {folder: '-'.join(reduced)
             for folder, reduced in inputs.reductions(top).items()}
    if name is None:
        return found
    wanted = inputs.folder_name(name)
    matches = {folder: label for folder, label in found.items() if wanted in (
        os.path.basename(folder), label, label.rpartition('-')[0])}
    # An object with its night is one folder, even if there is a copy of it
    exact = {folder: label for folder, label in matches.items()
             if wanted == os.path.basename(folder) and
             wanted != label.rpartition('-')[0]}
    return exact or matches


def find_work(objname=None):
    """The work folder of an object that was reduced before.

    objname is the object, with its night if there are several, or the name of its
    folder. It is only needed if there are more. Otherwise the user can choose. A work
    folder of version 1.0, without folders for each object, is used as it is.
    """
    if glob('work/rec/sci*rec*.fits') and objname is None:
        return 'work'
    matches = matching_work(objname)
    if not matches:
        runlog.stop('There is no reduction%s in %s. Start with the archive, folder or '
                    'frames from SALT.' % (
                        ' of ' + objname if objname else '', os.path.abspath('work')))
    found = sorted(matches)
    if len(found) > 1:
        print('There is more than one reduction here:')
        if not interactive:
            sys.exit('\n'.join(['  ' + matches[f] for f in found] +
                               ['Choose one with --object']))
        for number, folder in enumerate(found, 1):
            print('  %d. %s, in %s' % (number, matches[folder], folder))
        answer = ''
        while not (answer.isdigit() and 1 <= int(answer) <= len(found)):
            try:
                answer = runlog.ask('Which one? Type its number: ').strip()
            except EOFError:
                sys.exit('Nothing was chosen')
        found = [found[int(answer) - 1]]
    return found[0]


def find_std_folder(stdsfolder, subfolder):
    """Find the standard star's work folder.

    It can be given itself, by its name in our own work/, as the star with its night,
    or as the folder in which the standard star was reduced.
    """
    paths = [stdsfolder, os.path.join('work', stdsfolder),
             os.path.join(stdsfolder, 'work')]
    inside = glob(os.path.join(escape(stdsfolder), 'work', '*', subfolder))
    if len(inside) == 1:
        paths.append(os.path.dirname(inside[0]))
    for path in paths:
        if os.path.isdir(os.path.join(path, subfolder)):
            return os.path.abspath(path)
    matches = list(matching_work(stdsfolder))
    return os.path.abspath(matches[0] if len(matches) == 1 else stdsfolder)


def choose_standard(stdsfolder, savedfolder):
    """The folder of the standard star to use for the object that is reduced.

    That is the one that was given, or for a standard star its own. Otherwise it is
    the best one in savedfolder, or our own work folder if there is none.
    """
    frames = glob(os.path.join(escape(workdir), 'rec', 'sci*rec*.fits'))
    if stdsfolder is not None or not frames or isstdstar(frames[0]):
        return stdsfolder or workdir
    settings, nights = set(), []
    for f in frames:
        header = fits.getheader(f)
        settings.add((header['GRATING'].strip(),
                      float(os.path.basename(f)[3:8])))
        nights.append(saltwave.night_of(header))
    found, missing = standards.best(savedfolder, settings, min(nights))
    if found is None:
        runlog.say('No saved standard star in %s has the same grating and angle' %
                   savedfolder)
        return workdir
    print('Using the saved standard star ' + found)
    for grating, angle in sorted(missing):
        warn('%s has no curve for %s at grating angle %.2f' % (
            found, grating, angle))
    return found


def check_frames(stages):
    """Stop if the stages need 2D frames that cleanup2d has deleted."""
    first = allstages.index('stdsensfunc')
    if 'sorting' in stages or not set(stages) & set(allstages[:first]):
        return
    if any(skywave.only_header(f) for f in glob(
            os.path.join(escape(workdir), 'rec', 'sci*rec*.fits'))):
        runlog.stop('The 2D frames in %s were deleted by cleanup2d.py, and the stages '
                    'before stdsensfunc need them. Start with the archive or frames '
                    'from SALT again, or repeat only fluxcal+ (stdsensfunc+ for a '
                    'standard star).' % workdir)


def run(dostages='all', stdsfolder=None, savedfolder=None, paths=('.',), objname=None,
        wavesources=(), brightstar=False, xsub=False, fromoriginal=False,
        skychoice='ask', cosmicchoice='ask', wavechoice='ask', places=()):
    """Run the chosen stages for one object, in its work folder.

    Each stage reads the output of the one before from a folder in the work folder
    and writes its own there, so stages can also be run one at a time.  The arguments
    are the command line options; paths is the input, and places are the wavelengths
    to clean.
    """
    stages = choose_stages(dostages)
    if 'clean' in stages and 'plot' not in stages:
        stages.append('plot')                # or it would show the old spectrum
    print('Stages: ' + ', '.join(stages))
    print('Work folder: ' + workdir)
    check_frames(stages)
    if stages != ['plot']:                   # the only stage without IRAF
        load_modules()
    savedfolder = standards.find_folder(savedfolder)

    for stage in stages:
        print('\n===== %s =====' % stage)
        if stage == 'sorting':
            sorting(paths, objname, wavesources, fromoriginal,
                    cosmicchoice, wavechoice)
        elif stage == 'skylines':
            skylines(skychoice)
        elif stage == 'lax':
            lax(bright=brightstar)
        elif stage == 'extract':
            extract(xsub=xsub)
        elif stage == 'fluxcal':
            stdsfolder = choose_standard(stdsfolder, savedfolder)
            fluxcal(find_std_folder(stdsfolder, 'std'))
        elif stage == 'telluric':
            stdsfolder = choose_standard(stdsfolder, savedfolder)
            telluric(find_std_folder(stdsfolder, 'tel'))
        elif stage == 'savestandard':
            savestandard(savedfolder)
        elif stage == 'clean':
            clean(places)
        elif stage == 'plot':
            plot(savedfolder)
        else:
            globals()[stage]()
    for warning in warnings:
        runlog.say('\nWARNING: ' + warning)


def run_targets(targets, args, paths):
    """Reduce several objects, each in its own work folder, standard stars first.

    Each one is a separate run of this script, and the command is printed, so
    that it can be repeated by hand.
    """
    stars = {name: frames for name, frames in targets.items()
             if is_standard(name)}
    names = sorted(stars) + sorted(set(targets) - set(stars))
    savedfolder = standards.find_folder(args.standards)
    descriptions = {name: '%s, %d frame%s%s' % (
        name, len(targets[name]), 's' if len(targets[name]) > 1 else '',
        ' (standard star)' if name in stars else '')
        for name in names}
    print('Objects found:')
    if interactive:
        picked = inputs.ask_targets(names, descriptions)
    else:
        print('\n'.join('  ' + descriptions[name] for name in names))
        picked = names
    results = {}
    folders = {name: inputs.work_folder(name, targets[name]) for name in names}
    for name in picked:
        folder = folders[name]
        command = [sys.executable, os.path.realpath(__file__)]
        command += [os.path.abspath(p) for p in paths]
        command += ['--object', name, '--stages', args.stages]
        for source in args.wavesol:
            command += ['--wavesol', source]
        command += ['--standards', savedfolder]
        for option in ('from_original', 'bright', 'xsub', 'noninteractive',
                       'interactive_standards'):
            if getattr(args, option):
                command.append('--' + option.replace('_', '-'))
        for option, value in (('--cosmics', args.cosmics),
                              ('--wavelengths', args.wavelengths),
                              ('--skylines', args.skychoice),
                              ('--clean-also', args.clean_also)):
            if value:
                command += [option, value]
        print('\n' + '#' * 70 + '\n# %s, in %s' % (name, folder))
        if args.stdfolder is not None:
            command += ['--stdfolder', os.path.abspath(args.stdfolder)]
        elif name not in stars:
            star, missing = inputs.best_standard(targets[name], stars)
            saved = None
            if missing:
                # Does a saved one have more of the settings?
                saved, lacking = standards.best(
                    savedfolder, {s[:2] for s in targets[name].values()},
                    min(frame[-12:-4] for frame in targets[name]))
                if len(lacking) >= len({s[:2] for s in missing}):
                    saved = None
            if saved is not None:
                print('# Standard star: %s, saved earlier' % saved)
                for angle in sorted(lacking):
                    runlog.say('# WARNING: it has no curve for %s at grating angle '
                               '%s' % angle)
                command += ['--stdfolder', saved]
            elif star is None:
                runlog.say('# WARNING: no standard star was observed with the same '
                           'gratings and angles, and there is none in %s. '
                           'Reduce one, or give its folder with --stdfolder, to '
                           'calibrate the flux.' % savedfolder)
            elif results.get(star, 'done') != 'done':
                print('# Skipped, because its standard star %s failed' % star)
                results[name] = 'skipped'
                continue
            else:
                print('# Standard star: ' + star)
                for angle in sorted(missing):
                    runlog.say('# WARNING: %s has no frame with %s at grating angle '
                               '%s' % ((star,) + angle[:2]))
                command += ['--stdfolder', folders[star]]
                if star not in picked and not os.path.isdir(
                        os.path.join(folders[star], 'std')):
                    runlog.say('# WARNING: %s has not been reduced yet, so there will '
                               'be no flux calibration' % star)
        print('# ' + shlex.join(command) + '\n' + '#' * 70, flush=True)
        code = subprocess.run(command).returncode
        results[name] = 'done' if code == 0 else 'failed'
        product = 'sci_com.fits' if name in stars else 'final.fits'
        if code == 0 and args.stages == 'all' and not os.path.exists(
                os.path.join(folder, product)):
            results[name] = 'finished without %s, see the warnings' % product
    print('\n' + '#' * 70)
    for name, result in results.items():
        print('# %s: %s, in %s' % (name, result, folders[name]))
    runlog.say('# The finished spectra, and the log %s, are in this folder' %
               runlog.NAME)
    if any(result != 'done' for result in results.values()):
        sys.exit(1)


def get_chipgaps(hdu):
    """Return the column ranges of the two chip gaps and of the dead red edge.

    hdu is a rectified frame with its bad pixel mask in extension 2.  The result is
    three (first, last) pairs, each one pixel wider than the masked columns.
    """
    xbin, ybin = saltwave.binning(hdu[0].header)
    if xbin != 2:
        runlog.stop('Only data binned by 2 in the wavelength direction are supported. '
                    'These are binned by %d.' % xbin)
    # Only the middle of the slit, to avoid bad rows at its ends
    rows = slice(1000 // ybin + 1, 3000 // ybin)
    masked = np.where((hdu[2].data[rows] > 0) | (hdu[1].data[rows] == 0))[1]
    end = hdu[2].data.shape[1] + 1
    gaps = ((np.min(masked[masked > 700]) - 1, np.max(masked[masked < 1300]) + 1),
            (np.min(masked[masked > 1750]) - 1, np.max(masked[masked < 2350]) + 1),
            (np.min(masked[masked > 2900]) - 1, end))
    if any(first >= last for first, last in gaps):
        runlog.say('WARNING: the chip gaps were not found, so fixed columns are used. '
                   'These are safe for PG0300 and PG0900, but check them for PG1800, '
                   'PG2300 and PG3000.')
        gaps = ((1000, 1120), (2080, 2200), (3130, end))
    return gaps


def chip_ranges(hdu):
    """The columns [first, last) of each of the three chips, between the gaps."""
    gap1, gap2, edge = get_chipgaps(hdu)
    return [[0, gap1[0]], [gap1[1] + 1, gap2[0]], [gap2[1] + 1, edge[0]]]


def start_mjd(header):
    """MJD of the start of the exposure, from the date and the time (UTC).

    SALT gives no MJD-OBS, and its DATE-OBS has no time. Without this, astropy
    fills in the MJD of midnight.
    """
    return Time(header['DATE-OBS'].strip() + 'T' + header['UTC-OBS'].strip(),
                scale='utc').mjd


def write_rectified(outfile, data, primary, w1, dw, strips, reference, key):
    """Write a rectified frame with its bad pixel mask to rec/."""
    ny, nx = data.shape
    bpm = np.zeros((ny, nx), dtype=np.float32)
    # SALT fills the chip gaps with interpolated values: mask them again. As
    # before, each gap is a straight strip that covers the curved gap.
    for strip in strips:
        bpm[:, strip] = 1
    primary['MJD-OBS'] = (start_mjd(primary), 'Start of the exposure (UTC)')
    # Cover the other blank regions
    bpm[data == 0] = 1
    data = np.where(bpm == 1, 0.0, data).astype(np.float32)

    sci = fits.ImageHDU(data, name='SCI')
    for key, value, comment in (
            ('CTYPE1', 'LAMBDA', 'Coordinate Type'),
            ('CTYPE2', 'PIXEL', 'Coordinate Type'),
            ('CD1_1', dw, 'WCS: Wavelength Dispersion in angstrom/pixel'),
            ('CD2_1', 0.0, 'WCS: '), ('CD1_2', 0.0, 'WCS: '),
            ('CD2_2', 1.0, 'WCS: '),
            ('CRPIX1', 1.0, 'WCS: X Reference pixel'),
            ('CRPIX2', 0.0, 'WCS: Y Reference pixel'),
            ('CRVAL1', w1, 'WCS: X Reference value'),
            ('CRVAL2', 0.0, 'WCS: Y Reference value'),
            ('CDELT1', 1.0, 'WCS: X pixel size'),
            ('CDELT2', 1.0, 'WCS: Y pixel size'),
            ('DC-FLAG', 0, 'Dispersion Corrected image'),
            ('BPMEXT', 2, 'Extension of the bad pixel mask'),
            ('WAVESOLN', reference, 'Arc frame of the wavelength solution'),
            ('WAVEKEY', key, 'Wavelength solution')):
        sci.header[key] = (value, comment)
    fits.HDUList([fits.PrimaryHDU(header=primary), sci,
                  fits.ImageHDU(bpm, name='BPM')]).writeto(
        outfile, overwrite=True, output_verify='silentfix')


def correct_original(data, primary, folders, name, compared=None):
    """Give an original frame what SALT gives its _wr frames, except the cosmic
    ray cleaning and the wavelengths. This changes data.

    name is its file. compared is SALT's _wr frame, if it is to be compared with that.
    """
    saltwave.replace_bad_pixels(data, primary, folders)
    amps = saltwave.gain_corrections(primary, folders)
    if amps:
        why = 'which does not have them yet' if compared is None else (
            'to compare it with %s, which is not corrected again' %
            os.path.basename(compared))
        runlog.say("  %s: applying SALT's amplifier gain corrections to this original "
                   'frame, %s' % (os.path.basename(name), why))
        saltwave.apply_gain(data, amps)
    return data


def count_cosmic_rays(data, crmask):
    """A rougher check, for a frame that cannot be compared with its original."""
    ny, nx = data.shape
    lo, hi = ny // 5, 4 * ny // 5
    profile = np.median(data[lo:hi, nx // 3:2 * nx // 3], axis=1)
    row = lo + int(np.argmax(profile))
    on = crmask[row - 5:row + 6].mean()
    rest = np.delete(crmask, np.s_[row - 20:row + 21], axis=0)[lo:hi].mean()
    if on > 4 * rest:
        runlog.say('  WARNING: SALT flagged %.0f times more cosmic rays on the '
                   'target than on the sky. It has probably cut into the '
                   'spectrum and left false dips. To check that, put the original '
                   'mbxgpP*.fits frame and SALT\'s wavelength_solutions_*.json next '
                   'to this one.' % (on / max(rest, 1e-9)))
        warnings.append("SALT's cosmic ray cleaning has probably cut into the "
                        'target in at least one frame. See the sorting stage.')


def use_original(name, data, original, wave, good, outbase, choice):
    """Has SALT's cleaning cut into the target, and should we undo it?

    Only asks if the loss is significant.
    """
    result = cosmics.check(original, data, good)
    if result is None:
        runlog.say("  SALT's cosmic ray cleaning cannot be checked: the frame differs "
                   'from its original in other ways too')
        return False
    summary = ('lost more than %.0f%% of its flux at %.1f%% of wavelengths '
               '(%.1f%% on the sky)' % (100 * cosmics.LOSS, 100 * result['cut'],
                                        100 * result['cut_sky']))
    if not result['significant']:
        runlog.say("  SALT's cosmic ray cleaning is fine: the target " + summary)
        return False
    runlog.say("  WARNING: SALT's cosmic ray cleaning has cut into the target (row "
               '%d). It %s, mostly at:' % (result['row'], summary))
    for first, last, loss in cosmics.worst_ranges(wave, result):
        print('    %.0f-%.0f A: up to %.0f%%' % (first, last, 100 * loss))
    skywave.save_and_show(
        cosmics.plot, outbase + '_cosmics.png',
        name + ": SALT's cosmic ray cleaning", wave, result,
        show=choice == 'ask')
    print('  Plot: %s_cosmics.png' % outbase)
    if choice == 'ask':
        answer = ''
        while answer not in ('original', 'salt'):
            try:
                answer = runlog.ask(
                    '  Use the original frame, cleaned by our own lax stage, or '
                    "keep SALT's? original, salt [original]: ")
            except EOFError:
                answer = 'salt'
            answer = answer.strip().lower() or 'original'
            answer = {'o': 'original', 's': 'salt'}.get(answer, answer)
        choice = answer
        skywave.close_plots()
    if choice == 'salt':
        warnings.append("SALT's cosmic ray cleaning has cut into the target in "
                        + name + ', which was used anyway. To use the original '
                        'for such frames, run again with --cosmics suggested.')
        return False
    return True


def matching_arc(frames, header, name):
    """The closest arc with a _wr file at the same setting, or ''."""
    arcs = []
    for arc, files in frames.items():
        if 'wr' in files:
            other = fits.getheader(files['wr'])
            if other['OBSTYPE'].strip() == 'ARC' and \
                    other['CCDSUM'] == header['CCDSUM'] and \
                    inputs.setting(other) == inputs.setting(header):
                arcs.append(arc)
    return min(arcs, default='', key=lambda arc: abs(
        int(arc[-12:]) - int(name[-12:])))


def solve_one_arc(arc, header, solutions, folders, solved):
    """Our own wavelength solution from an arc, or None. solved keeps what was done.

    header is of the frame it is for, and solutions can help with the first guess.
    """
    if arc not in solved:
        runlog.say('%s: working out the wavelengths of this arc' %
                   os.path.basename(arc))
        solved[arc] = None
        try:
            sol = arcwave.solve(arc, solutions, folders)
        except saltwave.WaveError as error:
            runlog.say('  no solution: %s' % error)
            return None
        runlog.say('\n'.join(arcwave.describe(sol)))
        plots = '%s/rec/arc%05.2frec%s' % (
            workdir, float(header['GR-ANGLE']), inputs.frame_number(arc))
        title = '%s, %s lamp' % (os.path.basename(arc), sol['lamp'])
        arcwave.plot_lines(plots + '_lines.png', title, sol)
        arcwave.plot_slit(plots + '_slit.png', title, sol)
        print('  Plots: %s_lines.png and _slit.png' % plots)
        solved[arc] = sol
    return solved[arc]


def solve_arc(name, header, frames, solutions, folders, solved, samenight=True):
    """Our own wavelength solution for a frame, from the arcs in frames, or None.

    The closest arc without problems is used, or else the closest one that has a
    solution. solutions can help with the first guess. solved keeps what was done.
    """
    best = None
    for arc in inputs.arcs_for(name, header, frames, samenight):
        sol = solve_one_arc(arc, header, solutions, folders, solved)
        if sol is not None and not sol['problems']:
            return sol
        best = best or sol
    return best


def update_wavelengths(name, header, data, salt, frames, folders, solved, decided,
                       choice, plotfile):
    """Should SALT's wavelengths be replaced by our own, from the same arc?

    data is the frame name, rectified with salt, which is SALT's solution. frames has
    the arc, if we have it. Returns our solution, or None to keep SALT's.  decided
    keeps the answer for other frames with the same arc.
    """
    arc = frames.get(salt['reference'], {}).get('original')
    if arc is None:
        return None
    ours = solve_one_arc(arc, header, [salt], folders, solved)
    if ours is None:
        return None
    if arc not in decided:
        result = wavecheck.compare(salt, ours, data, folders)
        suggestion, why = wavecheck.suggest(result)
        header['WAVEDIFF'] = (round(result['largest'], 2),
                              'Our and SALT wavelengths, max difference (A)')
        if result['largest'] < wavecheck.SMALL:
            runlog.say("  SALT's wavelengths are kept: ours agree within %.1f A" %
                       wavecheck.SMALL)
            decided[arc] = 'salt'
            return None
        runlog.say("  SALT's wavelengths differ from ours by up to %.1f A" %
                   result['largest'])
        print('\n'.join(wavecheck.table(result)))
        skywave.save_and_show(
            wavecheck.plot, plotfile, "%s: SALT's wavelengths and ours, from arc %s" % (
                name, salt['reference']), result, show=choice == 'ask')
        print('  Plot: %s' % plotfile)
        runlog.say('  suggested: %s, because %s' % (suggestion, why))
        asked = choice == 'ask'
        while choice == 'ask':
            try:
                answer = runlog.ask('  Which wavelengths do you want to use? ours, '
                                    'salt [%s]: ' % suggestion)
            except EOFError:
                answer = suggestion
            answer = answer.strip().lower() or suggestion
            choice = {'o': 'ours', 's': 'salt'}.get(answer, answer)
            if choice not in ('ours', 'salt'):
                print('  Type one of these words, or its first letter.')
                choice = 'ask'
        skywave.close_plots()
        decided[arc] = suggestion if choice == 'suggested' else choice
        if decided[arc] == 'salt' and suggestion == 'ours' and not asked:
            warnings.append("SALT's wavelengths differ from ours by up to %.1f A in %s, "
                            'and ours seem better, but SALT\'s were used, as you asked. '
                            'Look at %s.' % (result['largest'], name, plotfile))
    if decided[arc] == 'salt':
        print("  SALT's wavelengths are kept")
        return None
    print('  updated to our own wavelengths')
    return ours


def sorting(paths=('.',), objname=None, wavesources=(), fromoriginal=False,
            cosmicchoice='ask', wavechoice='ask'):
    """Collect one target's frames, all rectified and with wavelengths, in rec/.

    Science frames come from SALT's *_wr.fits files. A frame without one (a
    standard star) is put on the same scale with SALT's own solution. With
    fromoriginal, that is done for every frame, so that cosmic rays are removed by
    our own lax stage instead of by SALT. Otherwise that is offered for the
    frames in which SALT's cosmic ray cleaning has cut into the target.

    If SALT has no solution for the night yet (quicklook data), it is worked out here
    from the arcs, see arcwave.py. If it has one, that is compared with ours, and
    can be replaced by it, see wavecheck.py.
    """
    datafolders, frames, chosen = inputs.collect(paths)
    allfolders = list(datafolders)
    # _wr frames to take wavelengths from if SALT's file with them is not there
    wrfiles = [files['wr'] for files in frames.values() if 'wr' in files]
    # and frames that can be arcs
    arcframes = dict(frames)
    for source in wavesources:
        if os.path.isdir(source):
            allfolders.append(source)
            more = inputs.frames_in(source)
            wrfiles += [files['wr'] for files in more.values() if 'wr' in files]
        else:
            allfolders.append(os.path.dirname(source))
            more = inputs.frames_named(source)
            if not more:
                wrfiles.append(source)
        arcframes = {**more, **arcframes}
    solutions = saltwave.load_solutions(allfolders)
    if not solutions:
        runlog.say('No wavelength_solutions_*.json file in %s, so the wavelengths are '
                   'worked out from the arcs if needed' % ' or '.join(allfolders))

    targets = inputs.targets_in(frames, chosen)
    if objname is None:
        if len(targets) != 1:
            runlog.stop('Choose the target with --object. Targets: %s' % (
                ', '.join(sorted(targets)) or 'none'))
        objname = list(targets)[0]
    if objname not in targets:
        runlog.stop('No spectra of %s. Targets there: %s' % (
            objname, ', '.join(sorted(targets)) or 'none'))

    if is_standard(objname) and not interactive_standards:
        # Nothing is asked for these
        cosmicchoice, wavechoice = ('suggested' if choice == 'ask' else choice
                                    for choice in (cosmicchoice, wavechoice))

    os.makedirs(os.path.join(workdir, 'rec'), exist_ok=True)
    arcs, written, solved, decided, doubtful = {}, [], {}, {}, []
    for name in sorted(targets[objname]):
        files = dict(frames[name])
        haswr = 'wr' in files
        if fromoriginal and 'original' in files:
            files.pop('wr', None)
        source = files.get('wr') or files['original']
        # the frame's own folder first, for SALT's gain and gap files
        own = os.path.dirname(source) or '.'
        folders = [own] + [f for f in allfolders if f != own]
        with fits.open(source) as hdu:
            primary = hdu[0].header.copy()
            data = hdu['SCI'].data.astype(np.float64)
            scihdr = hdu['SCI'].header.copy()
            crmask = hdu['CRMASK'].data if 'CRMASK' in hdu else None
        ny, nx = data.shape
        night = (name[-12:-4], 'Night of the observation')
        primary['NIGHT'] = night
        outbase = '%s/rec/sci%05.2frec%s' % (
            workdir, float(primary['GR-ANGLE']), inputs.frame_number(name))
        sol, error = None, None
        pixels = None                    # of the original, if that is used
        try:
            sol = saltwave.find_solution(primary, solutions, nx)
        except saltwave.WaveError as problem:
            error = problem
        if 'wr' not in files and (sol is None or sol['night'] != name[-12:-4]):
            # SALT has none for this night: an arc of the night itself is best
            ours = solve_arc(name, primary, arcframes, solutions, folders, solved)
            if ours is not None and (sol is None or not ours['problems']):
                sol = ours
        if sol is None:
            if 'wr' not in files:
                try:
                    sol = saltwave.find_in_wr(primary, wrfiles, nx, folders)
                except saltwave.WaveError:
                    sol = solve_arc(name, primary, arcframes, solutions, folders,
                                    solved, samenight=False)
            if sol is None and 'wr' not in files:
                message = ('%s was skipped: %s. An original frame needs an arc '
                           'with the same setting, or the wavelengths of a science '
                           'observation. Give the arc, or the archive, product/ '
                           'folder or _wr.fits frame with --wavesol.' % (
                               os.path.basename(source),
                               str(error).rstrip('.') if solutions else
                               'there is no file with wavelength solutions, '
                               'and no arc that works'))
                if haswr:
                    message += ' The _wr file of this frame works without it.'
                warn(message)
                continue

        if sol is not None:
            w1, dw = saltwave.output_grid(sol)
            strips = saltwave.dead_columns(
                sol, ny, saltwave.binning(primary)[0], folders)
            reference, key = sol['reference'], sol['key']
        else:
            # A _wr file has all we need, except where the chip gaps are
            w1, dw = scihdr['CRVAL1'], scihdr['CDELT1']
            strips = saltwave.filled_gaps(data)
            if strips is None:
                warn('%s was skipped: the chip gaps could not be found. Put '
                     'SALT\'s wavelength_solutions_*.json next to it.'
                     % os.path.basename(source))
                continue
            reference, key = matching_arc(frames, primary, name), 'unknown'

        if 'wr' in files:
            # Already calibrated by SALT. Check that we picked its solution.
            if abs(scihdr['CRVAL1'] - w1) > 0.01 or \
                    abs(scihdr['CDELT1'] - dw) > 1e-5:
                runlog.stop('%s does not match the solution %s' % (source, key))
            runlog.say('%s: wavelengths from SALT (%s)' % (
                os.path.basename(source), key if sol else 'from its header'))
            # SALT's own bad pixels were done by SALT, but not the ones we added.
            # Without a solution, one from the chip gaps is good to a pixel or two.
            try:
                saltwave.replace_extra_in_wr(
                    data, primary, sol or saltwave.solution_from_wr(source, folders),
                    folders, margin=0 if sol else 2)
            except saltwave.WaveError as problem:
                runlog.say("  the bad pixels that SALT's mask misses are left as they "
                           'are: %s' % problem)
            if 'original' in files and sol is not None:
                with fits.open(files['original']) as hdu:
                    header = hdu[0].header.copy()
                    originalpixels = correct_original(
                        hdu['SCI'].data.astype(np.float64), header, folders,
                        files['original'], compared=source)
                original = saltwave.rectify(originalpixels, sol)
                good = np.ones(nx, dtype=bool)
                for strip in strips:
                    good[strip] = False
                if use_original(name, data, original, w1 + dw * np.arange(nx),
                                good, outbase, cosmicchoice):
                    print('  using the original frame')
                    data, primary, source = original, header, files['original']
                    pixels = originalpixels
                    # tells lax to go easy on this target
                    primary['CRGENTLE'] = (True, 'Gentle cosmic ray cleaning')
            elif crmask is not None:
                count_cosmic_rays(data, crmask)
        else:
            if 'problems' in sol:
                runlog.say('%s: applying our own solution of arc %s' % (
                    os.path.basename(source), reference))
                if sol['problems'] and reference not in doubtful:
                    doubtful.append(reference)
                    warn('the wavelengths from arc %s are not reliable: %s. Look at '
                         'its plot in %s/rec.' % (
                             reference, '; '.join(sol['problems']), workdir))
            elif reference:
                runlog.say('%s: applying the SALT solution %s (arc %s, night %s)' % (
                    os.path.basename(source), key, reference, sol['night']))
            else:
                runlog.say('%s: applying the wavelengths of %s, worked out from its '
                           'chip gaps' % (os.path.basename(source), sol['file']))
                if '_ag' in os.path.basename(sol['file']) and \
                        not saltwave.gain_corrections(primary, folders):
                    runlog.say('  WARNING: SALT corrected the amplifier gains of that '
                               'frame. The standard star needs the same, from SALT\'s '
                               'auto_gain_correct_*.json.')
            if sol['night'] != saltwave.night_of(primary):
                runlog.say('  WARNING: this solution is from another night. Check '
                           'the offsets in the skylines stage.')
            pixels = correct_original(data, primary, folders, source)
            data = saltwave.rectify(pixels, sol)
            if 'problems' in sol and arcwave.plot_sky(
                    outbase + '_sky.png', '%s: sky lines' %
                    os.path.basename(source), sol, pixels, data):
                print('  Plot: %s_sky.png' % outbase)

        if '_ff' in os.path.basename(source):
            runlog.say('  WARNING: SALT flat-fielded this frame. The standard star '
                       'needs the same flat, which is not applied here.')

        if sol is not None and 'problems' not in sol and reference:
            ours = update_wavelengths(
                name, primary, data, sol, arcframes, folders, solved, decided,
                wavechoice, outbase + '_waves.png')
            if ours is not None:
                # SALT's _wr frame has to be interpolated once more
                data = wavecheck.remap(data, sol, ours) if pixels is None else \
                    saltwave.rectify(pixels, ours)
                sol, key = ours, ours['key']
                w1, dw = saltwave.output_grid(sol)
                strips = saltwave.dead_columns(
                    sol, ny, saltwave.binning(primary)[0], folders)
                primary['WAVEUPD'] = (True, 'Our wavelengths replaced those of SALT')

        primary['NIGHT'] = night
        write_rectified(outbase + '.fits', data, primary, w1, dw, strips,
                        reference, key)
        written.append(outbase + '.fits')
        if reference:
            arcs[reference] = (sol, w1, dw, strips, key)
    if not written:
        sys.exit('None of the frames of %s could be used' % objname)
    old = sorted(set(glob(escape(workdir) + '/rec/sci*rec*.fits')) - set(written))
    if old:
        warn('%s/rec also has frames from an earlier run, which will be reduced '
             'and combined too: %s. Delete %s first if you do not want that.' % (
                 workdir, ', '.join(map(os.path.basename, old)), workdir))

    # The arcs are only used to add an arc spectrum to each extraction
    for name, (sol, w1, dw, strips, key) in sorted(arcs.items()):
        files = arcframes.get(name, {})
        if not files or ('wr' not in files and sol is None):
            runlog.say('WARNING: arc %s was not found' % name)
            continue
        # (SALT's rectified one does not have our own wavelengths)
        asitis = 'wr' in files and not (sol is not None and 'problems' in sol)
        with fits.open(files['wr' if asitis else 'original']) as hdu:
            primary = hdu[0].header.copy()
            data = hdu['SCI'].data.astype(np.float64)
        if not asitis:
            data = saltwave.rectify(data, sol)
        write_rectified('%s/rec/arc%05.2frec%s.fits' % (
            workdir, float(primary['GR-ANGLE']), inputs.frame_number(name)),
            data, primary, w1, dw, strips, name, key)


def choose_correction(points, choice):
    """Return the wavelength correction to use, or None to keep SALT's."""
    suggestion = skywave.suggest(points)
    possible = ['keep'] + [kind for kind in skywave.TERMS
                           if skywave.fit(points, kind) is not None]
    print('  suggested: ' + suggestion)
    if choice == 'suggested':
        choice = suggestion
    while choice == 'ask':
        try:
            answer = runlog.ask('  %s? [%s]: ' % (', '.join(possible), suggestion))
        except EOFError:
            answer = 'keep'
        answer = answer.strip().lower() or suggestion
        matches = [kind for kind in possible if kind.startswith(answer)]
        if matches:
            choice = matches[0]
        else:
            print('  Type one of these words, or its first letter.')
    if choice not in possible:
        runlog.say('  WARNING: too few sky lines for "%s", so the wavelengths are '
                   'kept' % choice)
        choice = 'keep'
    return None if choice == 'keep' else skywave.fit(points, choice)


def skylines(choice='ask'):
    """Compare the wavelengths with the sky, and correct them if wanted.

    The result goes to wav/, so rec/ always has the wavelengths from sorting and this
    stage can be repeated with another choice.
    """
    os.makedirs(os.path.join(workdir, 'wav'), exist_ok=True)
    for f in find_files(escape(workdir) + '/rec/*rec*.fits',
                        'No frames for skylines.'):
        outfile = f.replace('rec', 'wav')
        with fits.open(f) as hdu:
            if os.path.basename(f).startswith('arc'):
                # extract corrects the arc like the frame it belongs to
                hdu.writeto(outfile, overwrite=True)
                continue
            header = hdu['SCI'].header
            wave = skywave.wavelengths(header, hdu['SCI'].data.shape[1])
            sky, good = skywave.sky_spectrum(hdu['SCI'].data, hdu['BPM'].data)
            points = skywave.measure(wave, sky, good)
            standard = isstdstar(f)
            print('\n%s: %s, %.0f-%.0f A' % (
                os.path.basename(f), hdu[0].header['OBJECT'], wave[0], wave[-1]))
            correction = None
            if len(points) == 0:
                print('  no sky lines could be measured; wavelengths are kept')
            else:
                bad = skywave.outliers(points)
                used = points[~bad]
                print('\n'.join(skywave.table(points, bad)))
                first, last = used[0, 0], used[-1, 0]
                if points[0, 0] < first or points[-1, 0] > last:
                    runlog.say('  NOTE: an outlier is at the end of the measured '
                               'range, where it cannot be checked from both sides. Look '
                               'at the plot. Beyond %.0f-%.0f A a correction keeps its '
                               'end value.' % (first, last))
                if last - first < 0.6 * (wave[-1] - wave[0]):
                    runlog.say('  WARNING: there are only sky lines from %.0f to '
                               '%.0f A. Outside that range a correction keeps its '
                               'end value, which is a guess.' % (first, last))
                asking = choice == 'ask' and not standard
                skywave.save_and_show(
                    skywave.plot, outfile.replace('.fits', '.png'),
                    '%s, %s' % (hdu[0].header['OBJECT'], os.path.basename(f)),
                    wave, sky, good, points, bad, show=asking)
                if standard:
                    print('  standard star: the wavelengths are kept')
                else:
                    correction = choose_correction(used, choice)
                skywave.close_plots()
            if correction is not None:
                skywave.correct_frame(hdu, correction)
                print('  wavelengths corrected (%s)' % correction['kind'])
            elif not standard:
                print('  the wavelengths are kept')
            skywave.write_keywords(header, correction)
            hdu.writeto(outfile, overwrite=True)
    print('\nPlots are in %s/wav/' % workdir)


@in_work
def slitnormalize():
    """Correct for light lost towards the ends of the slit (wav/ to nrm/).

    The loss is measured from sky lines in the frame itself, see slitlight.py. A
    frame in which that is not possible is copied without a change.
    """
    for f in find_files('wav/*wav*.fits', 'No frames in wav/. Run skylines first.'):
        with fits.open(f) as hdu:
            if APPLY_SLIT_RESPONSE and os.path.basename(f).startswith('sci'):
                sci, bpm = hdu['SCI'], hdu['BPM'].data
                wave = skywave.wavelengths(sci.header, sci.data.shape[1])
                points = skywave.measure(wave, *skywave.sky_spectrum(sci.data, bpm))
                response, text = None, 'no sky lines could be measured'
                if len(points):
                    response, text = slitlight.response(
                        sci.data.astype(float), bpm, wave,
                        saltwave.binning(hdu[0].header)[1], np.median(points[:, 3]))
                if response is None:
                    runlog.say('%s: no slit response, because %s' % (
                        os.path.basename(f), text))
                else:
                    runlog.say('%s: slit response %s' % (os.path.basename(f), text))
                    sci.data = (sci.data / response[:, None]).astype(np.float32)
                sci.header['SLITRESP'] = (response is not None,
                                          'Corrected for light lost along the slit')
            hdu.writeto(output_name(f, 'wav', 'nrm'), overwrite=True)


@in_work
def background():
    """Subtract the sky, fitted along the slit in every column (nrm/ to bkg/).

    The sky is a Legendre fit with 5 terms that rejects the target.  It is saved in
    the SKY extension, and its median is added back for the cosmic ray cleaning.
    """
    for f in find_files('nrm/sci*nrm*.fits', 'No frames for background.'):
        print('Subtracting the sky from ' + f)
        fits.setval(f, 'DISPAXIS', value=1)
        with fits.open(f) as hdu:
            # In columns without any data, such as the chip gaps, fit1d would say
            # "Singular solution" and also get the next column wrong. They are all
            # zero, so let it fit that.
            mask = hdu['BPM'].data.copy()
            mask[:, ((mask > 0) | (hdu['SCI'].data == 0)).all(axis=0)] = 0
            tofits('tmpbpm.fits', mask, overwrite=True)
            # Leave out the ends of the slit: rows 52-949 with 4 pixel binning
            ybin = saltwave.binning(hdu[0].header)[1]
            rows = '%d:%d' % (204 // ybin + 1, 3796 // ybin)
            # The background task is a wrapper for fit1d without its bpm option
            iraf.unlearn(iraf.fit1d)
            iraf.fit1d(input=f + '[SCI]', output='tmpbkg.fits', bpm='tmpbpm.fits',
                       type='difference', sample=rows, axis=2,
                       interactive='no', naverage='1', function='legendre',
                       order=5, low_reject=1.0, high_reject=1.0, niterate=5,
                       grow=0.0, mode='hl')
            subtracted = fits.getdata('tmpbkg.fits')
            sky = hdu['SCI'].data - subtracted
            sky[0] = 0.0                 # the first row is always bad
            # apall and the cosmic ray cleaning expect a sky level
            hdu['SCI'].data[:] = subtracted + np.median(sky)
            hdu['SCI'].data[0] = 0.0
            hdu.append(fits.ImageHDU(sky, name='SKY'))
            hdu.writeto(output_name(f, 'nrm', 'bkg'), overwrite=True)
        os.remove('tmpbkg.fits')
        os.remove('tmpbpm.fits')


def standard_table(objname):
    """The file with this standard star's flux, or None if it is not one.

    The whole name must match, but not its spaces, hyphens and capitals.
    """
    def plain(name):
        return re.sub(r'[^a-z0-9]', '', name.lower())
    for table in sorted(glob(os.path.join(stdspath, 'm*.dat'))):
        if plain(os.path.basename(table)[1:-4]) == plain(objname):
            return table
    return None


def is_standard(objname):
    """Is there a table of this star's flux?"""
    return standard_table(objname) is not None


def isstdstar(f):
    """Is the object in this file a standard star?"""
    return is_standard(fits.getval(f, 'OBJECT'))


def find_cosmic_rays(sci, bpm, ranges, gentle):
    """The mask of the cosmic rays in a frame, found in each chip separately."""
    from astroscrappy import detect_cosmics
    crmask = np.zeros_like(bpm)
    sigclip, objlim = (10.0, 3.0) if gentle else (4.0, 1.0)
    for first, last in ranges:
        chip = np.s_[:, first:last]
        # The sky level is still in the frame, so none is given. The default readout
        # noise works well enough
        crmask[chip], _ = detect_cosmics(
            sci[chip].astype(np.float32), inmask=bpm[chip] > 0,
            sigclip=sigclip, objlim=objlim, sigfrac=0.1, gain=1.0)
    return crmask


def cuts_into_target(sci, bpm, crmask):
    """Were many more cosmic rays found on the target than on the sky?

    Then most are not cosmic rays, but the target itself, which is bright. The
    target is taken to be the brightest row.
    """
    ny, nx = sci.shape
    lo, hi = ny // 5, 4 * ny // 5
    row = lo + int(np.argmax(np.median(sci[lo:hi, nx // 3:2 * nx // 3], axis=1)))
    good = bpm[row] == 0
    on = crmask[row - 5:row + 6][:, good].mean()
    sky = np.delete(crmask, np.s_[row - 20:row + 21], axis=0)[lo:hi][:, good].mean()
    return on > max(4 * sky, 0.01)


@in_work
def lax(bright=False):
    """Find cosmic rays with astroscrappy (bkg/ to lax/).

    The mask goes to the CRM extension; fixpix replaces the pixels.  Frames that
    SALT has already cleaned are passed on with an empty mask.  Bright targets get
    gentler limits, so that they are not mistaken for cosmic rays themselves. That is
    done without bright too if it turns out to be needed.
    """
    for f in find_files('bkg/*bkg*.fits', 'No sky-subtracted frames for lax.'):
        with fits.open(f) as hdu:
            sci, bpm = hdu['SCI'].data, hdu['BPM'].data
            crmask = np.zeros_like(bpm)
            if 'CRCLEAN' in hdu[0].header:
                print(f + ': cosmic rays were already removed by SALT')
            else:
                gentle = bright or isstdstar(f) or 'CRGENTLE' in hdu[0].header
                runlog.say('%s: finding cosmic rays%s' % (
                    f, ', with the limits for bright targets' if gentle else ''))
                ranges = chip_ranges(hdu)
                crmask = find_cosmic_rays(sci, bpm, ranges, gentle)
                if not gentle and cuts_into_target(sci, bpm, crmask):
                    runlog.say('  these cut into the target, so they are found again '
                               'with the limits for bright targets')
                    crmask = find_cosmic_rays(sci, bpm, ranges, True)
                # Flag them with a large negative number
                sci[crmask > 0] = -1000000
            hdu.append(fits.ImageHDU(crmask, name='CRM'))
            hdu.writeto(output_name(f, 'bkg', 'lax'), overwrite=True)


@in_work
def fixpix():
    """Interpolate over the cosmic rays that lax found, and restore the traces.

    Writes fix/ (with the sky) and fxb/ (without the sky). Where the cleaning of a
    cosmic ray, by SALT or by lax, has spoiled the trace of an object, the light is
    restored from the other rows (see tracerepair.py). Those pixels are 2 in the CRM
    extension.
    """
    for f in find_files('nrm/sci*nrm*.fits', 'No frames for fixpix.'):
        print('Replacing cosmic rays in ' + f)
        crmask = fits.getdata(f.replace('nrm', 'lax'), 'CRM')
        # apall does not take a bad pixel mask, so the pixels are replaced
        iraf.unlearn(iraf.fixpix)
        iraf.flpr()
        for source, folder in (('nrm', 'fix'), ('bkg', 'fxb')):
            outname = output_name(f, 'nrm', folder)
            with fits.open(f.replace('nrm', source)) as hdu:
                hdu['SCI'].data[hdu['BPM'].data == 1] = 0
                # Without the header of another extension: IRAF warns about CD1_1
                # if that is only partly there
                hdu.append(fits.ImageHDU(crmask, name='CRM'))
                hdu.writeto(outname, overwrite=True)
            iraf.fixpix(outname + '[SCI]', outname + '[CRM]', mode='hl')
        restore_traces(output_name(f, 'nrm', 'fix'), output_name(f, 'nrm', 'fxb'))


def restore_traces(withsky, withoutsky):
    """Restore the light that cosmic rays and their cleaning took from the traces.

    It is found in the frame withsky, and changed by the same amount in withoutsky.
    """
    with fits.open(withsky, mode='update') as hdu, \
            fits.open(withoutsky, mode='update') as other:
        data, bad = hdu['SCI'].data, hdu['BPM'].data
        ybin = saltwave.binning(hdu[0].header)[1]
        rows = [row for row, _ in slitobjects.find(data, ybin)]
        new, places = tracerepair.repair(data, bad, chip_ranges(hdu), rows, ybin)
        if not places:
            return
        changed = new != data
        other['SCI'].data[changed] += (new - data)[changed].astype(np.float32)
        hdu['SCI'].data[changed] = new[changed]
        for frame in (hdu, other):
            frame['CRM'].data[changed] = 2
        wave = skywave.wavelengths(hdu['SCI'].header, data.shape[1])
    runlog.say('  Restored pixels that cosmic rays or their cleaning had spoiled, from '
               'the profile of the trace:')
    for row in rows:
        here = sorted(wave[(first + last) // 2] for r, first, last, _ in places
                      if r == row)
        if here:
            runlog.say('    row %d: near %s A' % (
                row, ', '.join('%.0f' % value for value in here)))


# Keywords that extract copies from the frame to its spectrum
KEYWORDS = [
    'CCDSUM', 'AIRMASS', 'EXPTIME', 'PROPID', 'PROPOSER', 'OBSERVER', 'OBSERVAT',
    'SITELAT', 'SITELONG', 'INSTRUME', 'DETSWV', 'RA', 'PM-RA', 'DEC', 'PM-DEC',
    'EQUINOX', 'EPOCH', 'DATE-OBS', 'TIME-OBS', 'UTC-OBS', 'TIMESYS', 'LST-OBS',
    'JD', 'MOONANG', 'OBSMODE', 'DETMODE', 'SITEELEV', 'BLOCKID', 'PA', 'TELHA',
    'TELRA', 'TELDEC', 'TELPA', 'TELAZ', 'TELALT', 'DECPANGL', 'TELTEM', 'PAYLTEM',
    'MASKID', 'MASKTYP', 'GR-ANGLE', 'GRATING', 'FILTER']


@in_work
def extract(xsub=False):
    """Extract 1D spectra with IRAF's apall (fix/ to x1d/).

    The output has 5 bands: 0 optimally weighted spectrum, 1 unweighted spectrum,
    2 sky, 3 error, 4 arc spectrum from the same rows.  With xsub, the
    sky-subtracted frames in fxb/ are used instead of fix/.

    apall by itself picks the brightest object, which can be the alignment star. So for
    a target it is started on the object nearest the usual row, unless it already has an
    aperture for the frame from an earlier time. Standard stars are the brightest
    object. There is a warning if the extracted row is far from the usual one.
    """
    folder = 'fxb' if xsub else 'fix'
    if xsub:
        print('Using the sky-subtracted frames')
    for f in find_files('%s/*%s*.fits' % (folder, folder), 'No frames to extract.'):
        outname = output_name(f, folder, 'x1d')
        asking = interactive and (interactive_standards or not isstdstar(f))
        if asking:
            runlog.say("No continuum? Make nsum small (~-5) with 'line' centered on an "
                       'emission line.')
        elif interactive:
            runlog.say('Extracting the standard star in %s without asking' % f)
        ybin = saltwave.binning(fits.getheader(f))[1]
        objects = slitobjects.find(fits.getdata(f, 'SCI'), ybin)
        reference, adjust = '', 'yes'
        if not isstdstar(f):
            if os.path.exists(saved_aperture(f)):
                # Exactly as it was left: its width can be set far from its center, to
                # trace the alignment star but extract the target. Resizing undoes that
                adjust = 'no'
                runlog.say('%s: starting from the aperture of the last time. To let the '
                           'pipeline choose again, delete %s' % (
                               os.path.basename(f), saved_aperture(f)))
            else:
                reference = starting_aperture(f, objects, ybin)
        ds9 = ds9display(f.replace(folder, 'fxb')) if asking else None

        fits.setval(f, 'DISPAXIS', extname='SCI', value=1)
        # apall does not replace an earlier extraction by itself
        if os.path.exists(outname):
            os.remove(outname)
        iraf.unlearn(iraf.apall)
        iraf.flpr()
        try:
            iraf.apall(input=f + '[SCI]', output=outname[:-len('.fits')],
                       references=reference, recenter=adjust, resize=adjust,
                       interactive='yes' if asking else 'no',
                       review='no', line='INDEF', nsum=-1000, lower=-5, upper=5,
                       b_function='legendre', b_order=5,
                       b_sample='-200:-50,50:200', b_naverage=-10, b_niterate=5,
                       b_low_reject=3.0, b_high_reject=3.0, nfind=1, t_nsum=15,
                       t_step=15, t_nlost=200, t_function='legendre', t_order=5,
                       t_niterate=5, t_low_reject=3.0, t_high_reject=3.0,
                       background='fit', weights='variance', pfit='fit1d',
                       clean='no', readnoise=5, gain=1.0, lsigma=4.0,
                       usigma=4.0, mode='hl')
        finally:
            ds9close(ds9)
            if asking:
                irafwindow.finish()

        arc = extract_arc(f)
        header = fits.getheader(f)
        with fits.open(outname, mode='update') as hdu:
            bands = hdu[0].data
            # With a single aperture, the arc has one dimension less
            arc = np.broadcast_to(0.0 if arc is None else arc, bands.shape[1:])
            hdu[0].data = np.concatenate([bands, [arc]]).astype(bands.dtype)
            for key in KEYWORDS:
                hdu[0].header[key] = header[key]
            hdu[0].header['MJD-OBS'] = (start_mjd(header),
                                        'Start of the exposure (UTC)')
            # The aperture's number, beam, and first and last row
            row = np.mean([float(x) for x in hdu[0].header['APNUM1'].split()[2:4]])
        wrong = slitobjects.after_extraction(os.path.basename(f), row, objects, ybin)
        if wrong:
            warn(wrong + ' If it is not the target, repeat extract+%s%s. In the '
                 'aperture editor of apall, delete the aperture with d and mark the '
                 'target with m.' % (
                     '' if interactive else ' without --noninteractive',
                     ' with --interactive-standards' if isstdstar(f) else ''))


def saved_aperture(f):
    """The file in which apall saves the aperture of this frame."""
    return 'database/ap' + f[:-len('.fits')].replace('/', '_') + '_SCI_'


def starting_aperture(f, objects, ybin):
    """Put an aperture on the object nearest the usual row, where apall starts.

    Returns the name of its entry in apall's database. It is empty if there is no
    object: then apall looks for one itself.
    """
    name = os.path.basename(f)
    chosen = slitobjects.nearest(objects, ybin)
    runlog.say(slitobjects.before_extraction(name, chosen, objects, ybin))
    if chosen is None:
        return ''
    os.makedirs('database', exist_ok=True)
    with open('database/apstart', 'w') as entry:
        entry.write(slitobjects.aperture_entry(
            'start', chosen[0], fits.getheader(f, 'SCI')['NAXIS1']))
    return 'start'


def extract_arc(f):
    """The arc spectrum from the rows of the target in f, or None without an arc."""
    header = fits.getheader(f, 'SCI')
    names = glob('nrm/arc*nrm%s.fits' % inputs.frame_number(header['WAVESOLN']))
    if not names:
        runlog.say('WARNING: no arc frame for ' + f + ', so its arc band is empty')
        return None
    print('Extracting its arc: ' + names[0])
    fits.setval(names[0], 'DISPAXIS', extname='SCI', value=1)
    iraf.unlearn(iraf.apsum)
    iraf.flpr()
    iraf.apsum(input=names[0] + '[SCI]', output='tmparc',
               references=f[:-len('.fits')] + '[SCI]', interactive='no',
               find='no', edit='no', trace='no', fittrace='no',
               extras='no', review='no', background='no', mode='hl')
    arc = fits.getdata('tmparc.fits')
    os.remove('tmparc.fits')
    # Put the arc on the frame's wavelengths if skylines changed them
    correction = skywave.read_keywords(header)
    if correction is not None:
        arc = skywave.apply(arc, skywave.wavelengths(header, arc.shape[-1]),
                            correction)
    return arc


@in_work
def split1d():
    """Split each extracted spectrum into one file per chip (c1, c2, c3)."""
    for f in find_files('x1d/sci*x1d????.fits', 'No extracted spectra to split.'):
        with fits.open(f.replace('x1d', 'fxb')) as hdu:
            chips = chip_ranges(hdu)
        chips[0][0] = 1                  # the first pixel is almost always bad
        w = spectrum_wcs(f)
        for number, chip in enumerate(chips, 1):
            lam = w.all_pix2world(chip, 0, 0, 0)[0]
            iraf.scopy(f, '%sc%d' % (f[:-len('.fits')], number), w1=lam[0],
                       w2=lam[1], format='multispec', rebin='no', clobber='yes')


def spectrum_wcs(fname):
    """The wavelength scale of a spectrum file.

    The dates are left out: they do not matter here, and astropy complains
    because SALT's DATE-OBS has no time.
    """
    header = fits.getheader(fname)
    for key in ('DATE-OBS', 'MJD-OBS'):
        header.remove(key, ignore_missing=True)
    return WCS(header)


def spectrum_of(fname, ap=0):
    """Return the wavelength, flux and error of one extracted aperture."""
    data = fits.getdata(fname).astype(float)
    lam = spectrum_wcs(fname).all_pix2world(np.arange(data.shape[2]), 0, 0, 0)[0]
    return lam, data[0, ap], data[3, ap]


@in_work
def stdsensfunc():
    """Make a sensitivity curve per chip from the standard star (x1d/ to std/).

    Does nothing for other objects.
    """
    for f in find_files('x1d/sci*x1d*c?.fits', 'No spectra for stdsensfunc.'):
        if not isstdstar(f):
            print('This is not a standard star, so no sensitivity curve is made')
            return
        header = fits.getheader(f)
        table = standard_table(header['OBJECT'])
        print('Sensitivity curve for %s from %s' % (f, os.path.basename(table)))
        lam, spec, specerr = spectrum_of(f)
        sens = saltcal.sensitivity(
            lam, spec, specerr, table, extfile, airmass=header['AIRMASS'],
            exptime=header['EXPTIME'], thresh=10)
        os.makedirs('std', exist_ok=True)
        name = os.path.basename(f).replace('x1d', 'sens').replace('sci', 'std')
        # The whole curve: without its ends, the flux near 3500 A is too low
        np.savetxt('std/' + name.replace('.fits', '.dat'), np.transpose([lam, sens]))


@in_work
def fluxcal(stdsfolder):
    """Flux calibrate each chip (x1d/ to flx/).

    Uses the standard star's curve for the same chip and grating angle, and the
    extinction curve of the site.  A spectrum without a matching curve is skipped.
    """
    curves = sorted(glob(stdsfolder + '/std/*sens*c?.dat'))
    if curves:
        print('Sensitivity curves from %s/std' % stdsfolder)
    for f in find_files('x1d/sci*x1d*c*.fits', 'No spectra to flux calibrate.'):
        # Names are such as sci13.25x1d0036c1.fits and std13.25sens0036c1.dat
        name = os.path.basename(f)
        angle, chip = float(name[3:8]), name[-6]
        matching = [c for c in curves if c[-5] == chip and abs(
            float(os.path.basename(c)[3:8]) - angle) < standards.ANGLE]
        if not matching:
            runlog.say('%s: no standard star with grating angle %.2f' % (f, angle))
            continue
        print('%s: calibrated with %s' % (f, os.path.basename(matching[0])))
        senswave, sens = np.loadtxt(matching[0], unpack=True)
        with fits.open(f) as hdu:
            header, data = hdu[0].header, hdu[0].data
            for ap in range(data.shape[1]):
                lam, spec, specerr = spectrum_of(f, ap)
                data[0, ap], data[3, ap] = saltcal.flux_calibrate(
                    lam, spec, specerr, senswave, sens, extfile,
                    airmass=header['AIRMASS'], exptime=header['EXPTIME'])
            hdu.writeto(output_name(f, 'x1d', 'flx'), overwrite=True)


@in_work
def trim():
    """Cut the edge pixels off each chip (flx/ to trm/)."""
    for f in find_files('flx/sci*c?.fits', 'No flux calibrated spectra to trim.'):
        last = fits.getval(f, 'NAXIS1') - 2
        w1, w2 = spectrum_wcs(f).wcs_pix2world([2, last], 0, 0, 0)[0]
        iraf.sarith(input1=f, op='copy', output=output_name(f, 'flx', 'trm'),
                    w1=int(w1), w2=int(w2), clobber='yes')


def barycentric_velocity(combfile):
    """Write the barycentric correction to the header and return it (km/s).

    It is for the start of the first exposure, whose time is in the header.
    """
    hdr = fits.getheader(combfile)
    when = Time(hdr['DATE-OBS'] + 'T' + hdr['UTC-OBS'], scale='utc')
    where = EarthLocation.from_geodetic(20.8120 * u.deg, -32.3795 * u.deg,
                                        1798 * u.m)
    target = SkyCoord(hdr['RA'], hdr['DEC'], unit=(u.hourangle, u.deg))
    bcv, hcv = [target.radial_velocity_correction(
        kind, obstime=when, location=where).to_value(u.km / u.s)
        for kind in ('barycentric', 'heliocentric')]
    with fits.open(combfile, mode='update') as hdu:
        hdu[0].header['BCV'] = (bcv, 'computed with astropy (km/s)')
        hdu[0].header['HCV'] = (hcv, 'computed with astropy (km/s)')
        hdu[0].header['GJDN'] = (when.jd, 'computed with astropy')
    print('Barycentric velocity correction: %.4f km/s' % bcv)
    return bcv


@in_work
def speccombine():
    """Combine all chips and frames into sci_com.fits.

    The spectra are first scaled to match where they overlap.  The barycentric
    velocity correction is applied to the result.
    """
    fs = find_files('trm/sci*c?.fits', 'No flux calibrated spectra to combine.')
    if not fs:
        return
    # Put them on the same wavelengths, to compare them. The variances are
    # interpolated, which is not exact but close
    grid = np.linspace(2000.0, 10000.0, 8001)
    specs, errors = np.zeros((2, len(fs), len(grid)))
    for i, f in enumerate(fs):
        lam, flux, err = spectrum_of(f)
        specs[i] = np.interp(grid, lam, flux, left=0.0, right=0.0)
        errors[i] = np.sqrt(np.interp(grid, lam, err ** 2))
    # The factors that make the spectra match, one for each file
    exposures = [os.path.basename(f)[:-len('c1.fits')] for f in fs]
    factors, uncertain = scaling.factors(specs, errors, exposures)
    print('Each spectrum is multiplied by:')
    for row in zip(map(os.path.basename, fs), factors, uncertain):
        print('  %s  %.3f +- %.3f' % row)
    if uncertain.max() > UNCERTAIN_SCALE:
        warn('The target is too faint to tell how well the exposures match: their '
             'scaling is uncertain by up to %.0f%%' % (100 * uncertain.max()))
    # IRAF divides by these, and takes the list of spectra as one string
    np.savetxt('flx/scales.dat', 1 / factors, fmt='%f')
    combfile = 'sci_com.fits'
    if os.path.exists(combfile):
        os.remove(combfile)
    iraf.scombine(', '.join(fs), combfile, scale='@flx/scales.dat',
                  reject='avsigclip', logfile='')
    # The header is that of the first spectrum
    wave = fitshdr_to_wave(fits.getheader(combfile))
    runlog.say('Combined %d spectra: %.0f-%.0f A, %.3f A per pixel' % (
        len(fs), wave[0], wave[-1], wave[1] - wave[0]))
    error = combined_uncertainty(fs, factors, wave)

    # every exposure has a c1 file
    headers = [fits.getheader(f) for f in fs if f.endswith('c1.fits')]
    jd, airmass = [np.mean([h[key] for h in headers]) for key in ('JD', 'AIRMASS')]
    exptime = np.sum([h['EXPTIME'] for h in headers])
    runlog.say('Average JD %.5f, average airmass %.3f, total exposure time %.1f s' % (
        jd, airmass, exptime))
    average = 'average of multiple exposures'
    with fits.open(combfile, mode='update') as hdu:
        header = hdu[0].header
        # These make no sense for the combined spectrum
        for key in ('GR-ANGLE', 'FILTER', 'BANDID2', 'BANDID3', 'BANDID4'):
            header.remove(key, ignore_missing=True)
        header['JD'] = (jd, average)
        header['EXPTIME'] = (exptime, 'sum of multiple exposures')
        header['AIRMASS'] = (airmass, average)

    bcv = barycentric_velocity(combfile)
    iraf.dopcor(input=combfile, output='', redshift=-bcv, isvelocity='yes',
                add='no', dispersion='yes', flux='no', verbose='no')
    mjd = np.mean([start_mjd(h) for h in headers])
    date = Time(mjd, format='mjd', scale='utc').isot
    with fits.open(combfile, mode='update') as hdu:
        header = hdu[0].header
        header.comments['DOPCOR01'] = 'barycentric velocity correction applied'
        # Until here, these are the time of a single exposure
        header['MJD-OBS'] = (mjd, average)
        header['DATE-OBS'] = (date, average)
        header['UTC-OBS'] = header['TIME-OBS'] = (date.split('T')[1], average)
    write_uncertainty(combfile, error)


def scaled_spectra(fs, factors, wave):
    """The spectra that are combined and their noise, at the wavelengths wave."""
    step = wave[1] - wave[0]
    specs, errors = np.full((2, len(fs), len(wave)), np.nan)
    for i, f in enumerate(fs):
        lam, flux, err = spectrum_of(f)
        # IRAF's first pixel can start a little before the spectrum
        here = (wave > lam[0] - step) & (wave < lam[-1] + step)
        specs[i, here] = np.interp(wave[here], lam, flux) * factors[i]
        errors[i, here] = np.interp(wave[here], lam, err) * factors[i]
    return specs, errors


def combined_uncertainty(fs, factors, wave):
    """The uncertainty of the combined spectrum, at the wavelengths wave."""
    error, text = uncertainty.combine(wave[1] - wave[0],
                                      *scaled_spectra(fs, factors, wave))
    runlog.say('Uncertainty ' + text)
    return error


# The telluric bands (A), from Tom Matheson's Cal code, by way of Jeff Silverman
TELLURIC_BANDS = [(6250., 6360.), (6450., 6530.), (6855., 7400.), (7580., 7720.)]


def fitshdr_to_wave(hdr):
    """Wavelength of every pixel of a spectrum with a linear scale."""
    crval = float(hdr['CRVAL1'])
    cdelt = float(hdr['CDELT1'])
    nlam = float(hdr['NAXIS1'])
    return np.arange(crval, crval + cdelt * nlam - 1e-4, cdelt)


@in_work
def mktelluric():
    """Make the telluric correction from the standard star (tel/telcor.dat).

    The continuum is interpolated across the telluric bands with a spline.  The
    correction is the observed spectrum divided by that, at most 1, and exactly 1
    outside the bands.
    Does nothing for other objects.
    """
    if not find_files('sci_com.fits', 'No combined spectrum for mktelluric.'):
        return
    if not isstdstar('sci_com.fits'):
        print('This is not a standard star, so no telluric correction is made')
        return
    spec, hdr = fits.getdata('sci_com.fits', header=True)
    waves = fitshdr_to_wave(hdr)
    error = read_uncertainty('sci_com.fits')
    outside = np.ones(len(waves), dtype=bool)
    for first, last in TELLURIC_BANDS:
        outside &= (waves < first) | (waves > last)

    noise = ndimage.gaussian_filter1d(np.abs(spec - savgol_filter(spec, 21, 3)),
                                      100.0)
    # Smooth the spectrum so that the spline doesn't go as crazy. This filter
    # preserves the edges of absorption features
    smoothed = savgol_filter(spec, 31, 3)
    spline = interpolate.splrep(waves[outside], smoothed[outside],
                                w=1 / noise[outside], k=2, s=10 * outside.sum())
    continuum = np.where(outside, spec, interpolate.splev(waves, spline))
    # The atmosphere only absorbs, so anything above 1 is noise or a continuum
    # that is slightly too low
    correction = np.minimum(spec / continuum, 1.0)
    os.makedirs('tel', exist_ok=True)
    np.savetxt('tel/telcor.dat', np.transpose([waves, correction]))
    # and its uncertainty, which is 0 where nothing is corrected
    if error is not None:
        np.savetxt('tel/telerr.dat', np.transpose(
            [waves, np.where(outside, 0.0, np.nan_to_num(error / continuum))]))


def savestandard(savedfolder):
    """Keep the standard star's results (std/ and tel/) for other nights.

    They go to a folder such as 20261109.900 in savedfolder. Does nothing for
    other objects.
    """
    frames = sorted(glob(escape(workdir) + '/rec/sci*rec*.fits'))
    if not frames or not isstdstar(frames[0]):
        print('This is not a standard star, so there is nothing to save')
        return
    try:
        standards.save(workdir, savedfolder)
    except OSError as error:
        warn('The standard star could not be saved in %s: %s' % (
            savedfolder, error))


@in_work
def telluric(stdsfolder):
    """Divide out the telluric bands (sci_com.fits to final.fits).

    The standard star's correction is first shifted and stretched in wavelength to
    line up with the science spectrum.  It is not scaled with the airmass, because
    SALT always observes at about the same one.
    """
    if not find_files('sci_com.fits', 'No combined spectrum for telluric.'):
        return
    stdfile = stdsfolder + '/tel/telcor.dat'
    if not os.path.exists(stdfile):
        runlog.say('WARNING: No telluric correction in %s. Reduce the standard star '
                   'first and give its folder with --stdfolder.' % stdsfolder)
        return
    spec, hdr = fits.getdata('sci_com.fits', header=True)
    waves = fitshdr_to_wave(hdr)
    telwave, telspec = np.loadtxt(stdfile, unpack=True)
    scale, shift = align_telluric(waves, spec, telwave, telspec)
    if abs(scale - 1.0) > 0.02 or abs(shift) > 10.0:
        runlog.say('WARNING: the telluric bands do not line up (scale %.4f, shift %.1f '
                   'A), so the correction is not shifted' % (scale, shift))
        scale, shift = 1.0, 0.0
    telcorr = np.interp(waves, scale * telwave + shift, telspec)
    corrected = spec / telcorr
    record_reduction(hdr)
    tofits('final.fits', corrected, hdr=hdr, overwrite=True)

    error = read_uncertainty('sci_com.fits')
    if error is not None:
        # Add the uncertainty of the correction. Older saved stars have none
        errfile = stdsfolder + '/tel/telerr.dat'
        telerr = np.zeros(len(waves))
        if os.path.exists(errfile):
            errwave, err = np.loadtxt(errfile, unpack=True)
            telerr = np.interp(waves, scale * errwave + shift, err)
        else:
            runlog.say('This standard star was saved without the uncertainty of its '
                       'telluric correction, so that is left out')
        # and what is typically left of the bands
        left = uncertainty.TELLURIC * (1 - telcorr)
        error = np.sqrt(error ** 2 + (corrected * telerr) ** 2) / telcorr
        error = np.hypot(error, corrected * left)
        write_uncertainty('final.fits', error)
    print('Telluric correction applied. Saved %s/final.fits' % workdir)


def align_telluric(wave, flux, telwave, telspec):
    """The scale and shift that make the telluric correction match a spectrum.

    They maximise the normalised correlation of the two.
    """
    def mismatch(p):
        """1 / correlation, for scale p[0] and shift p[1]."""
        shifted = np.interp(wave, p[0] * telwave + p[1], telspec, left=1.0,
                            right=1.0)
        norm = np.dot(flux, flux) * np.dot(shifted, shifted)
        return abs(norm ** 0.5 / np.dot(flux, shifted))
    return optimize.minimize(mismatch, [1.0, 0.0], method='Nelder-Mead').x


def sky_strength(wave, bcv):
    """Brightness of the sky lines over the target, averaged over the frames.

    The sky is at rest on Earth, so it is shifted by the barycentric velocity.
    """
    total, count = np.zeros(len(wave)), np.zeros(len(wave))
    for f in sorted(glob('x1d/sci*x1d*c?.fits')):
        lam, target, _ = spectrum_of(f)
        sky = fits.getdata(f)[2, 0]
        lines = cleaning.line_strength(sky.astype(float), target.astype(float))
        lam = lam * (1 + bcv / 299792.458)
        # the outermost pixels are bad
        lines = np.interp(wave, lam[3:-3], lines[3:-3], left=-1, right=-1)
        total[lines >= 0] += lines[lines >= 0]
        count[lines >= 0] += 1
    return total / np.maximum(count, 1)


def single_exposures(wave, bcv):
    """The spectra that were combined, at the wavelengths wave, and nan elsewhere."""
    spectra = []
    for f in sorted(glob('trm/sci*c?.fits')):
        lam, flux, _ = spectrum_of(f)
        # the outermost pixels are bad
        spectra.append(np.interp(wave, lam[3:-3] * (1 + bcv / 299792.458), flux[3:-3],
                                 left=np.nan, right=np.nan))
    return spectra


def line_width(step):
    """FWHM of a line (A), from the sky lines, for pixels of step A."""
    widths = [skywave.line_width(f) for f in sorted(glob('wav/sci*wav*.fits'))]
    # cleanup2d kept them in the headers when it deleted the frames
    widths += [fits.getheader(f).get(skywave.WIDTH)
               for f in sorted(glob('rec/sci*rec*.fits')) if skywave.only_header(f)]
    widths = [width for width in widths if width is not None]
    # In a wide slit the seeing sets the width of the target's lines instead.
    # 7 pixels is about 1.5 arcsec.
    return min(widths + [7 * step])


def add_places(edits, places):
    """Add changes at the wavelengths places (from cleaning.read_places)."""
    for first, last in places:
        number = edits.add(first, last)
        if number is not None:
            print('  %3d. %s' % (number, edits.text(number)))
        elif last is None:
            runlog.say('  No clear spike or dip at %.0f A. Give a range to replace, '
                       'such as %.0f-%.0f.' % (first, first - 5, first + 5))
        else:
            print('  %.0f-%.0f A is not a range in this spectrum' % (first, last))


def ask_cleaning(edits, window=None):
    """Let the user edit the changes, and ask for a go-ahead.

    window is the connection to the plot, where they can be edited too. Returns
    whether to make the changes.
    """
    def update():
        """Take over what was clicked in the plot."""
        before = edits.state()
        while window is not None and window.poll():
            edits.restore(window.recv())
        for number in range(len(before[0]) + 1, len(edits.items) + 1):
            print('  Added in the plot:  %d. %s' % (number, edits.text(number)))
        old = set(before[1])
        for number in sorted(edits.left_out - old):
            print('  Left out in the plot:  %d' % number)
        for number in sorted(old - edits.left_out):
            print('  Put back in the plot:  %d' % number)

    while True:
        try:
            answer = runlog.ask('  Make these changes? yes, no, or what to edit '
                                '[yes]: ')
        except EOFError:
            return False
        update()
        answer = answer.strip().lower() or 'yes'
        if 'yes'.startswith(answer):
            return True
        if 'no'.startswith(answer):
            return False
        try:
            places = cleaning.read_places(answer)
        except ValueError:
            places = []
        count = len(edits.items)
        # Small numbers are changes, and the others wavelengths
        numbers = [int(first) for first, last in places
                   if last is None and first in range(1, count + 1)]
        places = [place for place in places if place[0] >= edits.wave[0]]
        if not numbers and not places:
            runlog.say('  Type yes or no, numbers from the list to leave out or put '
                       'back (2,5), or wavelengths to add: 5461 for a spike or dip, '
                       '5455-5465 for a range.')
            continue
        for number in sorted(set(numbers)):
            edits.toggle(number)
            print('  %3d. %s%s' % (number, edits.text(number), ', left out' if
                                   number in edits.left_out else ''))
        add_places(edits, places)
        try:
            if window is not None:
                window.send(edits.state())
        except OSError:
            pass


@in_work
def clean(places=()):
    """Remove sky and telluric residuals and spikes (final.fits to clean.fits).

    The changes are listed and shown, and made after a go-ahead, or always with
    --noninteractive. More can be added there or with places. final.fits is not
    changed. The result is also saved under its final name in the folder where the
    pipeline was started: as FITS, with the uncertainty in a second file, and as text
    with the wavelength (A), flux and uncertainty. The changes are in the header and
    in clean.png.
    """
    if not os.path.exists('final.fits'):
        print('WARNING: No final.fits to clean.')
    elif isstdstar('final.fits'):
        print('Standard stars are not cleaned')
    else:
        clean_target(places)


def combined_exposures(folder):
    """The headers of the exposures that were combined, in the work folder."""
    # Each one has a c1 file
    return [fits.getheader(f) for f in sorted(
        glob(os.path.join(escape(folder), 'trm', 'sci*c1.fits')))]


def finished_name(header, folder):
    """The name of the finished files, without their ends: <object>-SALT-<night>.

    header is that of the combined spectrum, and folder is the work folder.
    """
    nights = [saltwave.night_of(fits.getheader(f))
              for f in glob(os.path.join(escape(folder), 'rec', 'sci*rec*.fits'))]
    return '%s-SALT-%s' % (
        inputs.folder_name(header['OBJECT'].strip()),
        min(nights or [header['DATE-OBS'][:10].replace('-', '')]))


def clean_target(places):
    """The clean stage for a target, in its work folder."""
    header = fits.getheader('final.fits')
    flux = fits.getdata('final.fits').astype(float)
    wave = fitshdr_to_wave(header)
    # the telluric correction, as it was shifted for this spectrum
    before = fits.getdata('sci_com.fits').astype(float)
    transmission = np.divide(before, flux, out=np.ones(len(flux)),
                             where=flux != 0)
    width = line_width(wave[1] - wave[0])
    edits = cleaning.Edits(wave, flux, *cleaning.clean(
        wave, flux, sky_strength(wave, header.get('BCV', 0.0)), transmission, width,
        single_exposures(wave, header.get('BCV', 0.0))), width)
    print('Proposed changes to final.fits:' if edits.items else
          'Nothing was found that needs to be cleaned')
    for number in edits.numbers():
        print('  %3d. %s' % (number, edits.text(number)))
    if places:
        print('Added with --clean-also:')
        add_places(edits, places)
    name = finished_name(header, '.')
    # Where the pipeline was started
    top = os.path.relpath('.', workdir)
    products = [name + end for end in ('.fits', '_err.fits', '.dat')]
    fitsfile, errorfile, textfile = [os.path.join(top, f) for f in products]
    title = '%s, final.fits and the proposed cleaning' % header['OBJECT']
    cleaning.plot('clean.png', title, edits)
    again = 'rusalt_claude.py --stages clean'
    if workdir != 'work':
        # With the night if the object has several
        folder = os.path.basename(workdir)
        matches = matching_work(folder, top)
        again += ' --object ' + (folder if len(matches) < 2 else
                                 matches[os.path.join(top, workdir)])
    if interactive:
        runlog.say('  They are numbered in the plot. Look for real narrow lines.\n'
                   '  In the plot, drag across a spike or dip to replace it, or click '
                   'on one to find its ends by itself. Click on a change to leave it '
                   'out, and again to put it back. Type + or - in the plot to zoom at the '
                   'cursor.\n'
                   '  Or type it here: 5455-5465 or 5461 to add, and 2 to leave out '
                   'number 2.')
        window = skywave.show_editor(cleaning.edit_plot, title, edits)
        go_ahead = ask_cleaning(edits, window)
        skywave.close_plots()
        if not go_ahead:
            runlog.say('Nothing was changed or saved. The spectrum without cleaning is '
                       '%s/final.fits.' % workdir)
            old = [f for f in products if os.path.exists(os.path.join(top, f))]
            if old:
                runlog.say('These are still from an earlier run: ' + ', '.join(old))
            print('To be asked again: ' + again)
            return
        cleaning.plot('clean.png', header['OBJECT'], edits)
    chosen = edits.numbers()
    cleaned, done = edits.result()
    record_reduction(header)
    header['CLEANED'] = (int((done > 0).sum()), 'Pixels replaced by clean')
    for number in chosen:
        header['HISTORY'] = 'clean: ' + edits.text(number)
    error = read_uncertainty('final.fits')
    if error is not None:
        # A replaced pixel was not really measured
        error = np.hypot(error, cleaned - flux)
    tofits('clean.fits', cleaned, hdr=header, overwrite=True)
    shutil.copyfile('clean.fits', fitsfile)
    if error is not None:
        write_uncertainty('clean.fits', error)
        shutil.copyfile(error_file('clean.fits'), errorfile)
    else:
        print('WARNING: final.fits has no uncertainty. Run the speccombine and '
              'later stages again to get it.')
        products.remove(name + '_err.fits')
        if os.path.exists(errorfile):
            os.remove(errorfile)             # it belongs to an earlier spectrum
    with open(textfile, 'w') as fout:
        fout.write('# %s\n# %s\n#\n' % (
            finalplot.full_title(header['OBJECT'].strip(), header,
                                 combined_exposures('.')), finalplot.reduction(header)))
        fout.write(TEXT_HEADER if error is not None else
                   TEXT_HEADER.rpartition(' ')[0] + '\n')
        if error is None:
            for pair in zip(wave, cleaned):
                fout.write('%.4f  %.4E\n' % pair)
        else:
            for row in zip(wave, cleaned, error):
                fout.write('%.4f  %.4E  %.4E\n' % row)
    print('Made %d of %d changes. Saved in this folder:\n  %s' % (
        len(chosen), len(edits.items), '\n  '.join(products)))
    added = [edits.items[n - 1][0] for n in chosen
             if edits.items[n - 1][1] == cleaning.ADDED]
    if added:
        print('To add the same ones again:\n  %s --clean-also ' % again + ','.join(
            '%.1f-%.1f' % (wave[p[0]] - 0.1, wave[p[-1]] + 0.1) for p in added))


def sky_line_width(trimmed):
    """The FWHM of the sky lines (A) in the exposure of a file in trm/, or None.

    They are measured in the sky that apall subtracted, which is in x1d/. If there are
    too few, as with --xsub, the width from the 2D frame is used, or the one that
    cleanup2d kept.
    """
    name = os.path.basename(trimmed)[:-len('c1.fits')] + '.fits'
    extracted = os.path.join(workdir, 'x1d', name.replace('trm', 'x1d'))
    if os.path.exists(extracted):
        data = fits.getdata(extracted)
        if len(data) > 2:
            sky = data[2, 0].astype(float)
            points = skywave.measure(spectrum_of(extracted)[0], sky,
                                     np.isfinite(sky) & (sky != 0))
            if len(points) > 1:
                return float(np.median(points[:, 3]))
    frame = os.path.join(workdir, 'wav', name.replace('trm', 'wav'))
    if os.path.exists(frame):
        return skywave.line_width(frame)
    frame = os.path.join(workdir, 'rec', name.replace('trm', 'rec'))
    return fits.getheader(frame).get(skywave.WIDTH) if os.path.exists(frame) else None


def resolution(wave):
    """The FWHM of the sky lines (A) at the wavelengths wave, or None if not known.

    It is the average of the exposures there, each of which has one width.
    """
    total, count = np.zeros((2, len(wave)))
    for f in sorted(glob(os.path.join(escape(workdir), 'trm', 'sci*c1.fits'))):
        width = sky_line_width(f)
        if width is None:
            continue
        ends = [spectrum_of(chip)[0][[0, -1]]
                for chip in glob(escape(f[:-len('1.fits')]) + '?.fits')]
        here = (wave >= np.min(ends)) & (wave <= np.max(ends))
        total[here] += width
        count[here] += 1
    known = count > 0
    if not known.any():
        return None
    # An exposure can be without a width: then that of the closest wavelength
    return np.interp(wave, wave[known], total[known] / count[known])


def element_signal_to_noise(wave, flux, error, width):
    """The median signal to noise ratio of a resolution element, or None if not known."""
    fs = sorted(glob(os.path.join(escape(workdir), 'trm', 'sci*c?.fits')))
    scales = os.path.join(workdir, 'flx', 'scales.dat')
    if error is None or width is None or not fs or not os.path.exists(scales):
        return None
    scales = np.loadtxt(scales, ndmin=1)
    if len(scales) != len(fs):
        return None                          # trm/ has changed since then
    noise = uncertainty.noise_only(*scaled_spectra(fs, 1 / scales, wave))
    return uncertainty.signal_to_noise(flux, error, noise, width / (wave[1] - wave[0]))


def own_curves():
    """Whether a standard star was calibrated with its own sensitivity curves.

    Otherwise it was calibrated with another star (--stdfolder), or its curves were made
    again since then. None if the files to tell this are not there.
    """
    known = None
    for f in sorted(glob(os.path.join(escape(workdir), 'flx', 'sci*c?.fits'))):
        name = os.path.basename(f)
        original = os.path.join(workdir, 'x1d', name.replace('flx', 'x1d'))
        if not os.path.exists(original):
            continue
        header, spectrum = fits.getheader(original), spectrum_of(original)
        for curve in glob(os.path.join(escape(workdir), 'std', '*' + name[-7:-5] + '.dat')):
            if abs(float(os.path.basename(curve)[3:8]) -
                   float(name[3:8])) >= standards.ANGLE:
                continue
            known = False
            flux, _ = saltcal.flux_calibrate(
                *spectrum, *np.loadtxt(curve, unpack=True), extfile,
                airmass=header['AIRMASS'], exptime=header['EXPTIME'])
            if np.allclose(flux, spectrum_of(f)[1], rtol=1e-3, atol=0):
                return True
    return known


def plot(savedfolder):
    """Plot the finished spectrum with its uncertainty and a summary of the observation.

    It is saved as PNG and PDF next to the finished spectrum.  A standard star has none,
    so final.fits is plotted and compared with the star's reference, and the plot goes
    to the folder in savedfolder with its curves.  This stage only needs the combined
    spectrum and small files in the work folder, and neither IRAF nor a display.
    """
    filename = os.path.join(workdir, 'clean.fits')
    final = os.path.join(workdir, 'final.fits')
    standard = os.path.exists(final) and isstdstar(final)
    if standard:
        filename = final
    if not os.path.exists(filename):
        runlog.say('WARNING: No %s to plot. The clean stage makes it (for a standard '
                   'star, the telluric stage makes final.fits).' % filename)
        return
    header = fits.getheader(filename)
    exposures = combined_exposures(workdir)
    name = finished_name(header, workdir)
    wave = fitshdr_to_wave(header)
    flux = fits.getdata(filename).astype(float)
    error = read_uncertainty(filename)
    width = resolution(wave)
    quality = finalplot.Quality(width, element_signal_to_noise(wave, flux, error, width))
    folders, label, reference, note = ['.'], name + '.fits', None, ''
    if standard:
        table = standard_table(header['OBJECT'])
        reference = (os.path.basename(table), *saltcal.read_standard(table))
        own = own_curves()
        if own is not None:
            note = ("Calibrated with this star's own curves: this shows how well they fit, "
                    'and is not an independent test' if own else
                    "Not calibrated with this star's present curves. With those of "
                    'another star, this tests the calibration')
        folders = standards.saved_as(workdir, savedfolder)
        label = ', '.join(os.path.join(os.path.basename(savedfolder),
                                       os.path.basename(f)) for f in folders)
        if own is False:
            runlog.say('This star was not calibrated with its present curves, so the plot '
                       'goes to its work folder, and not to the standards.')
            folders, label = [workdir], filename
        elif not folders:
            runlog.say('The present curves of this star are not in %s, so the plot goes to '
                       'its work folder. The savestandard stage saves them.' %
                       savedfolder)
            folders, label = [workdir], filename

    def make(places):
        """Save the plot in these folders."""
        products = [os.path.normpath(os.path.join(folder, name + end))
                    for folder in places for end in ('.png', '.pdf')]
        finalplot.make(products, header['OBJECT'].strip(), label,
                       wave, flux, error, header, exposures, reference, note,
                       TELLURIC_BANDS, quality)
        print('Saved the plot:\n  ' + '\n  '.join(products))
    try:
        make(folders)
    except OSError as problem:
        if not standard or folders == [workdir]:
            raise
        # The standards can be shared, and belong to somebody else
        warn('The plot could not be saved in %s, so it is in the work folder: %s' % (
            savedfolder, problem))
        make([workdir])


def make_parser():
    """The command line options, in the same groups as in README.md."""
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description='Reduce long-slit spectra from the RSS spectrograph on SALT.\n'
        'Start in a folder for the night. README.md has more about the stages,\n'
        'the options and the output files.',
        epilog='stages, in order:\n' + '\n'.join(
            '  %-13s %s' % stage for stage in STAGES.items()) +
        '\n\nexamples:\n'
        '  rusalt_claude.py ../2026-1-MLT-004.20261109.tar.bz2\n'
        '  rusalt_claude.py --object SN2026ahvu --stages extract+')
    parser.add_argument(
        'input', nargs='*',
        help="SALT's .tar.bz2 archive, a folder with its product files, or "
        'mbxgpP*_wr.fits or mbxgpP*.fits frames. The default is the current '
        'folder. The files are not changed.')

    group = parser.add_argument_group('what to reduce')
    group.add_argument(
        '--object', default=None, metavar='NAME',
        help='Reduce only this target (as in the OBJECT keyword). Without it, if '
        'there are several, you can choose. To repeat stages, add the night if the '
        'object has several, such as SN2026ahvu-20261109.')
    group.add_argument(
        '--stages', default='all',
        help='Stages to run: "all", one stage, a comma separated list, a range '
        '"first-last", or "first+" for a stage and all after it. The default is '
        'all. They are listed below.')

    group = parser.add_argument_group('questions')
    group.add_argument(
        '--noninteractive', action='store_true',
        help='Ask nothing: reduce all objects, extract the object nearest the usual '
        'row of the target, use our own wavelengths if they are reliable, make '
        'the suggested correction with sky lines, use the original of a frame if SALT\'s '
        'cosmic ray cleaning has cut into the target, and make all changes of the '
        'clean stage. --wavelengths, --skylines and --cosmics change that.')
    group.add_argument(
        '--interactive-standards', action='store_true',
        help='Extract standard stars interactively too. Otherwise apall always '
        'does them by itself.')

    group = parser.add_argument_group('standard stars')
    group.add_argument(
        '--stdfolder', default=None, metavar='FOLDER',
        help='Standard star to use: its name in work/, the folder where it was '
        'reduced, or one with its std and tel folders. The default is the star '
        'reduced in the same run, or else the best saved one.')
    group.add_argument(
        '--standards', default=None, metavar='FOLDER',
        help='Folder in which standard stars are saved for other nights. The '
        'default is the closest folder called "standards" up to three levels '
        'above the current one, or a new one next to the current folder.')
    group.add_argument(
        '--wavesol', action='append', default=[], metavar='SOURCE',
        help="Where to find the wavelengths for a standard star: SALT's .tar.bz2 "
        'archive of a science observation with the same setting, from any night. It '
        'does not have to be unpacked or reduced. A product folder, a _wr.fits '
        'frame, or an arc (mbxgpP*.fits) or its folder works too. Can be repeated.')

    group = parser.add_argument_group('cosmic rays')
    group.add_argument(
        '--cosmics', default=None, choices=['ask', 'salt', 'suggested'],
        help="What to do with a frame in which SALT's cosmic ray cleaning has cut "
        "into the target: ask, keep SALT's frame, or use the original as "
        'suggested. The default is to ask, or suggested with --noninteractive.')
    group.add_argument(
        '--from-original', action='store_true',
        help="Use the original mbxgpP*.fits frames for all, and not SALT's cosmic "
        'ray cleaning.')
    group.add_argument(
        '--bright', action='store_true',
        help='Less aggressive cosmic ray removal for bright objects. Without it, that '
        'is only done for frames that need it. It does not affect frames that SALT '
        'has already cleaned.')

    group = parser.add_argument_group('wavelengths, extraction and cleaning')
    group.add_argument(
        '--wavelengths', default=None, choices=['ask', 'salt', 'ours', 'suggested'],
        help="What to do if SALT's wavelengths differ from our own, worked out from "
        "the same arc: ask, keep SALT's, use ours, or do what is suggested, which is "
        'ours unless a check fails. The default is to ask, or suggested with '
        '--noninteractive.')
    group.add_argument(
        '--skylines', default=None, dest='skychoice',
        choices=['ask', 'keep', 'suggested'] + list(skywave.TERMS),
        help="What the skylines stage does with the science frames' wavelengths. "
        'The default is to ask, or suggested with --noninteractive.')
    group.add_argument(
        '--xsub', action='store_true',
        help='Extract from the image from which the background stage has '
        'subtracted the sky. Rarely needed: apall subtracts the sky next to the '
        'target anyway.')
    group.add_argument(
        '--clean-also', default=None, metavar='PLACES',
        help='Wavelengths (A) of more spikes and dips for the clean stage, separated '
        'by commas, such as 5461,6340-6352. At a single wavelength the spike is '
        'found; a range is replaced as it is. They can also be added in the plot.')
    return parser


def main():
    """Run the pipeline with the options from the command line."""
    global interactive, interactive_standards, workdir
    parser = make_parser()
    args = parser.parse_args()
    try:
        places = cleaning.read_places(args.clean_also or '')
    except ValueError as error:
        parser.error('--clean-also: %s' % error)
    runlog.start()
    interactive = not args.noninteractive
    interactive_standards = args.interactive_standards
    args.wavesol = inputs.wavelength_sources(args.wavesol)
    paths = args.input
    if paths or 'sorting' in choose_stages(args.stages):
        found, frames, chosen = inputs.collect(paths or ['.'])
        targets = inputs.targets_in(frames, chosen)
        if not targets:
            runlog.stop('No RSS spectra (mbxgpP*_wr.fits or mbxgpP*.fits) in %s. '
                        "Give SALT's .tar.bz2 file, a folder or the frames." %
                        ', '.join(found))
        if args.object is not None and args.object not in targets:
            runlog.stop('No spectra of %s. Targets there: %s' % (
                args.object, ', '.join(sorted(targets))))
        if args.object is None and len(targets) > 1:
            # Files that were named, and folders (the archives are unpacked now)
            files = [p for p in paths if os.path.isfile(p) and
                     not inputs.ARCHIVE.search(p)]
            run_targets(targets, args, files + found)
            sys.exit()
        args.object = args.object or list(targets)[0]
        workdir = inputs.work_folder(args.object, targets[args.object])
    else:
        workdir = find_work(args.object)
    run(dostages=args.stages, stdsfolder=args.stdfolder,
        savedfolder=args.standards, paths=paths or ['.'],
        objname=args.object, wavesources=args.wavesol, brightstar=args.bright,
        xsub=args.xsub, fromoriginal=args.from_original,
        skychoice=args.skychoice or ('ask' if interactive else 'suggested'),
        cosmicchoice=args.cosmics or ('ask' if interactive else 'suggested'),
        wavechoice=args.wavelengths or ('ask' if interactive else 'suggested'),
        places=places)
    print('Thanks for using this pipeline!')


if __name__ == '__main__':
    main()
