"""Find the objects on the slit, choose the target, and check that it was extracted.

apall by itself picks the brightest object.  That is often not the target, because a
bright star is usually put on the slit for alignment.  So apall is started on the
object nearest the row where the target usually is.  It can be changed there.

Rows are without binning in the constants, and in the binning of the frame, counted
from 1 as in apall and ds9, everywhere else.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

TARGET = 2000            # where the target usually is: row 500 with 4 pixel binning
NEAR = 100               # this close to it counts as there: 25 rows, 13 arcsec
ROWS = (204, 3796)       # rows that are used: the ends of the slit are dark
COLUMNS = 1000           # in the middle of the frame, like nsum of apall
SMOOTH = 400             # rows; wider light, such as the sky and a galaxy, is left out
BRIGHT = 0.1             # of the brightest object: fainter ones are not mentioned
SIGNIFICANT = 8.0        # times the noise


def expected_row(ybin):
    """The row where the target usually is."""
    return TARGET // ybin


def is_near(row, ybin):
    """Is this row where the target usually is?"""
    return abs(row - expected_row(ybin)) <= NEAR / ybin


def find(data, ybin):
    """Return a list of (row, height) of the objects on the slit, brightest first."""
    middle = data.shape[1] // 2
    profile = np.median(data[:, max(middle - COLUMNS // 2, 0):middle + COLUMNS // 2],
                        axis=1)
    first, last = ROWS[0] // ybin, min(ROWS[1] // ybin, len(profile))
    profile = profile[first:last] - median_filter(profile, SMOOTH // ybin + 1)[first:last]
    noise = 1.48 * np.median(abs(profile - np.median(profile)))
    limit = max(SIGNIFICANT * noise, 1e-6)
    peaks, _ = find_peaks(profile, height=limit, prominence=limit,
                          distance=max(32 // ybin, 1))
    return sorted(((int(row) + first + 1, float(profile[row])) for row in peaks),
                  key=lambda item: -item[1])


def bright(objects):
    """Those of the objects that are not much fainter than the brightest."""
    return [item for item in objects if item[1] >= BRIGHT * objects[0][1]]


def level(height, brightest):
    """Text that says how bright an object is."""
    if height == brightest:
        return 'the brightest'
    percent = 100 * height / brightest
    return '%.0f%% as bright' % percent if percent >= 1 else 'less than 1% as bright'


def describe(objects, brightest):
    """Text with the rows of objects, and how bright they are."""
    return ', '.join('row %d (%s)' % (row, level(height, brightest))
                     for row, height in objects)


def nearest(objects, ybin):
    """The object nearest the row where the target usually is, or None without any."""
    return min(objects, key=lambda item: abs(item[0] - expected_row(ybin)), default=None)


def before_extraction(name, chosen, objects, ybin):
    """Text that says which object was chosen, and what else is on the slit."""
    expected = expected_row(ybin)
    if chosen is None:
        return ('%s: no clear object was found on the slit, so apall looks for the '
                'brightest one itself. The target is usually near row %d.'
                % (name, expected))
    text = '%s: starting on the object nearest row %d, at %s.' % (
        name, expected, describe([chosen], objects[0][1]))
    others = [item for item in objects if item != chosen
              and (item in bright(objects) or is_near(item[0], ybin))]
    if others:
        text += ' Also on the slit: %s.' % describe(others, objects[0][1])
    if not is_near(chosen[0], ybin):
        text += (' Nothing was found within %d rows of row %d, so the target may be too '
                 'faint to be found.' % (NEAR // ybin, expected))
    return text


def aperture_entry(name, row, columns):
    """An entry for apall's database: an aperture at this row, that is not traced yet.

    It is what apall itself makes with the parameters in extract.
    """
    middle = columns // 2
    lines = ['begin\taperture %s 1 %d. %g' % (name, middle, row),
             '\timage\t%s' % name, '\taperture\t1', '\tbeam\t1',
             '\tcenter\t%d. %g' % (middle, row),
             '\tlow\t%d. -5.' % (1 - middle), '\thigh\t%d. 5.' % (columns - middle),
             '\tbackground', '\t\txmin -200.', '\t\txmax 200.',
             '\t\tfunction legendre', '\t\torder 5', '\t\tsample -200:-50,50:200',
             '\t\tnaverage -10', '\t\tniterate 5', '\t\tlow_reject 3.',
             '\t\thigh_reject 3.', '\t\tgrow 0.', '\taxis\t2',
             # The trace: a Legendre polynomial of order 1, which is 0 everywhere
             '\tcurve\t5', '\t\t2.', '\t\t1.', '\t\t1.', '\t\t%d.' % columns, '\t\t0.']
    return '\n'.join(lines) + '\n\n'


def after_extraction(name, row, objects, ybin):
    """A warning if the object extracted at this row is far from the usual one, or None.

    An object near the usual row is mentioned even if it is much fainter.
    """
    if is_near(row, ybin):
        return None
    message = ('%s: apall extracted the object at row %.0f, but the target is usually '
               'near row %d. This may be the alignment star.'
               % (name, row, expected_row(ybin)))
    others = [item for item in objects
              if abs(item[0] - row) > 32 / ybin
              and (item in bright(objects) or is_near(item[0], ybin))]
    if others:
        message += ' Also on the slit: %s.' % describe(others, objects[0][1])
    return message
