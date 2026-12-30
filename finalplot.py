# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The plot of the finished spectrum, with a summary of the observation.

Everything in the summary comes from the headers. What a header does not have is left
out, so that a missing keyword never stops the pipeline.
"""
import re
import textwrap

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.ndimage import median_filter

import saltwave

INK, GREY, LIGHT, BLUE = '#191919', '#666666', '#e4e4e4', '#257de0'
# The strongest telluric absorption (A, in air), which is marked in the plot
TELLURIC = [(6865., 6950.), (7590., 7700.)]
# The limits on the wavelength axis are multiples of this (A)
ROUND = 100.0


def number(header, key):
    """A keyword as a number, or None if it is missing or something else."""
    try:
        value = float(header.get(key))
    except (TypeError, ValueError):
        return None
    return value if np.isfinite(value) else None


def text(header, key):
    """A keyword as text, which is empty if it is missing."""
    value = header.get(key)
    return value.strip() if isinstance(value, str) else ''


def short(value):
    """A number with up to 3 decimals, without zeros at the end."""
    return ('%.3f' % value).rstrip('0').rstrip('.')


def different(values):
    """The different values that are not empty, joined, in the order they come in."""
    return ', '.join(dict.fromkeys(value for value in values if value))


def grating_angles(exposures):
    """The grating angles that were combined, such as "13.25, 20.00 (2x)".

    They have two decimals, as in the names of the files.
    """
    angles = [number(header, 'GR-ANGLE') for header in exposures]
    angles = ['%.2f' % angle for angle in angles if angle is not None]
    return ', '.join(angle + '\N{DEGREE SIGN}' + (
        '\N{NO-BREAK SPACE}(%dx)' % angles.count(angle) if angles.count(angle) > 1 else '')
        for angle in sorted(set(angles), key=float))


def exposure_times(header, exposures):
    """The total exposure time, and how it was divided."""
    total = number(header, 'EXPTIME')
    if total is None:
        return ''
    times = [number(h, 'EXPTIME') for h in exposures]
    words = '%.0f s' % total
    if len(times) > 1 and None not in times:
        if max(times) - min(times) < 1:
            words += ' (%d x %.0f s)' % (len(times), np.mean(times))
        else:
            words += ' (%s s)' % ' + '.join('%.0f' % t for t in times)
    return words


def observed(exposures):
    """The first start and the last end of the exposures (UTC), or an empty text."""
    starts, ends = [], []
    for header in exposures:
        length = number(header, 'EXPTIME')
        try:
            # DATE-OBS of one exposure has no time
            start = Time(text(header, 'DATE-OBS')[:10] + 'T' + text(header, 'UTC-OBS'),
                         scale='utc').mjd
        except ValueError:
            return ''
        starts.append(start)
        ends.append(start + (length or 0) / 86400)
    if not starts:
        return ''
    first, last = [Time(mjd, format='mjd', scale='utc').strftime('%Y-%m-%d %H:%M')
                   for mjd in (min(starts), max(ends))]
    # The date again only if it changed in between
    return first + ' to ' + (last if last[:10] != first[:10] else last[11:])


def ut_date(header, exposures):
    """The UT date on which the first exposure started, or an empty text.

    Without the exposures, it is that of the average time in header.
    """
    date = (observed(exposures) or text(header, 'DATE-OBS'))[:10]
    return date if re.fullmatch(r'\d{4}-\d\d-\d\d', date) else ''


def full_title(title, header, exposures):
    """The object, telescope/instrument and UT date, for the title."""
    date = ut_date(header, exposures)
    return '   '.join([title, '%s/%s' % (text(header, 'OBSERVAT') or 'SALT',
                                         text(header, 'INSTRUME') or 'RSS')] +
                      (['UT ' + date] if date else []))


def coordinates(header):
    """The coordinates of the target, in sexagesimal and in degrees."""
    ra, dec = text(header, 'RA'), text(header, 'DEC')
    try:
        place = SkyCoord(ra, dec, unit=('hourangle', 'deg'))
    except ValueError:
        return '', ''
    return ra + '  ' + dec, '%.5f  %+.5f' % (place.ra.deg, place.dec.deg)


def slit_width(header):
    """The width of the slit, from the name of its mask: PL0150N001 is 1.5 arcsec."""
    match = re.match(r'PL(\d{4})', text(header, 'MASKID'))
    return short(int(match.group(1)) / 100) + '"' if match else text(header, 'MASKID')


def signal_to_noise(flux, error):
    """The median signal to noise ratio of a pixel."""
    if error is None:
        return ''
    good = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    if not good.any():
        return ''
    return '%.3g per pixel (median)' % np.median(flux[good] / error[good])


def summary(header, exposures, wave, flux, error):
    """The summary, as three columns of (name, value). Only what is known is in it.

    header is that of the finished spectrum, and exposures has those of the exposures
    that were combined. If there are none, what is only in those is left out.
    """
    sexagesimal, degrees = coordinates(header)
    equinox = number(header, 'EQUINOX')
    mjd, airmass, angle = [number(header, key) for key in ('MJD-OBS', 'AIRMASS', 'PA')]
    when = observed(exposures)
    try:
        binning = '%dx%d' % saltwave.binning(header)
    except (KeyError, ValueError, IndexError, AttributeError):
        binning = ''
    gratings = different(text(h, 'GRATING') for h in exposures) or text(
        header, 'GRATING')
    slits = different(slit_width(h) for h in exposures) or slit_width(header)
    columns = [
        [('RA, Dec' + (' (J%.0f)' % equinox if equinox else ''), sexagesimal),
         ('in degrees', degrees),
         ('Proposal', different([text(header, 'PROPID'), text(header, 'PROPOSER')])),
         ('Slit width', slits),
         ('Position angle', '' if angle is None else short(angle) +
          '\N{DEGREE SIGN}')],
        [('Observed (UTC)', when or text(header, 'DATE-OBS')[:16].replace('T', ' ')),
         ('MJD-OBS', '' if mjd is None else '%.5f' % mjd + (
             ' (mean start)' if len(exposures) != 1 else ' (start)')),
         ('Exposure', exposure_times(header, exposures)),
         ('Airmass', '' if airmass is None else '%.2f' % airmass + (
             ' (mean)' if len(exposures) != 1 else '')),
         ('Signal/noise', signal_to_noise(flux, error))],
        [('Telescope', text(header, 'OBSERVAT') or 'SALT'),
         ('Instrument', text(header, 'INSTRUME') or 'RSS'),
         ('Grating', gratings),
         ('Grating angle' + ('s' if ',' in grating_angles(exposures) else ''),
          grating_angles(exposures)),
         ('Sampling', '%.2f \N{ANGSTROM SIGN} per ' % (wave[1] - wave[0]) + (
             'binned pixel (%s)' % binning if binning not in ('', '1x1')
             else 'pixel'))]]
    return [[row for row in column if row[1]] for column in columns]


def wavelength_limits(wave):
    """The first and last wavelength of the plot, as round numbers."""
    return (ROUND * np.floor(wave[0] / ROUND + 1e-6),
            ROUND * np.ceil(wave[-1] / ROUND - 1e-6))


def flux_limits(flux, error):
    """The limits of the flux axis: always with zero, and fitted to the spectrum.

    A single bad pixel does not count, and neither do pixels at the ends that are much
    noisier than the rest, unless what is there is significant.
    """
    good = np.isfinite(flux)
    if error is not None:
        known = good & np.isfinite(error) & (error > 0)
        if known.any():
            usual = np.median(error[known])
            good = known & ((error < 3 * usual) | (np.abs(flux) > 10 * error))
    if not good.any():
        return 0.0, 1.0
    smooth = median_filter(flux[good], 3)
    low, high = min(0.0, smooth.min()), max(0.0, smooth.max())
    if high == low:
        return 0.0, 1.0
    return low - (0.03 * (high - low) if low < 0 else 0), high + 0.08 * (high - low)


def make(filenames, title, name, wave, flux, error, header, exposures):
    """Save the plot under each of the filenames; their ends say in which format.

    error can be None. title is the object, and name the file with the spectrum.
    """
    # Without pyplot, so that this needs no display and leaves open windows alone
    from matplotlib import rc_context
    from matplotlib.figure import Figure
    from matplotlib.ticker import MultipleLocator

    # (Type 42 fonts, so that the text in the PDF can be edited and searched)
    with rc_context({'pdf.fonttype': 42, 'text.usetex': False,
                     'font.family': 'DejaVu Sans'}):
        figure = Figure(figsize=(11, 7.5))
        # An object can have a $, which is not mathematics
        title = full_title(title, header, exposures)
        # Smaller if a long name would run into that of the file, at the right
        room = (0.87 - 0.0072 * len(name)) / (0.0138 * len(title))
        figure.text(0.075, 0.955, title, fontsize=17 * min(1, room), weight='bold',
                    color=INK, va='center', parse_math=False)
        figure.text(0.975, 0.955, name, fontsize=10, color=GREY, va='center',
                    ha='right', parse_math=False)
        bottom = 0.910
        for left, indent, rows in zip((0.075, 0.385, 0.70), (0.105, 0.105, 0.095),
                                      summary(header, exposures, wave, flux, error)):
            place = 0.910
            for key, value in rows:
                figure.text(left, place, key, fontsize=8.5, color=GREY, va='center')
                # Many grating angles take more than one line
                for line in textwrap.wrap(value, 32):
                    figure.text(left + indent, place, line, fontsize=8.5, color=INK,
                                va='center', parse_math=False)
                    place -= 0.025
            bottom = min(bottom, place)

        # The spectrum gets the rest of the page, with the legend just above it
        axis = figure.add_axes((0.075, 0.085, 0.90, bottom - 0.03 - 0.085))
        low, high = flux_limits(flux, error)
        power = int(np.floor(np.log10(high)))
        scale = 10.0 ** power
        first, last = wavelength_limits(wave)
        for start, end in TELLURIC:
            if start < last and end > first:
                axis.axvspan(max(start, first), min(end, last), color='#f1f1f1', lw=0)
                axis.text((start + end) / 2, 0.985, '\N{CIRCLED PLUS}', color=GREY,
                          transform=axis.get_xaxis_transform(), ha='center', va='top')
        if low < 0:
            axis.axhline(0, color=GREY, lw=0.6)
        if error is not None:
            axis.fill_between(wave, (flux - error) / scale, (flux + error) / scale,
                              color=BLUE, alpha=0.3, lw=0)
        axis.plot(wave, flux / scale, color=INK, lw=0.8, label='flux')
        if error is not None:
            axis.plot(wave, error / scale, color=BLUE, lw=0.8,
                      label='uncertainty (1\N{GREEK SMALL LETTER SIGMA})')
            axis.legend(frameon=False, loc='lower right', bbox_to_anchor=(1.0, 1.01),
                        ncols=2, borderaxespad=0, fontsize=9, labelcolor=INK)
        axis.set_xlim(first, last)
        axis.set_ylim(low / scale, high / scale)
        axis.minorticks_on()
        if last - first > 3000:
            axis.xaxis.set_minor_locator(MultipleLocator(ROUND))
        axis.tick_params(which='both', direction='in', top=True, right=True,
                         color=GREY, labelcolor=INK)
        axis.set_xlabel('Wavelength in air, barycentric (\N{ANGSTROM SIGN})')
        axis.set_ylabel(r'$F_\lambda$ ($10^{%d}$ erg cm$^{-2}$ s$^{-1}$ '
                        '\N{ANGSTROM SIGN}$^{-1}$)' % power)
        for filename in filenames:
            figure.savefig(filename, dpi=200)
