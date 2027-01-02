# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""The plot of the finished spectrum, with a summary of the observation.

A standard star is also compared with its reference.

Everything in the summary comes from the headers. What a header does not have is left
out, so that a missing keyword never stops the pipeline.
"""
import collections
import re
import textwrap

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.ndimage import median_filter

import saltwave

INK, GREY, BLUE, ORANGE = '#191919', '#666666', '#257de0', '#f47230'
# The strongest telluric absorption (A, in air), which is marked in the plot
TELLURIC = [(6865., 6950.), (7590., 7700.)]
# The limits on the wavelength axis are multiples of this (A)
ROUND = 100.0
# In a slit wider than this (arcsec), the light of a star does not fill the slit
WIDE_SLIT = 2.0
# The keywords that say when, by whom and with what it was reduced
REDUCED, REDUCER, PIPELINE = 'REDUCED', 'REDUCER', 'PIPELINE'
# The FWHM of a line at each wavelength (A), and the signal to noise ratio of a
# resolution element. Both can be None
Quality = collections.namedtuple('Quality', 'width signal')
UNKNOWN = Quality(None, None)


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
    words = '%.0f sec' % total
    if len(times) > 1 and None not in times:
        if max(times) - min(times) < 1:
            words += ' (%d x %.0f sec)' % (len(times), np.mean(times))
        else:
            words += ' (%s)' % ' + '.join('%.0f' % t for t in times)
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
    """The coordinates of the target, in sexagesimal and in degrees.

    Southern declinations have a real minus sign, which is longer than a hyphen.
    """
    ra, dec = text(header, 'RA'), text(header, 'DEC')
    try:
        place = SkyCoord(ra, dec, unit=('hourangle', 'deg'))
    except ValueError:
        return '', ''
    return tuple(words.replace('-', '\N{MINUS SIGN}') for words in (
        ra + '  ' + dec, '%.5f  %+.5f' % (place.ra.deg, place.dec.deg)))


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


def span(first, last, form):
    """Two numbers as text, or one if they look the same."""
    first, last = form % first, form % last
    return first if first == last else first + ' \N{EM DASH} ' + last


def quality_rows(quality, wave, wide):
    """The resolution, the resolving power and the signal to noise ratio, as text.

    wide says that the slit is so wide that the resolution is only a limit.
    """
    width = quality.width
    if width is None:
        return '', '', ''
    power = wave / width
    # The smallest and the largest, with the wavelengths where they are. Round numbers:
    # the width is not known better than a few percent
    power = ' \N{EM DASH} '.join('%.0f (%.0f \N{ANGSTROM SIGN})' % (
        float('%.2g' % power[i]), ROUND * round(wave[i] / ROUND))
        for i in (np.argmin(power), np.argmax(power)))
    signal = ''
    if quality.signal is not None:
        signal = '%.3g per ' % quality.signal + (
            '%.0f \N{ANGSTROM SIGN} (median)' % np.median(width) if wide else
            'resolution element')
    more, less = ('\N{GREATER-THAN OR EQUAL TO} ', '\N{LESS-THAN OR EQUAL TO} '
                  ) if wide else ('', '')
    return (less + span(width.max() if wide else width.min(), width.max(), '%.1f') +
            ' \N{ANGSTROM SIGN} FWHM (sky lines)', more + power, signal)


def summary(header, exposures, wave, flux, error, quality=UNKNOWN):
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
    wide = any(float(value) > WIDE_SLIT
               for value in re.findall(r'([\d.]+)"', slits))
    width, power, signal = quality_rows(quality, wave, wide)
    columns = [
        [('RA, Dec' + (' (J%.0f)' % equinox if equinox else ''), sexagesimal),
         ('in degrees', degrees),
         ('Proposal', different([text(header, 'PROPID'), text(header, 'PROPOSER')])),
         ('Slit width', slits),
         ('Position angle', '' if angle is None else '%.1f' % angle +
          '\N{DEGREE SIGN}')],
        [('Observed (UTC)', when or text(header, 'DATE-OBS')[:16].replace('T', ' ')),
         ('MJD-OBS', '' if mjd is None else '%.5f' % mjd + (
             ' (mean start)' if len(exposures) != 1 else ' (start)')),
         ('Exposure', exposure_times(header, exposures)),
         ('Airmass', '' if airmass is None else '%.2f' % airmass + (
             ' (mean)' if len(exposures) != 1 else '')),
         ('Signal/noise', signal or signal_to_noise(flux, error)),
         ('Resolving power', power)],
        [('Telescope', text(header, 'OBSERVAT') or 'SALT'),
         ('Instrument', text(header, 'INSTRUME') or 'RSS'),
         ('Grating', gratings),
         ('Grating angle' + ('s' if ',' in grating_angles(exposures) else ''),
          grating_angles(exposures)),
         ('Sampling', '%.2f \N{ANGSTROM SIGN} per ' % (wave[1] - wave[0]) + (
             'binned pixel (%s)' % binning if binning not in ('', '1x1')
             else 'pixel')),
         ('Resolution', width)]]
    return [[row for row in column if row[1]] for column in columns]


def reduction(header):
    """When and by whom the spectrum was reduced, and with which version, as text.

    Versions before 1.3 did not record this.
    """
    when, who, what = [text(header, key) for key in (REDUCED, REDUCER, PIPELINE)]
    if not when and not who and not what:
        return 'reduced with rusalt_claude (date, user and version were not recorded)'
    words = ['reduced']
    if when:
        words.append(when[:16].replace('T', ' ') + ' UTC')
    if who:
        words.append('by ' + who)
    return ' '.join(words + ['with ' + (what or 'rusalt_claude')])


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


def compare(wave, flux, refwave, refflux):
    """Compare a standard star with its reference, averaged over the same wavelengths.

    Most references have a value every 50 A, which is an average over that range. Those
    with finer steps are averaged over 25 A, as is the spectrum. Returns the middle of
    each range that the spectrum covers, the reference there, and the spectrum divided
    by the reference.
    """
    step = np.median(np.diff(refwave))
    coarse = step >= 10
    width = step if coarse else 25.0
    centres = refwave if coarse else np.arange(
        np.ceil(refwave[0] / width), refwave[-1] / width) * width
    found = []
    for centre in centres:
        if centre - width / 2 < wave[0] or centre + width / 2 > wave[-1]:
            continue
        here = np.abs(wave - centre) <= width / 2
        there = np.abs(refwave - centre) <= width / 2
        expected = np.mean(refflux[there]) if there.any() else np.nan
        if np.isfinite(flux[here]).any() and expected > 0:
            found.append((centre, expected, np.nanmean(flux[here]) / expected))
    return np.array(found).reshape(-1, 3).T


def draw_ratio(axis, points, note, bands):
    """The lower panel for a standard star: the spectrum divided by its reference.

    In the telluric bands a reference can still have the absorption that was removed
    from the spectrum. So the points there are open, and do not count.
    """
    wave, _, ratio = points
    half = np.diff(wave).min() / 2 if len(wave) > 1 else 0
    inside = np.zeros(len(wave), dtype=bool)
    for first, last in bands:
        inside |= (wave + half > first) & (wave - half < last)
    counted = ratio[~inside]
    reach = np.clip(2 * np.abs(counted - 1).max(), 0.05, 0.5) if len(counted) else 0.5
    axis.axhline(1, color=GREY, lw=0.6)
    axis.plot(wave[~inside], ratio[~inside], 'o', color=ORANGE, ms=3.5)
    beyond = np.abs(ratio - 1) > reach
    axis.plot(wave[inside & ~beyond], ratio[inside & ~beyond], 'o', color=ORANGE,
              mfc='none', ms=3.5)
    # Off the scale: an arrow at the edge
    for chosen, marker, place in ((ratio > 1, '^', 0.97), (ratio < 1, 'v', 0.03)):
        here = beyond & chosen
        axis.plot(wave[here], np.full(here.sum(), place), marker, color=ORANGE,
                  mfc='none', ms=5, transform=axis.get_xaxis_transform())
    axis.set_ylim(1 - reach, 1 + reach)
    axis.set_ylabel('flux / reference')
    if inside.any():
        note += '\n' * bool(note) + ('Open: in the telluric bands, which the reference '
                                     'can still have. An arrow is off the scale')
    axis.text(0.01, 0.05, note, transform=axis.transAxes, fontsize=8, color=GREY,
              va='bottom', parse_math=False)
    if len(counted):
        axis.text(0.99, 0.05, 'median %.3f, scatter %.1f%% (rms)' % (
            np.median(counted), 100 * np.std(counted)), transform=axis.transAxes,
            fontsize=8.5, color=INK, va='bottom', ha='right')


def make(filenames, title, name, wave, flux, error, header, exposures,
         reference=None, note='', bands=(), quality=UNKNOWN):
    """Save the plot under each of the filenames; their ends say in which format.

    error can be None. title is the object, and name the file with the spectrum. For a
    standard star, reference has the name, wavelengths and fluxes of its table, and note
    is written in the comparison. bands are the telluric bands that were corrected.
    quality has the resolution and the signal to noise ratio.
    """
    points = compare(wave, flux, *reference[1:]) if reference else np.empty((3, 0))
    compared = points.shape[1] > 0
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
                                      summary(header, exposures, wave, flux, error,
                                              quality)):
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
        foot = 0.30 if compared else 0.085
        axis = figure.add_axes((0.075, foot, 0.90, bottom - 0.03 - foot))
        low, high = flux_limits(flux, error)
        if compared:
            high = max(high, 1.05 * points[1].max())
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
        if compared:
            axis.plot(points[0], points[1] / scale, 'o', color=ORANGE, ms=3.5,
                      label='reference (%s)' % reference[0])
        if error is not None or compared:
            axis.legend(frameon=False, loc='lower right', bbox_to_anchor=(1.0, 1.01),
                        ncols=3, borderaxespad=0, fontsize=9, labelcolor=INK)
        # At the height of the legend
        axis.annotate(reduction(header), (0, 1), xytext=(0, 9), color=GREY, fontsize=8.5,
                      xycoords='axes fraction', textcoords='offset points',
                      parse_math=False)
        axis.set_ylim(low / scale, high / scale)
        panels = [axis]
        if compared:
            panels.append(figure.add_axes((0.075, 0.085, 0.90, foot - 0.10)))
            draw_ratio(panels[1], points, note, bands)
        for panel in panels:
            panel.set_xlim(first, last)
            panel.minorticks_on()
            if last - first > 3000:
                panel.xaxis.set_minor_locator(MultipleLocator(ROUND))
            panel.tick_params(which='both', direction='in', top=True, right=True,
                              color=GREY, labelcolor=INK)
            panel.tick_params(labelbottom=panel is panels[-1])
        panels[-1].set_xlabel('Wavelength in air, barycentric (\N{ANGSTROM SIGN})')
        axis.set_ylabel(r'$F_\lambda$ ($10^{%d}$ erg cm$^{-2}$ s$^{-1}$ '
                        '\N{ANGSTROM SIGN}$^{-1}$)' % power)
        for filename in filenames:
            figure.savefig(filename, dpi=200)
