"""How much light reaches each part of the slit, measured from night-sky lines.

The sky fills the slit evenly, so the strength of a sky line along the slit shows
where light is lost (vignetting).  Unlike the total light in a row, it has no
starlight in it, because the light on both sides of the line is subtracted.

The response is 1 in the middle of the slit, where standard stars and most targets
are, so their flux does not change.  It is the same at all wavelengths.

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import numpy as np
from numpy.polynomial import Legendre

# Strong night-sky lines without close neighbours of similar strength (air, A)
LINES = (5577.3, 6300.3, 6863.9, 7276.4, 7750.6, 7913.7, 7993.3, 8344.6)
ORDER = 4                # of the fit along the slit
ROWS = (280, 3880)       # rows that are used, without binning: the ends are dark
TARGET = 160             # rows to leave out on each side of the target
MAX_FWHM = 10.0          # A: with a lower resolution the lines overlap


def line_light(data, bpm, wave, first, last, fwhm):
    """The light in each usable line, for every row, as a list."""
    found = []
    for line in LINES:
        away = abs(wave - line) / fwhm
        on, side = away < 1.2, (away > 1.5) & (away < 2.5)
        if wave[0] > line - 3 * fwhm or wave[-1] < line + 3 * fwhm or \
                (bpm[first:last][:, on | side] > 0).any():
            continue
        light = data[:, on].mean(axis=1) - np.median(data[:, side], axis=1)
        noise = np.median(abs(np.diff(light[first:last])))
        if np.median(light[first:last]) > 2 * noise:
            found.append(light)
    return found


def response(data, bpm, wave, ybin, fwhm):
    """Return the response of every row, or None, and a line of text about it.

    fwhm is the width of the sky lines (A), and ybin the binning along the slit.
    """
    if fwhm > MAX_FWHM:
        return None, 'the sky lines overlap at this resolution or slit width'
    first, last = ROWS[0] // ybin, min(ROWS[1] // ybin, len(data))
    lines = line_light(data, bpm, wave, first, last, fwhm)
    if not lines:
        return None, 'there are no strong sky lines in this frame'
    rows = np.arange(len(data))
    target = first + int(np.argmax(np.median(data[first:last], axis=1)))
    use = (rows >= first) & (rows < last) & (abs(rows - target) > TARGET // ybin)
    light = np.sum(lines, axis=0)
    good = use
    for _ in range(10):
        # other objects and cosmic rays are outliers
        fit = Legendre.fit(rows[good], light[good], ORDER, domain=[first, last - 1])
        left = abs(light - fit(rows))
        good = use & (left < 4 * 1.48 * np.median(left[good]))
    # Beyond the used rows the response keeps its last value
    result = fit(np.clip(rows, first, last - 1)) / fit(len(data) // 2)
    if not 0.2 < result.min() <= result.max() < 1.5:
        return None, 'the fit to the sky lines failed'
    return result, 'from %d sky line%s, between %.2f and %.2f of the middle' % (
        len(lines), 's' if len(lines) > 1 else '', result.min(), result.max())
