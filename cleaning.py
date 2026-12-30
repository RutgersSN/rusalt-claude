"""Remove what the reduction left behind in a final spectrum.

Three kinds of defects are replaced:

* Spikes and dips of a few pixels, such as missed cosmic rays, anywhere.  A real
  line cannot be narrower than the resolution, so only features that a narrower
  shape fits better than a line are taken.  Wider ones are taken too if the other
  exposures at the same wavelength do not have them.  Where there is only one
  exposure, their edges must be steeper than those of any blend of lines.
* Residuals of sky lines, only where the sky lines are bright compared to the
  target.
* Residuals of the telluric correction, only where the atmosphere absorbs.

In the last two, only strong residuals are replaced, by a smooth curve through the
reliable pixels around them.  A real narrow line at such a wavelength is removed too,
so the changed ranges are listed and plotted.

The user can leave out changes, and add others at wavelengths that are typed or
clicked in the plot (Edits and edit_plot).

Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""

import re

import numpy as np
from scipy.linalg import solveh_banded
from scipy.ndimage import (binary_closing, binary_dilation, binary_erosion,
                           gaussian_filter1d, label, maximum_filter1d,
                           median_filter, minimum_filter1d, percentile_filter)

from skywave import finish_plot

FWHM = 2.3548            # of a Gaussian, in units of its sigma
SPIKE = 6.0              # a spike is this many times the noise,
MIN_SPIKE = 0.015        # at least this fraction of the flux,
BETTER = 0.5             # and leaves this fraction of a line's residuals
NARROW = 0.65            # a feature this much sharper than a sky line is not real
SHARPEST = 0.8           # a target's lines can be this much sharper (good seeing)
# A wider spike or dip is in one exposure only. There it is
ONE_EXPOSURE = 8.0       # this many times the noise of the comparison,
MIN_ONE_EXPOSURE = 0.05  # at least this fraction of the flux,
OTHERS = 0.3             # and more than this fraction of it is in no other exposure
# With one exposure, this fraction of it does not fit any blend of lines,
UNLIKE_LINES = 0.2
STEEP = 8.0              # and that is this many times what is usual around it
WIDEST_SPIKE = 2.5       # both are at most this many line widths wide
RESIDUAL = 5.0           # a residual is at its worst this many times the noise,
MIN_RESIDUAL = 0.05      # and at least this fraction of the flux
EDGE = 2.0               # and ends where it is this many times the noise
SKY_ERROR = 0.05         # expected error of the sky lines that were subtracted
TELLURIC_ERROR = 0.3     # and of the telluric absorption that was divided out
# Water absorption that the telluric correction does not cover, and its depth
WATER = ((8212.0, 8245.0, 0.1),)
SCALE = 65.0             # the smooth curve follows features wider than this (A)

# A spike or dip that the user points at
NEAR = 1.5               # is at most this many line widths away,
WIDEST = 2.5             # ends within this many line widths from its peak,
CLEAR = 3.0              # and is at least this many times the noise

# What was replaced, with the colour in the plot
KINDS = {1: ('spike', '#c62828'), 2: ('sky line', '#f47230'),
         3: ('telluric', '#257de0'), 4: ('added', '#8e3bbf')}
ADDED = 4


def line_strength(sky, target):
    """Brightness of the sky lines, without the sky continuum, over the target."""
    continuum = gaussian_filter1d(percentile_filter(sky, 15, size=121), 30)
    return np.clip(sky - continuum, 0, None) / np.maximum(
        median_filter(target, 51), 1.0)


def find_spikes(flux, width):
    """Pixels in features that are too narrow to be real.

    width is the FWHM of a line in pixels.  A target can be sharper than the sky
    lines if the seeing is better than the slit, so SHARPEST is tried too.
    """
    flux, bad = flux.copy(), np.zeros(len(flux), dtype=bool)
    half = int(np.ceil(1.4 * width))
    x = np.arange(-half, half + 1)
    base = np.vander(x / half, 3)

    def line(fraction, centre=0.0):
        """A line with this fraction of the normal width."""
        return np.exp(-0.5 * ((x - centre) * FWHM / width / fraction) ** 2)

    # Shapes of a spike, with the pixels that each covers
    sizes = range(1, max(int(NARROW * width), 1) + 1)
    spikes = [(((x >= -((n - 1) // 2)) & (x <= n // 2)).astype(float), n)
              for n in sizes]
    spikes += [(line(fraction), int(1.7 * fraction * width) | 1)
               for fraction in (0.5 * NARROW, 0.75 * NARROW, NARROW)]
    # and of a real line. The second term lets it shift a little
    lines = [np.column_stack([line(fraction, centre),
                              line(fraction, centre) * (x - centre)])
             for fraction in (SHARPEST, 1.0) for centre in (0.0, 0.5)]

    def left(windows, *terms):
        """Sum of the squared residuals of a fit in every window."""
        q = np.linalg.qr(np.column_stack((base,) + terms))[0]
        return ((windows - (windows @ q) @ q.T) ** 2).sum(axis=1)

    for _ in range(5):                   # a big spike can hide a smaller one
        windows = np.lib.stride_tricks.sliding_window_view(
            np.pad(flux, half, mode='edge'), len(x))
        with_spike = np.array([left(windows, shape) for shape, _ in spikes])
        height = np.array([windows @ np.linalg.pinv(np.column_stack(
            [base, shape]))[-1] for shape, _ in spikes])
        which, every = with_spike.argmin(axis=0), np.arange(len(flux))
        with_spike, height = with_spike[which, every], height[which, every]
        with_line = np.min([left(windows, shape) for shape in lines], axis=0)
        rough = np.abs(flux - median_filter(flux, len(x)))
        noise = 1.4826 * median_filter(rough, 201)
        found = np.where(
            (np.abs(height) > np.maximum(SPIKE * noise, MIN_SPIKE * np.abs(
                median_filter(flux, 51)))) & (with_spike < BETTER * with_line))[0]
        new = np.zeros(len(flux), dtype=bool)
        for i in found[np.argsort(with_spike[found] / height[found] ** 2)]:
            size = spikes[which[i]][1]
            around = slice(max(i - (size - 1) // 2 - 1, 0), i + size // 2 + 2)
            if not new[around].any():
                new[around] = True
        if not new.any():
            break
        bad |= new
        flux = np.interp(every, every[~bad], flux[~bad])
    return bad


def _windows(flux, half):
    """The flux in a window around every pixel."""
    return np.lib.stride_tricks.sliding_window_view(
        np.pad(flux, half, mode='edge'), 2 * half + 1)


def _heights(flux, width):
    """Height of a spike or dip at every pixel, as a fraction of the flux.

    One row for each of a few widths, up to that of a line (width, in pixels).
    """
    half = int(np.ceil(2 * width))
    x = np.arange(-half, half + 1)
    base, windows = np.vander(x / half, 3), _windows(flux, half)
    shapes = [np.exp(-0.5 * (x * FWHM / width / fraction) ** 2)
              for fraction in (0.4, 0.7, 1.0)]
    height = np.array([windows @ np.linalg.pinv(np.column_stack([base, shape]))[-1]
                       for shape in shapes])
    return height / np.maximum(np.abs(median_filter(flux, 51)), 1e-99)


def _usual(values):
    """The usual size of values, around every pixel."""
    return np.maximum(1.4826 * median_filter(np.abs(values), 201), 1e-4)


def _whole(exposure, width):
    """Where a line would be entirely in an exposure, and not cut off by its end."""
    size = 2 * int(np.ceil(width)) + 1
    return binary_erosion(np.isfinite(exposure), np.ones(size))


def _in_one_exposure(flux, exposures, width):
    """How clearly each pixel is in a spike that only one exposure has, or 0.

    A real line is in every exposure.  The exposures are nan where they have no data.
    """
    found, seen = np.zeros(len(flux)), []
    for exposure in exposures:
        there = np.isfinite(exposure)
        if there.sum() > 60:
            heights = _heights(np.interp(np.arange(len(flux)), np.where(there)[0],
                                         exposure[there]), width)
            seen.append((heights, np.array([_usual(row) for row in heights]),
                         _whole(exposure, width)))
    combined = _heights(flux, width)
    for i, (height, noise, there) in enumerate(seen):
        sign = np.sign(height)
        compared, ratio = np.zeros(len(flux), dtype=bool), np.full(height.shape, np.inf)
        for j, (other, its_noise, also) in enumerate(seen):
            if j == i:
                continue
            compared |= also
            # The same, here or in the next pixel
            same = maximum_filter1d(other * sign, 3, axis=1)
            here = np.where(same < OTHERS * np.abs(height),
                            np.abs(height) / np.hypot(noise, its_noise), 0)
            ratio = np.where(also, np.minimum(ratio, here), ratio)
        # It must also be left in the combined spectrum
        good = (there & compared & (ratio > ONE_EXPOSURE) &
                (np.abs(height) > MIN_ONE_EXPOSURE) & (combined * sign > MIN_SPIKE))
        found = np.maximum(found, np.where(good, ratio, 0).max(axis=0))
    return found


def _too_steep(flux, width):
    """How clearly each pixel is near something that no blend of lines can be, or 0."""
    half = int(np.ceil(1.6 * width))
    x = np.arange(-half, half + 1)
    base, windows = np.vander(x / half, 3), _windows(flux, half)
    centres = np.arange(-half - width, half + width + 0.1, 0.35 * width)
    lines = np.exp(-0.5 * ((x[:, None] - centres) * FWHM / width / SHARPEST) ** 2)
    blends, size, _ = np.linalg.svd(np.column_stack([base, lines]),
                                    full_matrices=False)

    def left(terms):
        """Scatter around the best combination of the terms."""
        rest = windows - (windows @ terms) @ terms.T
        return np.sqrt((rest ** 2).sum(axis=1) / (len(x) - terms.shape[1]))

    unlike = left(blends[:, size > 0.005 * size[0]])
    clear = unlike / np.maximum(median_filter(unlike, 301), 1e-99)
    return np.where((clear > STEEP) & (
        unlike > UNLIKE_LINES * left(np.linalg.qr(base)[0])), clear, 0)


def find_wide_spikes(wave, flux, exposures, width, allowed):
    """Spikes and dips about as wide as a line, that cannot be real.

    exposures are the spectra that were combined, on the wavelengths wave, and nan where
    they have no data.  width is the FWHM of a line (A), and allowed says in which
    pixels to look.  Returns a list with the pixels of each.
    """
    if not len(exposures):
        return []
    flux, exposures = flux.copy(), [exposure.copy() for exposure in exposures]
    size = width / (wave[1] - wave[0])
    whole = [_whole(exposure, size) for exposure in exposures]
    single = np.sum(whole, axis=0) == 1
    allowed, every, spikes = allowed.copy(), np.arange(len(flux)), []
    for _ in range(50):                  # the clearest first: it disturbs those near it
        clear = _in_one_exposure(flux, exposures, size) * allowed
        if not clear.any():
            # In the exposure itself: where another one ends, the combined spectrum can
            # have a step
            clear = np.zeros(len(flux))
            for exposure, inside in zip(exposures, whole):
                there = np.isfinite(exposure)
                if there.sum() > 60:
                    clear[there] = np.maximum(clear[there], _too_steep(
                        exposure[there], size) * (allowed & single & inside)[there])
            if not clear.any():
                break
            # That is the same all around the feature, so take its middle
            near = np.abs(every - clear.argmax()) <= 1.6 * size + 1
            place = int(np.median(np.where(near & (clear > 0))[0]))
        else:
            place = clear.argmax()
        pixels = find_feature(wave, flux, wave[place], width)
        if pixels is None or len(pixels) > WIDEST_SPIKE * size + 2 or \
                not allowed[pixels].all():
            allowed[max(place - int(size), 0):place + int(size) + 1] = False
            continue
        spikes.append(pixels)
        allowed[pixels] = False
        bad = np.isin(every, pixels)
        for spectrum in [flux] + exposures:
            here = bad & np.isfinite(spectrum)
            good = ~bad & np.isfinite(spectrum)
            if here.any() and good.any():
                spectrum[here] = np.interp(every[here], every[good], spectrum[good])
    return spikes


def smooth(flux, weight, scale):
    """Smooth curve that keeps features wider than scale (pixels).

    It minimises the weighted squared residuals plus the squared third
    differences, so it bridges pixels with little weight.
    """
    n, third = len(flux), np.array([-1.0, 3.0, -3.0, 1.0])
    stiffness = (2 * np.sin(np.pi / scale)) ** -6
    matrix = np.zeros((4, n))
    for i in range(4):
        for j in range(i, 4):
            matrix[3 - (j - i), j:n - 3 + j] += stiffness * third[i] * third[j]
    matrix[3] += weight
    return solveh_banded(matrix, weight * flux)


def _noise(flux, reliable):
    """Local scatter of the reliable pixels."""
    rough = np.abs(flux - median_filter(flux, 19))
    index = np.where(reliable)[0]
    centres = np.arange(0, len(flux), 50)
    values = [1.4826 * np.median(rough[index[np.argsort(np.abs(index - c))[:200]]])
              for c in centres]
    return np.interp(np.arange(len(flux)), centres, values)


def clean(wave, flux, lines, transmission, width, exposures=()):
    """Clean a spectrum.

    lines is the strength of the sky lines (from line_strength), transmission is
    the telluric correction that was used, and width is the FWHM of a line (A).
    exposures are the spectra that were combined, on the same wavelengths, and nan where
    they have no data.
    Returns the cleaned flux and what was done to each pixel (0 or a key of KINDS).
    """
    step = wave[1] - wave[0]
    pixels = np.arange(len(flux))
    line, width = width, width / step
    done = np.zeros(len(flux), dtype=int)
    done[find_spikes(flux, width)] = 1
    cleaned = np.interp(pixels, pixels[done == 0], flux[done == 0])

    level = np.abs(median_filter(cleaned, 51))
    # The correction can be shifted a little, so include the band's edges
    absorbed = 1 - minimum_filter1d(transmission, 2 * int(width) + 1)
    for first, last, depth in WATER:
        inside = (wave > first) & (wave < last)
        absorbed[inside] = np.maximum(absorbed[inside], depth)
    weak = lines <= np.maximum(percentile_filter(lines, 30, size=301), 0.02)
    reliable = weak & (absorbed < 0.01)
    if reliable.sum() < 200:
        reliable = weak
    noise = np.maximum(_noise(cleaned, reliable), 0.002 * level)
    sky = SKY_ERROR * lines * level
    telluric = TELLURIC_ERROR * absorbed * level
    error = np.sqrt(noise ** 2 + sky ** 2 + telluric ** 2)
    zone = np.hypot(sky, telluric) > noise
    # Exposures also differ in how well the sky and the atmosphere were removed
    for spike in find_wide_spikes(wave, cleaned, exposures, line,
                                  np.hypot(sky, telluric) < MIN_SPIKE * level):
        done[spike] = 1
        cleaned[spike] = bridge(cleaned, spike, done > 0)

    robust = np.ones(len(flux))
    for _ in range(8):
        weight = robust * (np.median(noise) / error) ** 2
        curve = smooth(cleaned, weight, SCALE / step)
        robust = 1 / (1 + ((cleaned - curve) / error / 3) ** 2)
    # Start from the strong residuals and extend them to where they end
    away = np.abs(cleaned - curve)
    strong = zone & (away > np.maximum(RESIDUAL * noise, MIN_RESIDUAL * level))
    edge = zone & (away > EDGE * noise)
    edge = binary_closing(np.pad(edge, 20), np.ones(int(width) + 1))[20:-20]
    off = binary_dilation(strong, mask=edge | strong, iterations=-1)
    off = binary_dilation(off, iterations=2)
    if off.all() or not off.any():
        return cleaned, done
    # Shift the curve to meet the pixels on both sides, so there are no steps
    good = np.where(~off)[0]
    rest = median_filter((cleaned - curve)[good], 3)
    cleaned[off] = (curve + np.interp(pixels, good, rest))[off]
    parts, count = label(off)
    for part in range(1, count + 1):
        here = parts == part
        done[here] = 2 if sky[here].sum() > telluric[here].sum() else 3
    return cleaned, done


def changes(done):
    """What was replaced, as a list of (pixels, kind)."""
    edges = np.where(np.diff(done) != 0)[0] + 1
    return [(part, KINDS[done[part[0]]][0])
            for part in np.split(np.arange(len(done)), edges) if done[part[0]]]


def read_places(text):
    """Turn "5461, 6340-6352" into [(5461, None), (6340, 6352)].

    Raises ValueError if it cannot be read.
    """
    places = []
    text = re.sub(r'\s*-\s*', '-', text.strip(' ,'))
    for word in re.split(r'[\s,]+', text) if text else []:
        match = re.fullmatch(r'(\d+\.?\d*)(?:-(\d+\.?\d*))?', word)
        if match is None:
            raise ValueError('"%s" is not a wavelength or a range' % word)
        first, last = float(match.group(1)), match.group(2)
        if last is not None:
            first, last = sorted((first, float(last)))
        places.append((first, last))
    return places


def find_feature(wave, flux, place, width):
    """The pixels of the spike or dip closest to the wavelength place, or None.

    width is the FWHM of a line (A).
    """
    width = max(width / (wave[1] - wave[0]), 1.0)
    here = np.argmin(np.abs(wave - place))
    first = max(here - int(8 * width), 0)
    around = np.arange(first, min(here + int(8 * width) + 1, len(flux)))
    x = (around - here) / (8 * width)
    # The spectrum without the feature: a curve that ignores what is far from it
    good = np.ones(len(x), dtype=bool)
    for _ in range(10):
        curve = np.polyval(np.polyfit(x[good], flux[around][good], 3), x)
        away = flux[around] - curve
        noise = 1.4826 * np.median(np.abs(away[good]))
        good = np.abs(away) <= max(2.5 * noise, 1e-9 * np.abs(curve).max())
        if good.sum() < len(x) / 2:
            good = np.abs(away) <= np.median(np.abs(away))
    near = np.abs(around - here) <= max(NEAR * width, 2)
    peak = np.argmax(np.where(near, np.abs(away), -1))
    if np.abs(away[peak]) <= CLEAR * noise:
        return None
    # It ends where the spectrum is back at the curve
    inside = away * np.sign(away[peak]) > max(noise, 0.05 * abs(away[peak]))
    low = high = peak
    while low > 0 and inside[low - 1] and peak - low < WIDEST * width:
        low -= 1
    while high < len(x) - 1 and inside[high + 1] and high - peak < WIDEST * width:
        high += 1
    return around[max(low - 1, 0):high + 2]


def bridge(flux, pixels, avoid):
    """A smooth curve for these pixels, from the ones on both sides.

    avoid says which pixels cannot be trusted.
    """
    size = min(max(len(pixels), 12), 30)
    first, last = pixels[0], pixels[-1]
    usable = ~avoid
    usable[pixels] = False
    left = np.where(usable[:first])[0][-size:]
    right = last + 1 + np.where(usable[last + 1:])[0][:size]
    sides = np.concatenate([left, right])
    if len(sides) == 0:
        return flux[pixels]
    # At the end of the spectrum there is one side only
    order = min(2 if min(len(left), len(right)) >= 3 else 1, len(sides) - 1)
    middle, scale = (first + last) / 2, len(pixels) / 2 + size
    fit = np.polyfit((sides - middle) / scale, flux[sides], order)
    curve = np.polyval(fit, (pixels - middle) / scale)
    # Meet the closest pixels on both sides, so there are no steps
    ends = [(np.mean(side), np.median(
        flux[side] - np.polyval(fit, (side - middle) / scale)))
        for side in (left[-5:], right[:5]) if len(side)]
    return curve + np.interp(pixels, *np.transpose(ends))


class Edits:
    """The proposed changes to a spectrum, and what the user makes of them.

    Each change keeps its number, also if others are added or left out.
    """

    def __init__(self, wave, flux, cleaned, done, width):
        """cleaned and done are what clean returned, for lines of this width (A)."""
        self.wave, self.flux, self.width = wave, flux, width
        self.proposed = cleaned
        self.items = [(pixels, done[pixels[0]]) for pixels, _ in changes(done)]
        self.left_out = set()

    def state(self):
        """What the user can change, as a short list to send to another process."""
        return ([(int(pixels[0]), int(pixels[-1]), int(kind))
                 for pixels, kind in self.items], sorted(self.left_out))

    def restore(self, state):
        """Take over a state."""
        self.items = [(np.arange(first, last + 1), kind)
                      for first, last, kind in state[0]]
        self.left_out = set(state[1])

    def numbers(self):
        """The numbers of the changes that will be made."""
        return [n for n in range(1, len(self.items) + 1) if n not in self.left_out]

    def text(self, number):
        """Describe a change."""
        pixels, kind = self.items[number - 1]
        return '%.0f-%.0f A  %s' % (self.wave[pixels[0]], self.wave[pixels[-1]],
                                    KINDS[kind][0])

    def result(self):
        """The spectrum with the changes, and what was done to each pixel."""
        cleaned, done = self.flux.copy(), np.zeros(len(self.flux), dtype=int)
        chosen = [self.items[n - 1] for n in self.numbers()]
        for pixels, kind in chosen:
            if kind != ADDED:
                cleaned[pixels], done[pixels] = self.proposed[pixels], kind
        added = [pixels for pixels, kind in chosen if kind == ADDED]
        for pixels in added:
            done[pixels] = ADDED
        for pixels in added:
            cleaned[pixels] = bridge(cleaned, pixels, done == ADDED)
        return cleaned, done

    def toggle(self, number):
        """Leave out a change, or put it back."""
        self.left_out ^= {number}

    def at(self, place, margin):
        """The number of the change that is closest to this wavelength, or None if
        there is none within margin (A). Of two that overlap, it is the last."""
        found = [(max(self.wave[pixels[0]] - place, place - self.wave[pixels[-1]],
                      0), -number)
                 for number, (pixels, _) in enumerate(self.items, 1)]
        distance, number = min(found, default=(np.inf, 0))
        return -number if distance <= margin else None

    def add(self, first, last=None):
        """Add the range first-last, or the spike or dip near first.

        Returns the number of the change, or None if there is nothing there.
        """
        if last is None:
            # What is changed already is not found again
            cleaned = self.result()[0]
            if not self.wave[0] <= first <= self.wave[-1]:
                return None
            pixels = find_feature(self.wave, cleaned, first, self.width)
        else:
            pixels = np.where((self.wave >= first) & (self.wave <= last))[0]
        if pixels is None or len(pixels) == 0 or len(pixels) > len(self.wave) / 2:
            return None
        self.items.append((pixels, ADDED))
        return len(self.items)


INK, GREY = '#191919', '#666666'


class Panels:
    """The plot of the spectrum before and after, in four panels."""

    def __init__(self, title, edits, height):
        """Make the panels. The numbers are those of the changes."""
        import matplotlib.pyplot as plt
        self.edits, self.drawn, self.places = edits, [], {}
        self.figure, self.axes = plt.subplots(
            4, 1, figsize=(13, height), layout='constrained')
        wave, (cleaned, _) = edits.wave, edits.result()
        borders = np.linspace(wave[0], wave[-1], len(self.axes) + 1)
        borders[-1] += 1
        for axis, first, last in zip(self.axes, borders, borders[1:]):
            part = cleaned[(wave >= first) & (wave < last)]
            low, high = np.min(part), np.max(part)
            axis.set_ylim(low - 0.15 * (high - low), high + 0.25 * (high - low))
            axis.set_xlim(first, last)
            axis.spines[['top', 'right']].set_visible(False)
            axis.tick_params(colors=GREY)
            for name, colour in KINDS.values():
                axis.plot([], [], color=colour, lw=1.2, label=name + ' (before)')
            axis.plot([], [], color=INK, lw=0.9, label='cleaned')
        self.axes[0].set_title(title, loc='left', color=INK)
        self.axes[0].legend(frameon=False, ncols=5, loc='upper right')
        self.axes[-1].set_xlabel('wavelength (A, in air)')
        self.figure.supylabel('flux')
        self.draw()

    def draw(self):
        """Draw the spectrum with the changes as they are now."""
        while self.drawn:
            self.drawn.pop().remove()
        self.places = {}                     # where each number is
        wave, flux = self.edits.wave, self.edits.flux
        cleaned, done = self.edits.result()
        for axis in self.axes:
            for kind, (_, colour) in KINDS.items():
                changed = binary_dilation(done == kind)
                self.drawn += axis.plot(
                    wave, np.where(changed, flux, np.nan), color=colour, lw=1.2,
                    scalex=False, scaley=False)
            self.drawn += axis.plot(wave, cleaned, color=INK, lw=0.9,
                                    scalex=False, scaley=False)
            (first, last), (bottom, top) = axis.get_xlim(), axis.get_ylim()
            for number, (pixels, _) in enumerate(self.edits.items, 1):
                middle = wave[pixels].mean()
                if first <= middle < last:
                    out = number in self.edits.left_out
                    height = max(flux[pixels].max(), cleaned[pixels].max())
                    place = middle, np.clip(height, bottom,
                                            top - 0.12 * (top - bottom))
                    self.places[number] = axis, place
                    self.drawn.append(axis.annotate(
                        '(%d)' % number if out else str(number), place, (0, 4),
                        textcoords='offset points', ha='center', fontsize=9,
                        color='#b0b0b0' if out else GREY))


def plot(filename, title, edits):
    """Save the plot of the spectrum before and after."""
    import matplotlib
    matplotlib.use('Agg')
    finish_plot(Panels(title, edits, 13).figure, filename)


HINT = ('Drag across a spike or dip to replace it. Click on one to find its ends by '
        'itself, or on a change to leave it out.\n'
        'Zoom: + and -, or the magnifying glass.  Move: arrow keys.  Whole '
        'spectrum: r.')
# What a click on a change does: words, colour, and what is drawn over its number
LEAVE_OUT = 'leave out', '#c62828', 'x'
PUT_BACK = 'put back', '#1b7f3b', 'o'
CLOSEST = 30.0           # zoom in to this range at most (A)


def zoomed(limits, centre, factor, whole, home):
    """New limits of a panel that is zoomed by factor around the wavelength centre.

    whole are the limits of the spectrum.  Zooming out ends at home, the limits
    that the panel had at first.
    """
    first, last = limits
    size = max((last - first) / factor, CLOSEST)
    if size >= home[1] - home[0]:
        return home
    first = centre - (centre - first) * size / (last - first)
    first = np.clip(first, whole[0], whole[1] - size)
    return first, first + size


def edit_plot(connection, title, edits):
    """Show the plot in a window, in which the user can edit the changes.

    A drag adds a range, and a click the spike or dip that is there.  A click on a
    change leaves it out, or puts it back.  Clicks for the zoom and pan tools of the
    window are not used.  The wavelength is shown at the cursor, or at a change what a
    click does: its number is crossed out or circled.  With a tool on, neither is shown.
    Every new state is
    sent through connection, from which the states of the other process are read too.
    """
    import matplotlib.pyplot as plt
    from matplotlib.transforms import offset_copy
    for name in plt.rcParams:
        if name.startswith('keymap.') and name != 'keymap.quit':
            plt.rcParams[name] = []          # these keys have another use here
    panels = Panels(title, edits, 9)
    panels.axes[-1].set_xlabel('wavelength (A, in air)\n' + HINT)
    canvas, start, shown = panels.figure.canvas, [], {}
    home = {axis: (axis.get_xlim(), axis.get_ylim()) for axis in panels.axes}
    whole = edits.wave[0], edits.wave[-1]
    # Placing the panels takes most of the time of drawing, and is only needed once
    canvas.draw()
    panels.figure.set_layout_engine('none')
    # What follows the cursor is drawn over a copy of the plot, which is quick
    lines = {axis: axis.axvline(home[axis][0][0], color=GREY, lw=0.7, animated=True)
             for axis in panels.axes}
    bands = {axis: axis.axvspan(*home[axis][0], alpha=0.2, color=KINDS[ADDED][1],
                                lw=0, animated=True) for axis in panels.axes}
    labels = {axis: axis.text(0, 0.03, '', transform=axis.get_xaxis_transform(),
                              color=INK, fontsize=12, animated=True, bbox={
                                  'facecolor': 'white', 'edgecolor': 'none',
                                  'alpha': 0.8, 'pad': 2}) for axis in panels.axes}

    marks = {axis: axis.plot([], [], ls='', ms=17, mew=2.5, mfc='none', animated=True,
                             scalex=False, scaley=False, transform=offset_copy(
                                 axis.transData, panels.figure, 0, 8, 'points'))[0]
             for axis in panels.axes}

    def using_tool():
        """Is the zoom or pan tool of the window on?"""
        return canvas.toolbar is not None and bool(canvas.toolbar.mode)

    def change_at(axis, place):
        """The number of the change that a click here is for, or None."""
        # A change can be narrow, so a few pixels from it counts too
        low, high = axis.get_xlim()
        return edits.at(place, 6 * (high - low) / axis.bbox.width)

    def overlay():
        """Draw what belongs to the cursor."""
        event = shown.get('event')
        axis = event.inaxes if event else None
        # Nothing with a tool, so that it is clear that a drag will zoom
        shown['over'] = axis in lines and not using_tool() and not (
            start and axis is not start[0])
        if not shown['over']:
            return
        # (the panel can have moved under the cursor)
        place = axis.transData.inverted().transform((event.x, event.y))[0]
        text, band, colour = '%.1f A' % place, None, KINDS[ADDED][1]
        number = None if start else change_at(axis, place)
        if start and abs(event.x - start[2]) > 4:
            band = sorted((start[1], place))
            text = '%.1f-%.1f A' % tuple(band)
        elif number is not None:
            words, colour, marker = \
                PUT_BACK if number in edits.left_out else LEAVE_OUT
            text = 'click to %s %d' % (words, number)
            pixels = edits.items[number - 1][0]
            step = edits.wave[1] - edits.wave[0]
            band = edits.wave[pixels[0]] - step, edits.wave[pixels[-1]] + step
            if number in panels.places:
                where, (x, y) = panels.places[number]
                marks[where].set_data([x], [y])
                marks[where].set_marker(marker)
                marks[where].set_markeredgecolor(colour)
                where.draw_artist(marks[where])
        if band is not None:
            bands[axis].set_x(band[0])
            bands[axis].set_width(band[1] - band[0])
            bands[axis].set_color(colour)
            axis.draw_artist(bands[axis])
        if number is None:
            lines[axis].set_xdata([place] * 2)
            axis.draw_artist(lines[axis])
        labels[axis].set_text(' %s ' % text)
        labels[axis].set_color(INK if number is None else colour)
        labels[axis].set_x(place)
        labels[axis].set_ha('right' if place > np.mean(axis.get_xlim()) else 'left')
        axis.draw_artist(labels[axis])

    def drawn(_):
        """The plot was drawn: keep a copy, and add what belongs to the cursor."""
        shown['plot'] = canvas.copy_from_bbox(panels.figure.bbox)
        overlay()

    def follow(event):
        """The cursor moved."""
        shown['event'] = event
        if 'plot' in shown and (shown.get('over') or not using_tool()):
            canvas.restore_region(shown['plot'])
            overlay()
            canvas.blit(panels.figure.bbox)

    def pressed(event):
        """The start of a click or a drag."""
        if event.button == 1 and event.inaxes is not None and not using_tool():
            start[:] = [event.inaxes, event.xdata, event.x]

    def released(event):
        """The end of a click or a drag."""
        if not start or event.button != 1:
            panels.draw()                    # a tool may have zoomed: move the numbers
            canvas.draw_idle()
            return
        axis, first, x = start
        start.clear()
        if abs(event.x - x) > 4:
            last = event.xdata if event.inaxes is axis else \
                axis.transData.inverted().transform((event.x, event.y))[0]
            # Not beyond the panel
            first, last = np.clip(sorted((first, last)), *axis.get_xlim())
            found = edits.add(first, last)
        else:
            found = change_at(axis, first)
            if found is not None:
                edits.toggle(found)
            else:
                found = edits.add(first)
        for each in panels.axes:
            each.set_title('', loc='right')
        if found is None:
            axis.set_title('No clear spike or dip at %.0f A. Drag across it to '
                           'replace a range.' % first, loc='right', color=GREY,
                           fontsize=9)
        else:
            connection.send(edits.state())
        panels.draw()
        canvas.draw_idle()

    def show(axis, limits):
        """Show another part of the spectrum in a panel."""
        axis.set_xlim(limits)
        if tuple(limits) == home[axis][0]:
            axis.set_ylim(home[axis][1])
        else:
            part = (edits.wave >= limits[0]) & (edits.wave <= limits[1])
            flux = np.concatenate([edits.flux[part], edits.result()[0][part]])
            low, high = flux.min(), flux.max()
            margin = 0.15 * (high - low) or 0.1 * abs(high) or 1.0
            axis.set_ylim(low - margin, high + 1.5 * margin)
        panels.draw()
        canvas.draw_idle()

    def typed(event):
        """Zoom or move with the keyboard, in the panel with the cursor."""
        axis, key = event.inaxes, event.key
        if key == 'r':
            for each in panels.axes:
                show(each, home[each][0])
        elif axis is not None and key in ('+', '=', '-'):
            show(axis, zoomed(axis.get_xlim(), event.xdata,
                              1 / 1.5 if key == '-' else 1.5, whole, home[axis][0]))
        elif axis is not None and key in ('left', 'right'):
            first, last = axis.get_xlim()
            size = last - first
            first = np.clip(first + (0.25 if key == 'right' else -0.25) * size,
                            whole[0], whole[1] - size)
            show(axis, (first, first + size))

    def update():
        """Take over what was typed in the terminal."""
        try:
            while connection.poll():
                edits.restore(connection.recv())
                panels.draw()
                canvas.draw_idle()
        except (EOFError, OSError):
            timer.stop()

    for name, function in (
            ('draw_event', drawn), ('button_press_event', pressed),
            ('motion_notify_event', follow), ('button_release_event', released),
            ('key_press_event', typed)):
        canvas.mpl_connect(name, function)
    timer = canvas.new_timer(interval=200)
    timer.add_callback(update)
    timer.start()
    canvas.draw_idle()
    plt.show()
