# Tutorial

This reduces four nights with `rusalt_claude`, from what SALT sends to a finished spectrum.
They are the cases you will usually meet:

1. [A night with a target and a standard star](#1-a-target-and-its-standard-star)
2. [A night with only a target](#2-a-night-with-only-a-target)
3. [A standard star observed on its own](#3-a-standard-star-observed-on-its-own)
4. [A quicklook during the night](#4-a-quicklook-during-the-night)

Do the first one in full, because the others only explain what is different. The data are
not included, so use your own archives and change the names. The [README](README.md) has the
details of every [stage](README.md#stages), [option](README.md#options) and [output
file](README.md#output-files).

> **Check that you extract the right object, in every frame.** There is usually a bright star on
> the slit too, put there on purpose to align it. The program first picks the object
> nearest row 500, where the target usually is, but that can be wrong:
> [how to choose another object](#is-it-the-right-object).

## Before you start

[Install the pipeline](README.md#install), and make one folder for all your SALT data.

SALT delivers the data of each night as one `.tar.bz2` file, such as
`2026-1-MLT-004.20261109.tar.bz2`: the number of your proposal and the date. This tutorial calls it
the archive. Download it and put it in your folder. You do not need to unpack it, because the
pipeline does that. Then make a folder for each night, named by its date:

```
salt/
    2026-1-MLT-004.20261103.tar.bz2      delivered by SALT
    2026-1-MLT-004.20261109.tar.bz2
    20261103/                            you make these, one for each night
    20261109/
    20261207/
    20261221/
    standards/                           made by the pipeline, shared by all nights
```

Always start the pipeline in the folder of the night. In every new terminal, first run:

```
conda activate rusalt_claude
```

## 1. A target and its standard star

On 20261109, SALT observed the supernova SN2026ahvu and the standard star LTT7987, each at the
same four grating angles.

```
cd salt
mkdir 20261109
cd 20261109
rusalt_claude.py ../2026-1-MLT-004.20261109.tar.bz2
```

```
Objects found:
  1. LTT7987, 4 frames (standard star)
  2. SN2026ahvu, 4 frames
Which ones do you want to reduce? Numbers separated by commas, or Return
  for all:
```

Press Return. The standard star comes first and takes about a minute, without questions. Its
result is saved in `standards/20261109.900`, for this night and others. The `standards` folder is
next to the folder of the night. (`.900` is the grating, PG0900.)

Then the supernova starts, and there are questions. **Return always accepts the suggestion**,
which is in brackets.

### Did SALT's cosmic ray cleaning damage the target?

You are only asked this if it did, which mostly happens to bright targets:

```
  WARNING: SALT's cosmic ray cleaning has cut into the target (row 506).
    It lost more than 5% of its flux at 3.9% of wavelengths (0.2% on the
    sky), mostly at:
    ...
    7066-7162 A: up to 26%
  Use the original frame, cleaned by our own lax stage, or keep SALT's?
    original, salt [original]:
```

![Spectrum before and after SALT's cosmic ray cleaning](tutorial/cosmics.png)

The narrow dips in orange are not in the original frame, in blue, so they are false. Press
Return to use the original. With `--noninteractive`, that is done without asking.

### Which wavelengths?

The archive has SALT's wavelengths. The pipeline also works them out from the same arcs by
itself, and compares the two. There is one question for each grating angle:

```
  rms from the true wavelengths (A)        SALT's        ours
    arc lines, middle of the slit         0.51        0.23
    arc lines, along the slit             1.13        0.10
    sky lines, without their shift        0.90        0.22
  Plot: work/SN2026ahvu/rec/sci13.25rec0061_waves.png
  suggested: ours, because the sky lines fit it better
  Which wavelengths do you want to use? ours, salt [ours]:
```

![SALT's wavelengths and ours, compared with arc lines and sky lines](tutorial/wavelengths.png)

Every point should be at zero. SALT's, in orange, are off at the blue end (top) and towards the ends of the
slit (bottom). Ours, in blue, should be closer to zero in all three plots. Press Return if they
are. The README has [more about this](README.md#salts-wavelengths-or-our-own).

### Are the wavelengths right?

The spectrograph bends a little between a frame and its arc, so small offsets are left. For each
frame, the sky lines are compared with their true wavelengths:

```
  suggested: linear
  keep, shift, linear, quadratic? [linear]:
```

![Offsets of the sky lines and the possible corrections](tutorial/skylines.png)

(This plot is of a frame of example 2, with SALT's wavelengths.) In the lower plot, the suggested line should follow the
black points, and the legend says which rms (in A) each correction leaves. The red crosses are measurements that are ignored. In the grey parts there are no
sky lines to use, so the correction there is a guess. Press Return if it looks reasonable, or
type `keep` if the points are too scattered to trust.

### Extracting the spectrum

Now IRAF's `apall` asks the same questions for each of the four frames. `ds9` shows the frame
at the left, and the plot is at the right:

![ds9 and the plot of apall](tutorial/apall.png)

The plot is a cut along the slit, so each peak is an object. The small bracket at the top of a
peak marks the one that will be extracted. The two lines at the bottom show where the sky is
measured.

| Question or plot | What to do |
| --- | --- |
| `Recenter apertures?`, `Resize apertures?`, `Edit apertures?` | Return, three times, in the terminal |
| The plot above | **Is the bracket on your target?** [Fix it](#is-it-the-right-object) if not. Then type `q` in the plot |
| `Trace apertures?`, `Fit traced positions interactively?`, `Fit curve to aperture 1 interactively?` | Return, three times |
| The trace, shown below | The curve should follow the crosses. Then type `q` |
| `Write apertures to database?`, `Extract aperture spectra?` | Return, twice |

![The trace of a spectrum](tutorial/trace.png)

The trace shows the row of the target along the spectrum. It should change smoothly, by a few
rows at most. If the curve wiggles where there are few crosses, lower the order of the curve:
type `:order 3`, press Return, then `f` to fit again.

- **If a key does nothing**, click in the plot and press it again. This is often needed when
  `ds9` has just opened.
- **After `Trace apertures?`** the questions are at the bottom of the plot window. You can answer them
  there or in the terminal.

### Cleaning

The four frames are calibrated with LTT7987 and combined, without questions. At the end, the
defects that were found are listed and shown, with numbers:

```
Proposed changes to final.fits:
    1. 4133-4139 A  spike
    2. 6859-6956 A  telluric
    ...
    8. 9305-9317 A  sky line
  Make these changes? yes, no, or what to edit [yes]:
```

Check that no real narrow line is among them. In the plot, use the mouse:

- **To remove a spike or dip that was missed, drag across it**, from one side to the other.
- **To leave out a change, click on it.** Click again to put it back.
- **To zoom in**, type `+` with the cursor at the place you want to see, and `-` to zoom out.
  The arrow keys move along the spectrum, and `r` shows all of it again.

![Dragging across a dip, and the result](tutorial/drag.png)

Top: while dragging across a dip. Bottom: the dip is replaced by the black line, and clicking on
it now would undo that.

When you are done, answer `yes` in the terminal. The finished spectrum is in the folder of the
night:

```
SN2026ahvu-SALT-20261109.fits        flux
SN2026ahvu-SALT-20261109_err.fits    uncertainty
SN2026ahvu-SALT-20261109.dat         both, as text
SN2026ahvu-SALT-20261109.png         a plot of both
SN2026ahvu-SALT-20261109.pdf         the same plot
rusalt_claude.log                    everything shown in the terminal
work/                                intermediate files, one folder for each object
```

The plot also has a summary of the observation, and says when and by whom it was reduced, and with
which version of the pipeline. The README says
[what each number means](README.md#the-plot-of-the-finished-spectrum).

![The plot of the finished spectrum](tutorial/spectrum.png)

### Changing your mind

You do not need to start over. To repeat only the cleaning, for example, run this in the folder
of the night:

```
rusalt_claude.py --stages clean
```

```
There is more than one reduction here:
  1. LTT7987-20261109, in work/LTT7987
  2. SN2026ahvu-20261109, in work/SN2026ahvu
Which one? Type its number:
```

`--object SN2026ahvu` answers this in advance. The `+` in `--stages extract+` means `extract`
and everything after it. The README says [when to repeat which stage](README.md#stages).

### Freeing disk space

When you are happy with the spectrum, run `cleanup2d.py` in the folder of the night. It lists the
large 2D frames, and deletes them if you type `yes`. The README says
[what is kept](README.md#freeing-disk-space).

## 2. A night with only a target

On 20261103 there was no standard star. The pipeline then uses a saved one from another night,
so **reduce a standard star first**, as in example 1 or
[example 3](#3-a-standard-star-observed-on-its-own).

```
cd ../20261103
rusalt_claude.py ../2026-1-MLT-004.20261103.tar.bz2
```

There is only one object, so you are not asked which one. The questions are the same as before.
Later, the standard star that was chosen is printed:

```
Using the saved standard star .../standards/20261109.900
```

This is the closest night with the same grating and angles. If there is none, the spectrum is
only extracted, in counts. After you have reduced a standard star, continue with
`rusalt_claude.py --stages fluxcal+`.

### Is it the right object?

The pipeline starts `apall` on the object nearest row 500, because the target is usually near there
with 4-pixel binning along the slit. That goes wrong if the target is somewhere else, if it is too
faint to be found, or if its host galaxy has a peak that is nearer to row 500. The finished spectrum
can then look fine, but it is of the wrong object. So check the first plot of `apall` for every frame:

![The other star is chosen at the left, and the supernova at the right](tutorial/wrong_star.png)

The bracket marks the object that will be extracted: the other star at the left, and the supernova
at the right. Its row is `center`, at the bottom. The finding chart shows what else is on the slit.
The pipeline also prints the rows of the objects that it found, and warns you if the extracted one is
far from row 500.

To choose another object, in that plot:

1. Put the cursor on the wrong peak and type `d` to delete it.
2. Put the cursor right on the peak of your target and type `m` to mark it. If no bracket appears,
   move closer to the peak and type `m` again.
3. Type `z` to fit the width to the peak, and `r` to draw the plot again. The lines for the sky
   should now be on both sides of the target, and not on another object.
4. Type `q`, and continue as usual.

If you notice it later, extract again with `rusalt_claude.py --stages extract+`. `apall` remembers
your earlier choice, so it does not start on the object nearest row 500 again. Do not use `--noninteractive` for the
first extraction if that object is not your target.

If your target is too faint to be traced, for example on top of a bright galaxy, you can
[use the trace of the alignment star](README.md#a-faint-target-trace-the-alignment-star).

### Cleaning a fainter target

There is more to clean here. Cosmic rays that hit the target left several narrow dips, for example at
4230 and 5594 A. The pipeline [repairs those in the frames](README.md#cosmic-rays-on-the-trace), and
lists them when it does, so they are no longer in the spectrum. If it leaves one, `clean` compares
the exposures, and lists what only one of them has as a spike.

The automatic list missed two residuals of sky lines, at 6572 and 6607 A. We dragged across each of
them, and answered `yes`:

![The spectrum and the changes that were made](tutorial/clean.png)

The added ones are purple. To see whether a feature is in every exposure, compare the files of the
single exposures in `work/SN2026ahvu/trm/`.

**Without the mouse**, you can type in the terminal instead: a wavelength (`6607`) for the spike or
dip there, a range (`6602-6612`), or the number of a change to leave it out. For example:

```
  Make these changes? yes, no, or what to edit [yes]: 6566-6577, 6602-6612
```

At the end, a command is printed that adds the same changes again.

You may also see this:

```
WARNING: the telluric bands do not line up (scale 1.0597, shift 0.0 A),
  so the correction is not shifted
```

The telluric correction could not be matched to this target, and was used without a shift. The
residuals it leaves, in blue above, are cleaned. Do not trust narrow features there.

## 3. A standard star observed on its own

SALT also observes standard stars for everyone, in a program of their own. You then get only
the original frames, such as `mbxgpP202612070034.fits`, without wavelengths. Here they are of
EG21, at the same four angles.

Put the frames in a folder for their night. The wavelengths come from a science night with the same
grating, angles and binning. Give SALT's archive of that night with `--wavesol`:

```
cd ..
mkdir 20261207
mv mbxgpP20261207*.fits 20261207/
cd 20261207
rusalt_claude.py --wavesol ../2026-1-MLT-004.20261109.tar.bz2
```

**You do not need to unpack or reduce that archive before**, so you can do your standard stars
first. Only the wavelengths, SALT's other corrections and the list of bad pixels are taken from it.

If you have unpacked it already, as in example 1, you can give that folder instead, with the same
result:

```
rusalt_claude.py --wavesol ../20261109/2026-1-MLT-004.20261109
```

It takes about a minute, and there are no questions. **These messages are normal here:**

| Message | Why |
| --- | --- |
| `this solution is from another night` | You asked for that. The offsets that are printed next should be a few A at most. They were up to about 2 A here. A standard star does not need better, because its fluxes are tabulated every 50 A or so |
| `arc ... was not found` | The arcs are in the archive of the other night. They are not needed |
| `Trace of aperture 1 ... lost at column ...`, then `recovered` | The gaps between the chips |

If a frame is skipped, there was no science frame with the same setting. Give another night
with a second `--wavesol`.

At the end:

```
Saved the standard star in .../standards/20261207.900
```

That is all. There is no finished spectrum of a standard star, but the same folder has a plot of
it, `EG21-SALT-20261207.png` and `.pdf`. It compares the star with its reference: the ratio
at the bottom should be close to 1, except in the telluric bands (the open points). The README says
[what this does and does not test](README.md#the-plot-of-a-standard-star).

![A standard star compared with its reference](tutorial/standard.png)

This is that plot for LTT7987 from [example 1](#1-a-target-and-its-standard-star).

**Using it.** New targets use the saved star from the closest night by themselves. To choose
this one for a target that you already reduced, calibrate that again:

```
cd ../20261103
rusalt_claude.py --stages fluxcal+ --stdfolder ../standards/20261207.900
```

This replaces the finished spectrum, so copy it first if you want to compare. We did: EG21 gave
a flux about 9% lower than LTT7987 did, and nearly the same shape, within about 4% at most
wavelengths. This is a good way to see how far you can trust the calibration.

## 4. A quicklook during the night

The archive comes after SALT has processed the night. Before that, there is a quick
reduction with only original frames, such as `mbxgpP202612210067.fits`, without wavelengths.
On 20261221 there were four of SN2026ahvu, and an arc for each grating angle. **You need the arcs
too**, because the pipeline works out the wavelengths from them.

Put all of them in the folder of the night, and start the pipeline as usual:

```
cd ..
mkdir 20261221
mv mbxgpP20261221*.fits 20261221/
cd 20261221
rusalt_claude.py
```

The wavelengths are worked out without questions. After that it asks the same as in
[example 1](#1-a-target-and-its-standard-star): you set the extraction of each frame in `apall`,
and decide about the sky lines and the cleaning. The flux calibration uses the saved standard star from the closest
night, so [reduce one](#3-a-standard-star-observed-on-its-own) before.

> **In a hurry?** `rusalt_claude.py --noninteractive` asks nothing at all, and takes about a minute.
> It always extracts the object **nearest row 500**, so do not use it if that is
> [not your target](#is-it-the-right-object).

For each arc, you see how well that went:

```
mbxgpP202612210069.fits: working out the wavelengths of this arc
  Ne lamp: 48 lines from 6074 to 8866 A, rms 0.07 A (0.07 pixels)
  first guess from the grating equation, changed by -0.8, -0.0 and -0.5
    A at the blue end, middle and red end
  Plots: work/SN2026ahvu/rec/arc20.00rec0069_lines.png and _slit.png
```

Dozens of lines, an rms below 0.4 pixels and changes of a few A are good. If a solution is doubtful,
a warning says why, and it is repeated at the end.

### Checking the wavelengths

The first plot shows the lines that were identified:

![An arc with its identified lines, and their distance from the fit](tutorial/arc_lines.png)

At the top, most strong lines should have an orange mark and a wavelength. The triangles are lines
that were measured but not used, for example because two of them are blended. At the bottom, the
points should scatter around zero without a trend. In the grey parts there are no lines, so the
wavelengths are less certain there.

The second plot shows the slit, whose image is curved:

![The curvature of the slit, and arc lines before and after the rectification](tutorial/arc_slit.png)

At the right, the lines are curved in the original frame, and should be straight in the rectified
one, on the dotted line. At the left are the curvature with its fit, and what the fit leaves: a
few tenths of an A here.

`rec/sci*_sky.png` shows the same for sky lines in the science frames. The `skylines` stage then
[compares their wavelengths](#are-the-wavelengths-right) with the true ones, as always. Here
they were within 0.7 A, except beyond 9200 A. `linear` is suggested for the two red frames, and
`keep` for the two blue ones, which have too few sky lines. `--noninteractive` does what is
suggested. Add `--skylines keep` to leave the wavelengths as they are.

### The result

![The quicklook spectrum of SN2026ahvu](tutorial/quicklook.png)

This was made with `--noninteractive`, without a single question. The wiggles from 8500 to 9000 A are fringes of the
detector.

**When the archive arrives**, reduce the night again as in [example 1](#1-a-target-and-its-standard-star),
to get SALT's corrections and its cosmic ray cleaning. The finished spectrum has the same name, so start in another folder if you want
to keep the quicklook.

## If something goes wrong

| Problem | What to do |
| --- | --- |
| A key does nothing in the plot | Click in the plot, and press it again |
| The wrong object was extracted | `--stages extract+`, and see [above](#is-it-the-right-object) |
| `No saved standard star ... has the same grating and angle` | Reduce one ([example 3](#3-a-standard-star-observed-on-its-own)), then `--stages fluxcal+` |
| `the wavelengths from arc ... are not reliable` | Look at [its plots](#checking-the-wavelengths). If the wrong lines were identified, check that the lamp in the header (`LAMPID`) is right |
| A quicklook frame `was skipped` | Its arc is missing. Add it, or give an arc from another night with `--wavesol` |
| You do not remember what you answered | It is in `rusalt_claude.log` |
| You want to start over | Delete the folder of the object in `work/`, and start with the archive again |
