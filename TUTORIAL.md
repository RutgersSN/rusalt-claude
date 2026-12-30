# Tutorial

This reduces three nights with `rusalt_claude`, from what SALT sends to a finished spectrum.
They are the three cases you will usually meet:

1. [A night with a target and a standard star](#1-a-target-and-its-standard-star)
2. [A night with only a target](#2-a-night-with-only-a-target)
3. [A standard star observed on its own](#3-a-standard-star-observed-on-its-own)

Do the first one in full, because the other two only explain what is different. The data are
not included, so use your own archives and change the names. The [README](README.md) has the
details of every [stage](README.md#stages), [option](README.md#options) and [output
file](README.md#output-files).

> **Check that you extract the right object, in every frame.** There is usually a bright star on
> the slit too, put there on purpose to align it. The program first picks the brightest object,
> which can be that star. It happens in example 2:
> [how to see it and what to do](#is-it-the-right-object).

## Before you start

[Install the pipeline](README.md#install), and make one folder for all your SALT data. Put the
archives in it, and make a folder in it for each night, named by its date:

```
salt/
    2026-1-MLT-004.20261103.tar.bz2      from SALT
    2026-1-MLT-004.20261109.tar.bz2
    20261103/                            you make these, one for each night
    20261109/
    20261207/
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
Which ones do you want to reduce? Numbers separated by commas, or Return for all:
```

Press Return. The standard star comes first and takes about a minute, without questions. Its
result is saved in `salt/standards/20261109.900`, for this night and others. (`.900` is the
grating, PG0900.)

Then the supernova starts, and there are questions. **Return always accepts the suggestion**,
which is in brackets.

### Did SALT's cosmic ray cleaning damage the target?

You are only asked this if it did, which mostly happens to bright targets:

```
  WARNING: SALT's cosmic ray cleaning has cut into the target (row 506).
  It lost more than 5% of its flux at 3.9% of wavelengths (0.2% on the sky), mostly at:
    ...
    7066-7162 A: up to 26%
  Use the original frame, cleaned by our own lax stage, or keep SALT's? original, salt [original]:
```

![Spectrum before and after SALT's cosmic ray cleaning](tutorial/cosmics.png)

The narrow dips in orange are not in the original frame, in blue, so they are false. Press
Return to use the original.

### Are the wavelengths right?

For each frame, the sky lines are compared with their true wavelengths:

```
  suggested: linear
  keep, shift, linear, quadratic? [linear]:
```

![Offsets of the sky lines and the possible corrections](tutorial/skylines.png)

(This plot is of a frame of example 2.) In the lower plot, the suggested line should follow the
black points. The red crosses are measurements that are ignored. In the grey parts there are no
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
| `Find apertures?`, `Resize apertures?`, `Edit apertures?` | Return, three times, in the terminal |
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
    1. 3952-3958 A  spike
    2. 4134-4138 A  spike
    ...
   17. 9308-9317 A  sky line
  Make these changes? yes, no, or what to edit [yes]:
```

Check that no real narrow line is among them. To leave out a change, type its number. To add a
spike that was missed, type its wavelength, or drag across it in the plot. For example:

```
  Make these changes? yes, no, or what to edit [yes]: 7, 5205-5212
    7. 5871-5877 A  spike, left out
   18. 5206-5211 A  added
```

Then type `yes`. The finished spectrum is in the folder of the night:

```
SN2026ahvu-SALT-20261109.fits        flux
SN2026ahvu-SALT-20261109_err.fits    uncertainty
SN2026ahvu-SALT-20261109.dat         both, as text
rusalt_claude.log                    everything shown in the terminal
work/                                intermediate files, one folder for each object
```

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

## 2. A night with only a target

On 20261103 there was no standard star. The pipeline then uses a saved one from another night,
so **reduce a night with a standard star first**, as in example 1.

```
cd ../20261103
rusalt_claude.py ../2026-1-MLT-004.20261103.tar.bz2
```

There is only one object, so you are not asked which one. The questions are the same as before.
Later, the standard star that was chosen is printed:

```
Using the saved standard star .../salt/standards/20261109.900
```

This is the closest night with the same grating and angles. If there is none, the spectrum is
only extracted, in counts. After you have reduced a standard star, continue with
`rusalt_claude.py --stages fluxcal+`.

### Is it the right object?

In three of the four frames the supernova is the brightest object on the slit. In the last one,
at a grating angle of 21.125, the other star is slightly brighter, and it was chosen:

![The wrong star was chosen at the left, and the supernova at the right](tutorial/wrong_star.png)

Left: the bracket is on the wrong star. Right: after the fix. The pipeline prints a warning before
the first question if there is more than one bright object:

```
WARNING: sci21.12fix0091.fits has 2 bright objects on the slit: row 779 (the brightest), row 507
(84% as bright). The target is usually near row 500. Check that apall extracts the target, and
not the alignment star.
```

This warning also appears for frames in which the right one was chosen, and the pipeline never changes the
choice. So look at this plot for **every** frame:

- **Compare the row**, which is `center` at the bottom of the plot. Your target should be at almost
  the same row in every frame of a night. Here it was 508.7, 508.2 and 507.1, and then
  suddenly 779.6. With 4-pixel binning along the slit, the target is usually near row 500.
- **Know your field.** The finding chart shows which other objects are on the slit. The alignment
  star can be on either side of the target in different frames.

To fix it, in the plot:

1. Put the cursor on the wrong peak and type `d` to delete it.
2. Put the cursor right on the peak of your target and type `m` to mark it. If no bracket appears,
   you were too far from the peak: move closer and type `m` again.
3. Type `z` to fit the width to the peak, and `r` to draw the plot again. The lines for the sky
   should now be on both sides of the target, and not on another object.
4. Type `q`, and continue as usual.

**If you only notice at the end**: the pipeline repeats a warning there if the extracted object was
far from the usual row. The spectrum then looks like this:

![A combined spectrum in which one frame has the wrong star](tutorial/clean_wrong_star.png)

There are steps at 7430, 7500, 8030 and 8100 A, and wild jumps near 7000 A, where the spectrum
of the star was combined with that of the supernova. The factors that match the frames also
stand out:

```
Each spectrum is multiplied by:
  sci13.25trm0124c1.fits  0.602 +- 0.012
  ...
  sci20.00trm0094c3.fits  0.946 +- 0.020
  sci21.12trm0091c1.fits  2.541 +- 0.006
```

A factor far from the others can also just mean clouds or a poor exposure: after the fix, this
frame still had 1.5. So check the row before you decide.

Type `no` at the cleaning, and extract again:

```
rusalt_claude.py --stages extract+
```

`apall` remembers what you chose before, so its first question is now `Recenter apertures?`.
Press Return as before for the frames that were right, and fix the wrong one as above.

**Do not use `--noninteractive` for a slit with a brighter star.** It always takes the brightest
object. On this night that gave the wrong spectrum, with only the warnings to tell you.

### Cleaning a fainter target

There is more to clean here, and the automatic list missed five narrow features. Where two
exposures cover the same wavelengths, only one of them has the feature, so it is not real. They
were added by typing their wavelengths:

```
  Make these changes? yes, no, or what to edit [yes]: 4230, 4936, 5462, 5594, 5689
   35. 4227-4232 A  added
   36. 4933-4941 A  added
   37. 5459-5466 A  added
   38. 5589-5598 A  added
   39. 5687-5695 A  added
  Make these changes? yes, no, or what to edit [yes]: yes
```

![The spectrum and the changes that were made](tutorial/clean.png)

The added ones are purple. To see whether a feature is in every exposure, compare the files of
the single exposures in `work/SN2026ahvu/trm/`. At the end, a command is printed that adds the
same ones again.

You may also see this:

```
WARNING: the telluric bands do not line up (scale 1.0597, shift 0.0 A), so the correction is not shifted
```

The telluric correction could not be matched to this target, and was used without a shift. The
residuals it leaves, in blue above, are cleaned. Do not trust narrow features there.

## 3. A standard star observed on its own

SALT also observes standard stars for everyone, in a program of their own. You then get only
the original frames, such as `mbxgpP202612070034.fits`, without wavelengths. Here they are of
EG21, at the same four angles.

Put the frames in a folder for their night. The wavelengths come from a science night with the
same grating, angles and binning. `--wavesol` says where that is:

```
cd ..
mkdir 20261207
mv mbxgpP20261207*.fits 20261207/
cd 20261207
rusalt_claude.py --wavesol ../20261109/2026-1-MLT-004.20261109
```

This is the folder that was unpacked in example 1. The archive itself works too, but then only
the wavelengths are taken from it, and not the list of bad pixels.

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
Saved the standard star in .../salt/standards/20261207.900
```

That is all. There is no finished spectrum of a standard star.

**Using it.** New targets use the saved star from the closest night by themselves. To choose
this one for a target that you already reduced, calibrate that again:

```
cd ../20261103
rusalt_claude.py --stages fluxcal+ --stdfolder ../standards/20261207.900
```

This replaces the finished spectrum, so copy it first if you want to compare. We did: EG21 gave
a flux about 9% lower than LTT7987 did, and nearly the same shape, within about 4% at most
wavelengths. This is a good way to see how far you can trust the calibration.

## If something goes wrong

| Problem | What to do |
| --- | --- |
| A key does nothing in the plot | Click in the plot, and press it again |
| The wrong object was extracted | `--stages extract+`, and see [above](#is-it-the-right-object) |
| `No saved standard star ... has the same grating and angle` | Reduce one ([example 3](#3-a-standard-star-observed-on-its-own)), then `--stages fluxcal+` |
| The finished spectrum has steps | One frame may have another object, or another standard star is needed. Look at the factors in the log |
| You do not remember what you answered | It is in `rusalt_claude.log` |
| You want to start over | Delete the folder of the object in `work/`, and start with the archive again |
