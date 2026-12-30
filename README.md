# rusalt_claude

Authors: Saurabh W. Jha (Rutgers) and Claude (Anthropic)

Reduces long-slit SALT/RSS spectra, starting from the wavelength-calibrated
frames SALT now delivers (`mbxgpP*_wr.fits`). It replaces `rusaltF.py`, and no
longer needs Python 2, PySALT, PyQt4 or the `identify2d` and `rectify` stages.
IRAF is still used, through PyRAF.

## Install

There are two versions, with the same pipeline. Choose one:

| | Source install | Binary install |
| --- | --- | --- |
| Works on | Linux, and Macs with Intel or Apple Silicon | Macs with Apple Silicon only (M1 or later) |
| IRAF, xgterm, RVSAO, SNID | built on your computer | already built |
| C compiler | needed | not needed |
| Download | [rusalt_claude-1.1-source.zip][source] | [rusalt_claude-1.1-binary-apple-silicon.zip][binary] |

[source]: https://github.com/RutgersSN/rusalt-claude/releases/download/v1.1/rusalt_claude-1.1-source.zip
[binary]: https://github.com/RutgersSN/rusalt-claude/releases/download/v1.1/rusalt_claude-1.1-binary-apple-silicon.zip

`git clone https://github.com/RutgersSN/rusalt-claude` gives the source version too.

### Before you install

Both versions need an internet connection, about 5 GB, and:

- **conda**, for example [Miniforge](https://conda-forge.org/download).
- **XQuartz**, on a Mac, for the windows of `ds9`, `xgterm` and `snid`:
  https://www.xquartz.org. Install it first, then log out and back in. Without it,
  you get the Mac version of ds9, and the pipeline still works.

The source version also needs:

- **A C compiler.** On a Mac: `xcode-select --install`. On Ubuntu:
  `sudo apt install build-essential curl`.

### Install either version

Unzip the download, and in the folder it makes (`rusalt_claude`, or `rusalt-claude` from
`git clone`) run:

```
bash install.sh
conda activate rusalt_claude
```

This installs everything in a conda environment. It needs no IRAF or ds9 on the
computer, and leaves any that are there alone. The source version takes 10 to 20
minutes, the binary version less. The command can be repeated safely, and only adds what
is missing. Keep the folder afterwards, because the pipeline runs from it.

`install.sh` finds the pre-built programs of the binary version by itself, in
`install/prebuilt/osx-arm64`, and then says "Using the pre-built programs".

What is installed, besides the Python packages (the binary version has the first three
and SNID already built):

| Program | Version | From |
| --- | --- | --- |
| IRAF, with PyRAF | 2.18.2 | its source, in `$CONDA_PREFIX/lib/iraf` |
| xgterm | 2.2 | its source |
| RVSAO (`xcsao`, `emsao`) | 2.8.5 | its source, for this IRAF: type `rvsao` in PyRAF first |
| ds9, with xpa | 8.7 on a Mac | the ds9 web site (X11 version); conda-forge on Linux |
| SNID, SNID-SAGE, Superfit | | `install/50-snid.sh` and the scripts after it |

While the environment is active, the variable `iraf` points to its own IRAF. `conda
deactivate` restores the old value. An `xgterm` alias from another IRAF is set aside
in the same way, and `~/.iraf/bin` moves to the end of `PATH`. Your `~/.iraf/login.cl`, if you have one, is
used by both. If a part fails, `install.sh` says which, and the others are still
installed.

The colors and the font of the `xgterm` windows are in `install/XGterm`. Settings in
your own `~/.Xdefaults` come first. Without the font lucidatypewriter, `xgterm` says so
and uses its standard font.

`ds9` shows each frame while you extract it, and closes afterwards. It opens at the
left of the screen before `apall` starts, which is at the right. If a ds9 is already
open, that one is used and stays open. The first time that you start `ds9` yourself,
a Mac may ask whether it can accept incoming connections. It waits for your answer.

## Run

Make a folder for each night, named by its date. Activate the environment, and start the
pipeline in that folder with the archive SALT sends:

```
conda activate rusalt_claude
mkdir 20261109 && cd 20261109
rusalt_claude.py ../2026-1-MLT-004.20261109.tar.bz2
```

The archive can be anywhere. If you already have SALT's frames, put them in the folder of the
night and run `rusalt_claude.py` without a file name.

This copies the needed files from the archive's `product` folder to
`2026-1-MLT-004.20261109/product`, lists the objects and asks which ones to
reduce, standard stars first. The finished spectra go to the folder you started in:

```
standards/                               standard stars, shared by all nights
20261109/                                the folder you started in
    SN2026ahvu-SALT-20261109.fits        the finished spectrum: flux
    SN2026ahvu-SALT-20261109_err.fits    its uncertainty (1 sigma)
    SN2026ahvu-SALT-20261109.dat         both as text, with a header line: wavelength
                                         (in air, A), flux, uncertainty (erg/cm2/s/A)
    rusalt_claude.log                    everything that was shown in the terminal
    work/LTT7987/                        intermediate files of the standard star
    work/SN2026ahvu/                     and of the target
    2026-1-MLT-004.20261109/product/     SALT's files
```

This README calls the folder of an object in `work/` its work folder. If you do reduce a
second night of the same object in the same place, that night gets its own work folder with
the date, such as `work/SN2026ahvu-20261112`, so nights are never mixed.

Each target uses the standard star with the most grating settings in common, from
the same night or a saved one from another night
(see [below](#standard-stars-from-other-nights)). The command for each object is printed.

### Repeating a stage

Start in the folder of the night again, and give the stages without the archive:

```
cd 20261109
rusalt_claude.py --stages extract+
```

`extract+` is `extract` and all stages after it. `--stages extract` runs only that one,
`--stages extract,split1d` two, and `--stages lax-extract` a range. The stages are listed
by `rusalt_claude.py --help`.

If several objects were reduced, you are asked which one:

```
There is more than one reduction here:
  1. LTT7987-20261109, in work/LTT7987
  2. SN2026ahvu-20261109, in work/SN2026ahvu
Which one? Type its number:
```

Or name it yourself: `--object SN2026ahvu`. Add the night only if the object has several here:
`--object SN2026ahvu-20261109`.

If the archive had a standard star, it is saved, and is found again by itself. To use another
one, give its name in `work/` or its folder with `--stdfolder`, such as
`--stdfolder LTT7987`.

### Other ways to start

| Input | What happens |
| --- | --- |
| nothing | Uses the frames in the current folder |
| a folder | Uses the frames there, or in its `product` folder |
| `mbxgpP*_wr.fits` files | Uses only these frames, with SALT's wavelengths and cosmic ray cleaning |
| `mbxgpP*.fits` files | Uses only these original frames, without SALT's cosmic ray cleaning |

- `--object` reduces only that object, without asking.
- **`_wr` frames work alone.** Without SALT's `.json` files the chip gaps are found
  from the frame itself, and a few more columns next to them are masked.
- **Original frames need `wavelength_solutions_*.json`** from the `product` folder
  of the same night, because they are not wavelength calibrated, or a science
  `_wr` frame with the same setting. Put it next to the frames or give it with
  `--wavesol`. Frames without a solution are skipped with a warning. Add the other `.json` files and `mRSSBpm*.fits` too: they
  hold the gain corrections, chip gaps and bad pixels.
- An arc is not needed. If it is there, its spectrum is added to the extraction.

The [uncertainty](#uncertainty) is in a FITS file of its own, with the same pixels as the
spectrum, because IRAF does not open a file with an extension by its name alone. Standard
stars have no finished spectrum; their curves are saved for other nights (see below). In
the work folder, `sci_com.fits`
is the combined spectrum, `final.fits` also has the telluric correction, and
`clean.fits` is that with residuals and spikes removed (see below).

Everything shown in the terminal, with your answers, is also saved in
`rusalt_claude.log`. Later runs in the same folder are added at its
end, each with the date and the command. Keys pressed in the plot window are not in the log.

The first questions of `apall` are in the terminal. Once its window is open, they are
at the bottom of the window. Type `yes` or `no` and press Return; Return alone takes
the answer in brackets. These can be answered in the window or in the terminal, but
single keys, such as `q` to leave a plot, only work in the window. If the plot
ignores a key, click in it and press the key again.
Standard stars run without questions, because they are the brightest thing in the
field. An object counts as a standard if its name matches a table in
`data/standards/spectroscopic`. If the automatic extraction of one looks wrong,
repeat it by hand:
`rusalt_claude.py --object LTT7987 --stages extract+ --interactive-standards`.

`--noninteractive` lets `apall` extract the brightest object by itself, and reduces
all objects without asking.

| Option | Use |
| --- | --- |
| `--interactive-standards` | Extract standard stars interactively too |
| `--from-original` | Use the `mbxgpP*.fits` frames and SALT's wavelength solution, but not SALT's cosmic ray cleaning |
| `--bright` | Gentler cosmic ray cleaning, for bright targets |
| `--wavesol SOURCE` | Archive, product folder or `_wr.fits` frame with the wavelengths for a standard star |
| `--object NAME` | Reduce only this object |
| `--stdfolder FOLDER` | Use this standard star |
| `--standards FOLDER` | Where standard stars are saved for other nights |
| `--cosmics CHOICE` | `ask`, `salt` or `suggested`, for frames in which SALT's cleaning cut into the target |
| `--skylines CHOICE` | `ask`, `keep`, `suggested`, `shift`, `linear` or `quadratic`, for all science frames |
| `--clean-also PLACES` | More wavelengths to clean, such as `5461,6340-6352` (see [Cleaning](#cleaning-the-final-spectrum)) |
| `--xsub` | Extract from the sky-subtracted image |

## Standard stars from other nights

The result of every standard star is saved in a `standards` folder, labeled with
the night and the grating (`.900` is PG0900):

```
standards/20261109.900/std/          sensitivity curves, one per angle and chip
standards/20261109.900/tel/          telluric correction
```

- **Which `standards` folder:** the closest one up to three levels above the folder
  you start in. If there is none, it is made next to that folder, so nights with their
  folders side by side share it. `--standards FOLDER` gives another one. Folders you made
  yourself with this layout work too.
- **Which star:** if the target's own night has no standard star with all its
  settings, the saved star with the most of the target's settings (grating and
  grating angle) is used, and of those the one from the closest night. It is
  printed. `--stdfolder standards/20261109.900` chooses one yourself.
- **Nothing is overwritten.** If the same night gives a different result later, that
  is saved as `20261109.900_2`, and the highest number is used. Delete the ones
  you do not want.
- **Editing by hand:** change `telcor.dat` in the `standards` folder, or change it in
  `tel` in the star's work folder and run
  `rusalt_claude.py --object LTT7987 --stages savestandard`.

To reduce a standard star from a night without science data at the same setting,
say where the wavelengths are, with the archive, product folder or one `_wr.fits`
frame per setting of a science observation from any night:

```
rusalt_claude.py standard.tar.bz2 --wavesol ../2026-1-MLT-004.20261109.tar.bz2
```

The archive or product folder is best, because it has SALT's own solution and gain
corrections. From a `_wr.fits` frame alone, the solution is worked out from the
header and the chip gaps. For our example night this is within 1.5 A of SALT's
everywhere and 0.3 A typically, and changes the sensitivity by up to 1%.

## Cleaning the final spectrum

The `clean` stage replaces three kinds of defects and leaves `final.fits` as it is:

- **Spikes and dips of a few pixels**, such as missed cosmic rays, anywhere. They
  must be clearly narrower than a line can be with this slit, more than 6 times
  the noise and more than 1.5% of the flux.
- **Residuals of bright sky lines**, only at the wavelengths of those lines.
- **Residuals of the telluric correction**, only in its bands and in the water band
  at 8212-8245 A, which the correction does not cover.

Residuals are replaced if they are more than 5 times the noise and 5% of the flux.
A smooth curve through the pixels around them takes their place.

The changes are listed, and shown in a window over `final.fits`. You can edit them, in
the window or in the terminal:

| | In the window | In the terminal |
| --- | --- | --- |
| Replace a spike, dip or any range | drag across it | `5455-5465` |
| The same, but let the ends be found | click on it | its wavelength: `5461` |
| Leave out a change, or put it back | click on it | its number: `2` |

To find small ones in the window, **type `+` to zoom in** around the cursor and `-` to zoom
out. The arrow keys left and right move along the spectrum, and `r` shows all of it again.
The wavelength is shown at the cursor, and the range while you drag. The magnifying glass of
the window works too. While it is on, there is no line at the cursor, and a drag zooms and
changes nothing. Switch it off again before you drag across a spike.

At a change, the cursor shows what a click does instead of the wavelength. The change is
marked and its number is crossed out in red if a click leaves it out, or circled in green if
a click puts it back.

At a wavelength or a click, the strongest spike or dip within about 10 A is used. If nothing
there is more than 3 times the noise, that is said, and you can drag instead. In the terminal,
several can be typed at once, such as `2, 5461, 6340-6352`. A smooth curve through the pixels
on both sides replaces what you added, and it is purple in the plot.

Then answer `yes` to make the changes, or `no` to stop. After `no`
nothing is saved, so there is no finished spectrum, and `final.fits` is your result.
`--stages clean` asks again, starting from `final.fits` and the automatic changes. To add
the same places as before, use the command that is printed at the end. That also works
with `--noninteractive`, where all changes are made.

**Look for real lines**, also in `clean.png` in the work folder, which has the same plot. A real narrow line on top of
a bright sky line or a telluric band is removed too, and so is one that is much
sharper than the slit allows, which needs very good seeing. The changes are also
recorded as `HISTORY` in the header. Fringes in the red are not removed. Standard stars are
not cleaned. The limits are at the top of `cleaning.py`.

## Checking SALT's cosmic ray cleaning

SALT's cleaning can mistake a bright target for cosmic rays and leave false dips
in its spectrum. `sorting` compares each `_wr` frame with its original, which
gives exactly the flux that was removed. You are only asked what to do if:

- the target lost more than 5% of its flux at more than 1% of wavelengths, and
- that is more than 3 times as often as in same-sized apertures on the sky, where
  only real cosmic rays are removed.

It then lists the wavelengths, shows a plot (also saved in `rec/`) and offers
to use the original for that frame only. Our `lax` stage cleans it instead, with
the gentle `--bright` settings. The limits are at the top of `cosmics.py`.

`--cosmics suggested` switches such frames without asking, and `--cosmics salt`
keeps them. With `--noninteractive` they are kept, and a warning is repeated at
the end of the run. The brightest row is taken to be the target. If the original
is missing, only a rougher count of flagged pixels is made. A frame that SALT also
flat-fielded cannot be compared.

## Checking the wavelengths with sky lines

The `skylines` stage, right after `sorting`, compares each science frame with a
night-sky spectrum in pieces 150 A wide. It prints the offsets (measured minus
true wavelength) and their rms, all in Angstroms, shows a plot, suggests a choice
and asks for yours:

- `keep`: SALT's wavelengths.
- `shift`: remove the average offset.
- `linear` or `quadratic`: remove an offset that changes with wavelength.

It suggests `keep` when the offsets are below a tenth of a line width (about
0.6 A for a 1.5" slit with PG0900). Press Return to accept the suggestion. The
choice can also be given with `--skylines`; with `--noninteractive` the default is
`keep`.

- **Strong outliers are ignored.** A piece is one if it is more than 5 times the
  scatter, and more than a tenth of a line width, away from a smooth curve through
  the others. It is marked in the list and with a red cross in the plot, and is not
  used for the suggestion or the correction. With fewer than 6 pieces this cannot be
  judged.
- **To change your mind**, run `--stages skylines+`. SALT's wavelengths stay in
  `rec/` in the work folder; the frames that are used further on, and the plots, are in
  `wav/`. Apertures from an earlier extraction are not deleted.
- **In the blue there are few sky lines.** At a grating angle of 13.25 only
  5200-6300 A can be measured, out of 3500-6594 A. Beyond the last measured piece
  the correction keeps its end value, which is a guess. The plot shows those
  parts in grey.
- **A correction interpolates the frame once more**, which smooths the noise a
  little. The choice is recorded in the `SKYWAVE` keywords.
- **It corrects the sky, not the target's position in the slit.** A target that
  is off centre in the slit still has its own small shift.

## How the standard star gets its wavelengths

The standard gets the wavelengths of the science frame taken at the same setting,
because both use the same SALT solution. It is not corrected with sky lines: its
fluxes are tabulated every 50 A or so, and the `telluric` stage fits the remaining
shift between the standard and the science spectrum.

SALT saves the solution for every arc in
`wavelength_solutions_nm_spec_ls_img.json`: a 5th-order Legendre polynomial for
wavelength along the centre row, plus a quadratic for the curvature of the slit
image. The `sorting` stage applies the same formula to the standard star's
`mbxgpP*.fits` frame. The same code turns SALT's original arcs into its `_wr` arcs
to within rounding, except in about 30 rows near the centre, where the slit
curvature differs by less than 0.05 A.

The standard also gets the other steps SALT applied to the science frames: bad
pixel replacement, and the amplifier gain corrections if there are any for that
setting. Cosmic rays are removed in the `lax` stage.

- **Matching:** binning, grating, and the commanded grating and camera angles
  (`GRTILT`, `CAMANG`) must be the same. If several solutions match, the frame's
  own block is used, then the closest night, then the closest block.
- **Different grating angle:** the frame is skipped with a warning. A solution
  cannot be moved to another angle, and the flux calibration needs a standard at
  the science angle anyway.
- **Different night:** give a science observation with the same setting with
  `--wavesol`. RSS flexes between nights, so expect shifts of up to a few A.
- **Check:** `skylines` prints the standard's offsets too, for information. A
  standard seen through a wide
  slit can also be offset because the star is not centred in it. The `telluric`
  stage already allows for a shift.
- **Flat fields:** if SALT flat-fielded the science frames (`_ff`), the standard
  needs the same flat. That is not done yet; a warning is printed.

## Files

| File | What it does |
| --- | --- |
| `rusalt_claude.py` | The stages, listed at the top with the folders they write |
| `inputs.py` | Finds the frames in an archive, a folder or a list of files |
| `saltwave.py` | Reads and applies SALT's wavelength solutions |
| `skywave.py` | Compares wavelengths with sky lines and corrects them |
| `slitlight.py` | Measures the light lost along the slit from sky lines |
| `cosmics.py` | Checks SALT's cosmic ray cleaning |
| `cleaning.py` | Removes residuals and spikes from the final spectrum |
| `irafwindow.py` | Keeps PyRAF's window from ignoring the keyboard |
| `scaling.py` | Matches the spectra before they are combined |
| `uncertainty.py` | The uncertainty of the combined spectrum |
| `saltcal.py` | Sensitivity curves and flux calibration, from PySALT |
| `runlog.py` | Keeps the log file |
| `standards.py` | Saves standard stars and finds the best one for a target |
| `install.sh`, `install/` | Install the environment and the programs that conda does not have |
| `data/` | Standard stars, extinction curve and sky spectrum |
| `licenses/` | Licenses of the bundled programs and data |

## Slit response

Less light reaches the ends of the slit. `slitnormalize` measures the loss in each
science frame from its sky lines, and divides the frame by it. The response is 1 in the
middle of the slit, so a target there does not change (SN2026ahvu: 0.1%).

- **Off-centre targets get brighter**, by about 10% a quarter of the way along the slit
  and 30-50% near its ends. The colour does not change: the response is the same at
  all wavelengths in a frame.
- **Accuracy:** different sky lines agree to about 3% at 200 rows (4-pixel binning)
  from the middle, 6% at 300 and 10% at 400.
- **No correction is made** if a frame has no strong sky lines (from 5577 A to the red)
  or they overlap, as in the wide slit of a standard star. This is printed, and saved
  as `SLITRESP` in the headers in `nrm/`. So put the standard in the middle.
- Set `APPLY_SLIT_RESPONSE` in `rusalt_claude.py` to `False` to turn it off.

rusaltF.py computed PySALT's slit response but never used it. That one follows the
target's own light, and would make SN2026ahvu 11% too faint.

## Bugs of rusaltF.py that are fixed

Tested one by one on SN2026ahvu and LTT7987. Together they change the flux by less
than 2% above 3700 A and up to 4% below that.

- **Errors were written into the wrong band.** `fluxcal` put the calibrated errors in
  the sky band (2), so `speccombine` scaled the spectra with errors in counts. They
  are now in band 3. Band 2 keeps the sky, in counts.
- **The rows for the sky fit were fixed** at 52-949, which only suits 4-pixel spatial
  binning. They now follow the binning.
- **Flux below -1e-17 was left out** when combining, which made faint targets too
  bright where the sky is bright.
- **Errors were treated as variances** when smoothing the sensitivity curve.

## Matching the spectra before they are combined

`speccombine` multiplies each spectrum by a factor, so that they match where they
overlap. The factors and their uncertainties are printed.

- Each exposure has one factor, for the light its slit lost, and each chip a small one
  of its own. Their mean is 1.
- For a faint target the overlaps say little, so the factors are also held near 1:
  within about 15% for an exposure and 2% for a chip. A bright target is not affected.
- A warning is printed if a factor is uncertain by more than 5%. For very faint targets
  the real uncertainty can be up to twice the printed one, because of sky residuals.

rusaltF.py let every factor go anywhere. For a target of V about 21 that could make the
flux wrong by a factor of 2 or more, or even negative. In simulations of 10-minute
exposures the factors are now right to 1.5% at V about 19.5, 4% at 21 and 8% at 22.
The limits are at the top of `scaling.py`.

## Uncertainty

The uncertainty of the flux (1 sigma, in the same units) is in the `_err.fits` file, and in
the third column of the `.dat` file. In the work folder it is in `sci_com_err.fits`,
`final_err.fits` and `clean_err.fits`. It has these parts:

- **Noise** of the light and the detector, from `apall`.
- **Disagreement between exposures** beyond the noise, measured where they overlap and
  averaged over 200 A. In the red this is mostly fringing. For a bright target it is
  much larger than the noise: for SN2026ahvu the noise alone is 0.7% beyond 9050 A,
  and the uncertainty 9%.
- **Telluric correction:** its noise, and 20% of the light that the bands absorb, which
  is about what is left of the A and B bands in SN2026ahvu. Standards that were saved before
  this was added have no `telerr.dat`, so their noise is left out.
- **Cleaning:** the size of the change, for the pixels that were replaced.

What to know when using it:

- **Not included** are the flux calibration as a whole (5% at best) and differences
  between exposures that are wider than 150 A.
- **Neighbouring pixels are not independent**, because the frames were resampled. The
  scatter from pixel to pixel is about 0.7 times the uncertainty.
- **Beyond about 9010 A there is one exposure**, with these grating angles, so nothing can
  be compared. The noise is enlarged there as much as at the closest wavelength that
  has two. That is right for bright targets and up to 3 times too large for faint ones.
- If no spectra overlap, only the noise is used, which is too small in the red. This
  is printed.
- **Faint targets:** in simulations with real sky (V about 18.5 to 21), the uncertainty of
  10-pixel averages was right to about 20% at most wavelengths. It was about 1.4 times
  too small from 8300 to 8700 A, and at V about 21 up to 2 times below 4000 A. It can
  be 2-3 times too small on strong sky lines, where residuals are larger than the
  average that is used here.
- The water band at 8100-8370 A is not corrected, and is not in the uncertainty.
- It is `nan` where there is no spectrum.

## Differences from rusaltF.py

- The old `specrectify` labelled the first pixel one pixel (about 1 A) too red.
  SALT's `_wr` files, and this version, do not.
- The barycentric velocity comes from astropy instead of RVSAO. The two agree to
  about 5 m/s.
- `lacosmicx` is now `astroscrappy`, its successor.
- scikit-learn removed the Gaussian process that smooths the sensitivity curve,
  so the same formula is now in `saltcal.py`.
- Comma-separated stages work, standard stars are matched by file name instead
  of the whole path, and a missing arc no longer stops the other extractions.
- Input files are copied from, not moved.
- `MJD-OBS` is added, with the time of day: the start of the exposure (UTC). In the
  combined spectra it is the average over the frames, like `JD`, and `DATE-OBS`,
  `UTC-OBS` and `TIME-OBS` are set to the same average time.
- The telluric correction is never above 1, because the atmosphere only absorbs.
- Repeating `extract` replaces the earlier extraction instead of stopping.

The sky spectrum in `data/sky` comes from PypeIt (see `LICENSE.pypeit`), converted
to air wavelengths.

## Tests

`python -m pytest tests` needs no IRAF. Set `RUSALT_SAMPLE` to SALT's product
folder to also compare our rectified arcs with SALT's.

## Version History

This `rusalt_claude` pipeline is based on the original [rusalt](https://github.com/cmccully/rusalt)
written by Curtis McCully. It was based on tools in [PySALT](https://doi.org/10.1117/12.857000), written
by Steve Crawford, et al. The `rusalt` pipeline was heavily modified and updated by Viraj Pandya, 
Youssef Eweis, Yssavo Camacho-Neves, and Saurabh W. Jha, with 
[updated versions](https://github.com/RutgersSN/RuSalt) culminating in `rusaltF.py` that formed the
basis of `rusalt_claude`.

### After version 1.1 (not released yet)

- **Work folders have the name of the object**, such as `work/SN2026ahvu`. The date is only
  added for a second night in the same place. Folders of versions 1.0 and 1.1 can still be
  used.
- **A folder for each night** is recommended (see [Run](#run)).

### Version 1.1 (2026 December 29)

- **All finished files are in the folder where you start**, without a folder for each
  object. The intermediate files are in `work/<object>-<night>`. Results of version 1.0
  can still be used: start in the folder that has `work/`.
- **The uncertainty** is also saved as `<object>-SALT-<night>_err.fits`.
- **The `.dat` file has a header line**, starting with `#`, that names the columns. All
  columns have 4 digits after the decimal point.
- **You can add spikes, dips and ranges** to the `clean` stage, by dragging or clicking in the
  plot, by typing wavelengths, or with `--clean-also`.
  In the plot you can also zoom, and leave out changes or put them back with a click.

### Version 1.0 (2026 December 29)

The first public version, by Saurabh W. Jha and Claude. The main changes from `rusaltF.py`:

- **Python 3**, on Macs with Apple Silicon and on Linux. PySALT is no longer needed, and
  one command installs everything else, including IRAF.
- **Starts from what SALT delivers now**: the `.tar.bz2` archive, the wavelength-calibrated
  `_wr` frames, or the original frames. Arcs are no longer fitted by hand, and standard
  stars get their wavelengths from SALT's solution for the same setting.
- **New checks** of SALT's cosmic ray cleaning, and of the wavelengths with sky lines.
- **Standard stars** are recognized, extracted without questions and saved for other nights.
- **New slit response**, measured from sky lines, and a new way to
  [match the spectra](#matching-the-spectra-before-they-are-combined) that also works for
  faint targets.
- **An [uncertainty](#uncertainty)** for the final spectrum, and a `clean` stage that removes
  residuals and spikes once you approve them.
- **[Bugs](#bugs-of-rusaltfpy-that-are-fixed) of `rusaltF.py` are fixed.** See also the
  [other differences](#differences-from-rusaltfpy).

It was developed and checked in detail on one night with the PG0900 grating (SN2026ahvu and
the standard star LTT7987, 2026 November 9). Other gratings have had little or no testing,
and SALT's flat-fielded frames are not fully supported yet.

## License

MIT, see `LICENSE`. The bundled programs and data from others keep their own licenses,
listed in `licenses/README.md`. For example, SNID is GPL 3.
