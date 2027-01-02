# rusalt_claude

Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)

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
| Download | [rusalt_claude-1.3.1-source.zip][source] | [rusalt_claude-1.3.1-binary-apple-silicon.zip][binary] |

[source]: https://github.com/RutgersSN/rusalt-claude/releases/download/v1.3.1/rusalt_claude-1.3.1-source.zip
[binary]: https://github.com/RutgersSN/rusalt-claude/releases/download/v1.3.1/rusalt_claude-1.3.1-binary-apple-silicon.zip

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
minutes, the binary version less. Every 15 seconds, a line shows that a long part is still
running. The command can be repeated safely, and only adds what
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

New here? The [tutorial](TUTORIAL.md) goes through four nights step by step.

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
    SN2026ahvu-SALT-20261109.dat         both as text, below a few header lines: wavelength
                                         (in air, A), flux, uncertainty (erg/cm2/s/A)
    SN2026ahvu-SALT-20261109.png         a plot of it, with a summary of the observation
    SN2026ahvu-SALT-20261109.pdf         the same plot, to print or zoom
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
`--stages extract,split1d` two, and `--stages lax-extract` a range. [Stages](#stages) says
what each one does and when to repeat it.

Usually you want the `+`: each stage reads what the one before it wrote, so the finished
spectrum only changes if the later stages run again too. To repeat `sorting`, give the
archive or the frames again as well. What was unpacked before is used again.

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

### Freeing disk space

Nearly all the space is taken by the 2D frames, 1.4 GB for each object in our example night. When you are done with a
night, delete them in its folder with:

```
cleanup2d.py
```

It shows a list with sizes, and deletes nothing until you type `yes`. `--dry-run` only shows the
list, and `--yes` does not ask. Give folders to clean up several nights:
`cleanup2d.py 20261103 20261109`.

| Deleted | Kept |
| --- | --- |
| The 2D frames in `rec/`, `wav/`, `nrm/`, `bkg/`, `lax/`, `fix/` and `fxb/` | The finished spectra, the log and the plots |
| SALT's files that were unpacked from an archive | The other files in the work folder: `x1d/`, `flx/`, `trm/`, `std/`, `tel/`, `database/` and the combined spectra |
| | The archive itself, and frames that you put in the folder yourself |
| | Objects without extracted spectra of all frames |

- **`fluxcal` and later stages can still be repeated** (for a standard star, `stdsensfunc` and
  later), with the same result. For these, a header without an image stays in `rec/` for each
  science frame.
- **For earlier stages, start with the archive again.** The apertures are still remembered.
- **Keep the archive.** `cleanup2d.py` does not check that you still have it.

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
- **Original frames are not wavelength calibrated.** They need one of these, next to the
  frames or given with `--wavesol`:
  - `wavelength_solutions_*.json` from SALT's `product` folder. Add the other `.json` files
    and `mRSSBpm*.fits` too: they hold the gain corrections, chip gaps and bad pixels.
  - **an arc with the same setting.** Its wavelengths are then
    [worked out](#quicklook-data-wavelengths-from-the-arcs), without questions. This is for
    quicklook data, which SALT has not calibrated yet.
  - a science `_wr` frame with the same setting.

  Frames without any of these are skipped with a warning.
- With SALT's solution or `_wr` frames, an arc is not needed. If it is there, its spectrum is
  added to the extraction.

### Questions of `apall`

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

#### Is it the right object?

A bright star is often put on the slit for alignment, and it can be brighter than the target. So
`apall` is started on the object **nearest row 500**, where the target usually is with 4 pixel
binning along the slit (row 1000 with 2 pixel binning). Standard stars are an exception: there
it is the brightest object. For each frame, the pipeline prints which object it chose, and which
others are on the slit:

- **Objects are peaks** along the slit. A galaxy counts too, if it has a peak. So if the host
  galaxy is nearer to row 500 than the target, or the target is too faint to be found, the choice
  is wrong. If nothing is found at all, `apall` looks for the brightest object itself.
- **After the extraction** there is a warning if the extracted object is more than 25 rows
  (13 arcseconds) from the usual row. It is repeated at the end of the run.
- **An aperture from an earlier time is kept.** When you repeat `extract`, `apall` starts from
  that one, without centering or resizing it. To let the pipeline choose again, delete the file of that frame in `database/`,
  such as `database/apfix_sci13.25fix0061_SCI_`. This matters for work folders of version 1.2 or
  earlier, where the saved aperture can be on the alignment star.

To choose the target yourself, repeat `extract+` without `--noninteractive`. Answer `yes` when
`apall` asks to edit the apertures. In the plot, point at the wrong aperture and press `d` to
delete it, then point at the peak of the target and press `m` to mark it, and `q` to go on. If `m`
marks nothing, the cursor was too far from the peak: there is no message, so move closer (within a
few rows) and press it again. The limits are at the top of `slitobjects.py`.

#### A faint target: trace the alignment star

If the target is too faint to follow along the spectrum, for example on top of a bright galaxy,
use the trace of the alignment star. In the first plot of `apall`:

1. Delete the aperture with `d`, point at the peak of the star, and mark it with `m`.
2. Set the edge that is farther from the star first. If the target is at higher rows than the star,
   point at its upper edge and press `u`, then at its lower edge and press `l`. If it is at lower
   rows, press `l` first and then `u`. In the other order, the aperture reaches from the target to
   the star, because IRAF sorts the two limits after each key. The aperture is now on the target,
   but its center is still the star. You can zoom in on the target before this, with `w` and `e`.
3. **Move the sky regions too.** They are the lines at the bottom, and are still beside the star.
   Press `b`, and type `:sample` with the new regions, in rows from the star. If the target is 273
   rows below it, `:sample -473:-323,-223:-73` gives the usual regions around the target. Press
   Return, `f` to fit, and `q` to go back.
4. Press `q` and go on as usual. The trace is that of the star, and the spectrum, its sky and its arc
   are from the rows of the target.

When you repeat `extract`, this aperture and its sky regions are used again.

## Stages

Each stage writes to its own folder in the [work folder](#run) and leaves the earlier ones as
they are. They run in this order. "Repeat it" says which `--stages` to give.

| Stage | What it does | Writes | Asks you | Repeat it |
| --- | --- | --- | --- | --- |
| `sorting` | Collects the frames of the object and its arcs, with wavelengths, and marks the bad pixels and chip gaps. [Compares SALT's wavelengths with our own](#salts-wavelengths-or-our-own), or [works them out](#quicklook-data-wavelengths-from-the-arcs) if SALT has none yet. [Checks SALT's cosmic ray cleaning](#checking-salts-cosmic-ray-cleaning) | `rec/` | Which wavelengths to use, for each grating angle. Only if SALT's cleaning cut into the target: use the original frame or SALT's | `sorting+`, with the archive or frames, to use another `--cosmics`, `--wavelengths`, `--from-original` or `--wavesol` |
| `skylines` | [Compares the wavelengths with sky lines](#checking-the-wavelengths-with-sky-lines) and corrects them if you want | `wav/` | Which correction, for each science frame. Not for standard stars | `skylines+`, to choose another correction |
| `slitnormalize` | Corrects for the [light lost towards the ends of the slit](#slit-response) | `nrm/` | | `slitnormalize+`, after changing `APPLY_SLIT_RESPONSE` |
| `background` | Fits the sky along the slit in every column, and subtracts it. The result is used to find cosmic rays, for `ds9` and for `--xsub`. The normal extraction does not use it | `bkg/` | | |
| `lax` | Finds cosmic rays, in frames that SALT has not cleaned: those of standard stars, and originals. Others pass through unchanged | `lax/` | | `lax+`, with `--bright` if it still cut into a bright target |
| `fixpix` | Replaces the cosmic rays by interpolating over them, because `apall` cannot leave out pixels. [Restores the trace](#cosmic-rays-on-the-trace) where that, or SALT's cleaning, left values that are too low | `fix/`, and `fxb/` without the sky | | |
| `extract` | Extracts the spectrum of the target with IRAF's `apall`, which also subtracts the sky next to the target. Adds the arc spectrum from the same rows | `x1d/`, `database/` | The [questions of `apall`](#questions-of-apall), for each science frame. For standard stars only with `--interactive-standards` | `extract+`, to change the aperture, the trace or the rows for the sky |
| `split1d` | Splits each spectrum into its three chips (`c1`, `c2`, `c3`), from blue to red | `x1d/` | | |
| `stdsensfunc` | Standard stars only: makes a sensitivity curve for each angle and chip, by comparing the star with its table in `data/standards/spectroscopic` | `std/` | | |
| `fluxcal` | Calibrates the flux with the curves of the [standard star](#standard-stars-from-other-nights) at the same grating angle, and corrects for extinction. Spectra without a curve are skipped, which is printed | `flx/` | | `fluxcal+`, to use another standard star, or after reducing yours again |
| `trim` | Cuts the pixels at the edges off each chip | `trm/` | | |
| `speccombine` | [Matches the spectra](#matching-the-spectra-before-they-are-combined) where they overlap, combines them, works out the [uncertainty](#uncertainty) and corrects for the barycentric velocity | `sci_com.fits`, `sci_com_err.fits`, `flx/scales.dat` | | `speccombine+`, after removing the files of a bad exposure (all three chips) from `trm/` |
| `mktelluric` | Standard stars only: makes the telluric correction, by drawing a smooth continuum across the bands | `tel/` | | |
| `savestandard` | Standard stars only: saves `std/` and `tel/` [for other nights](#standard-stars-from-other-nights) | the `standards` folder | | `savestandard+`, after editing `tel/telcor.dat` |
| `telluric` | Shifts the standard star's telluric correction to match the target, and divides by it | `final.fits`, `final_err.fits` | | `telluric+`, after editing the telluric correction |
| `clean` | [Removes residuals and spikes](#cleaning-the-final-spectrum), and saves the finished spectrum. Not for standard stars | `clean.fits`, `clean_err.fits`, `clean.png`, and the [finished files](#finished-files) | Which changes to make | `clean`, to choose other changes |
| `plot` | [Plots the finished spectrum](#the-plot-of-the-finished-spectrum), with its uncertainty and a summary of the observation. It always runs after `clean`, also if you do not name it. A standard star is [compared with its reference](#the-plot-of-a-standard-star) | The `.png` and `.pdf` of the [finished files](#finished-files). For a standard star, they are in its folder in `standards` | | `plot`, also for a spectrum that was finished with an earlier version, or after `cleanup2d.py` |

- **Without a standard star**, a target gets no further than `x1d/`: extracted spectra, in
  counts. The later stages say what is missing. When you have one, continue with
  `--stages fluxcal+`.
- **`apall` remembers your apertures.** When you repeat `extract`, it starts from those of the
  last time, and does not look for the target again. Change them when it asks to edit the
  apertures, or first delete the file of that frame in `database/`, such as
  `database/apfix_sci13.25fix0061_SCI_`.

## Options

`rusalt_claude.py --help` lists these too.

| Option | Use |
| --- | --- |
| **What to reduce** | |
| the archive, a folder or frames | See [Other ways to start](#other-ways-to-start). Without it, the current folder is used |
| `--object NAME` | Reduce only this object. Add the night if it has several work folders: `SN2026ahvu-20261109` |
| `--stages STAGES` | `all` (the default), one stage, a list (`extract,split1d`), a range (`lax-extract`), or a stage and all after it (`extract+`). See [Stages](#stages) |
| **Questions** | |
| `--noninteractive` | Ask nothing. All objects are reduced, `apall` extracts the object nearest row 500 by itself ([check that it is the target](#is-it-the-right-object)), [our own wavelengths](#salts-wavelengths-or-our-own) are used if they are reliable, [the correction with sky lines](#checking-the-wavelengths-with-sky-lines) that is suggested is made, the original of a frame is used if [SALT's cosmic ray cleaning cut into the target](#checking-salts-cosmic-ray-cleaning), and `clean` makes all its changes. `--wavelengths`, `--skylines`, `--cosmics` and `--clean-also` still work. To repeat stages, `--object` is needed if there are several objects |
| `--interactive-standards` | Extract standard stars interactively too |
| **Standard stars** | |
| `--stdfolder FOLDER` | Use this standard star: its name in `work/`, the folder in which it was reduced, or a saved one such as `standards/20261109.900`. The default is the star reduced in the same run, or else the best saved one |
| `--standards FOLDER` | Where standard stars are saved for other nights. The default is the closest folder called `standards` (see [below](#standard-stars-from-other-nights)) |
| `--wavesol SOURCE` | Where the wavelengths for a standard star are: SALT's archive of a science observation, which does not have to be unpacked or reduced, or a product folder or `_wr.fits` frame, or an arc or its folder. Can be repeated, for example with one frame for each setting |
| **Cosmic rays** | |
| `--cosmics CHOICE` | `ask`, `salt` or `suggested`, for frames in which SALT's cleaning cut into the target. See [Checking SALT's cosmic ray cleaning](#checking-salts-cosmic-ray-cleaning) |
| `--from-original` | Use the original `mbxgpP*.fits` frames for all, and not SALT's cosmic ray cleaning. The `lax` stage cleans them instead |
| `--bright` | Gentler limits in the `lax` stage, for bright targets. Without it they are only used for frames in which the normal ones find over 4 times more cosmic rays on the target than on the sky. Does nothing for frames that SALT has cleaned. Standard stars always have these limits |
| **Wavelengths, extraction and cleaning** | |
| `--wavelengths CHOICE` | `ask`, `salt`, `ours` or `suggested`, if SALT's wavelengths differ from our own. See [SALT's wavelengths or our own](#salts-wavelengths-or-our-own) |
| `--skylines CHOICE` | `ask`, `keep`, `suggested`, `shift`, `linear` or `quadratic`, for all science frames. See [Checking the wavelengths](#checking-the-wavelengths-with-sky-lines) |
| `--xsub` | Extract from `fxb/`, where the `background` stage has already subtracted the sky, fitted along the whole slit. Rarely needed, because `apall` subtracts the sky next to the target anyway. Try it if there is too little clean sky next to the target for that. Then `clean` finds few residuals of sky lines, and the uncertainty is too small on bright ones, because both use the sky that was subtracted by `apall` |
| `--clean-also PLACES` | More wavelengths to clean, such as `5461,6340-6352`. See [Cleaning](#cleaning-the-final-spectrum) |

## Output files

### Finished files

These are in the folder where you started. The name has the object and the night.

| File | What is in it |
| --- | --- |
| `SN2026ahvu-SALT-20261109.fits` | The finished spectrum: flux in erg/cm2/s/A, one value for each pixel |
| `SN2026ahvu-SALT-20261109_err.fits` | Its [uncertainty](#uncertainty) (1 sigma), in the same units and with the same pixels. It is a separate file because IRAF does not open a file with an extension by its name alone |
| `SN2026ahvu-SALT-20261109.dat` | Both as text: wavelength, flux, uncertainty. The lines at the top start with `#`: the object, instrument and UT date, then when, by whom and with which version it was reduced, and the names of the columns just above the data |
| `SN2026ahvu-SALT-20261109.png`, `.pdf` | A [plot](#the-plot-of-the-finished-spectrum) of the spectrum and its uncertainty, with a summary of the observation |
| `rusalt_claude.log` | Everything shown in the terminal, with your answers. Later runs in the same folder are added at its end, each with the date and the command. Keys pressed in the plot window are not in it |

The `.dat` file starts like this:

```
# SN2026ahvu   SALT/RSS   UT 2026-11-09
# reduced 2026-12-30 23:27 UTC by user@computer with rusalt_claude 1.3
#
# wavelength_air_Ang flux_erg/cm2/s/Ang uncertainty_erg/cm2/s/Ang
3496.9542  4.8469E-14  1.3330E-15
```

`np.loadtxt` skips these lines. To also read the names of the columns, use
`np.genfromtxt(file, names=True, skip_header=3)`, or in astropy
`ascii.read(file, format='commented_header', header_start=-1)`.

Wavelengths are in Angstroms, in air, and corrected for the barycentric velocity. In the FITS
files the wavelength of pixel `i`, counted from 1, is `CRVAL1 + (i - 1) * CDELT1`.

Standard stars have no finished spectrum. Their curves and [plot](#the-plot-of-a-standard-star) are saved
[for other nights](#standard-stars-from-other-nights).

### The plot of the finished spectrum

The spectrum is black and its [uncertainty](#uncertainty) (1 sigma) is blue: as a line at the
bottom, and as a band around the spectrum. The flux axis always has zero, and the wavelength axis
ends at multiples of 100 A. The bands marked with a circled plus are the strongest telluric
absorption, which was corrected.

The summary above it is from the headers. What a header does not have is left out. For a
spectrum that combines several exposures:

| In the summary | Meaning |
| --- | --- |
| Date in the title | The UT date on which the first exposure started. After midnight UT it is one day later than the night in the file name |
| RA, Dec | Of the target, not of where the telescope pointed |
| Position angle | Of the slit, for the exposure with the smallest grating angle |
| Observed (UTC) | From the start of the first exposure to the end of the last one |
| MJD-OBS | Average of the times at which the exposures started, as in the header |
| Exposure | The total, and the number of exposures with their average length, or each length if they differ |
| Airmass | Average over the exposures |
| Signal/noise | The median over the spectrum, for one [resolution element](#resolution-and-signal-to-noise) |
| Resolving power | The wavelength divided by the resolution: the smallest and the largest, with the approximate wavelengths where they are. It increases with wavelength, because the resolution in A is nearly the same everywhere |
| Grating angles | All that were combined. `(2x)` means that there were two exposures at this angle |
| Sampling | The step in wavelength from one pixel of the spectrum to the next. These are binned pixels, and the binning is in brackets: in wavelength, and along the slit |
| Resolution | The [FWHM of the sky lines](#resolution-and-signal-to-noise): the smallest and the largest, if the exposures differ |
| reduced (above the plot) | When the finished spectrum was saved, in UTC, by whom (user@computer), and the version of the pipeline. It stays the same if you only make the plot again. Versions before 1.3 did not record it |

To make the plot again, or for a night that you reduced with an earlier version, run
`rusalt_claude.py --stages plot` in the folder of the night. This takes a few seconds, does
not start IRAF, and changes nothing else.

#### Resolution and signal to noise

- **The resolution is the median FWHM of the sky lines** in each exposure, measured in the sky
  that `apall` subtracted. They went through the same slit at the same time as the target. Below
  5200 A there are no usable sky lines, so there it is the width from the rest of that
  exposure. In our data the lines of the arc agree with this to about 6%.
- **Sky lines fill the slit, and a star may not.** If the seeing is better than the slit is wide,
  the resolution for the star is better than this. In a slit wider than 2 arcsec, such as that
  of most standard stars, it is given as a limit (`≤`), and the signal to noise ratio is per
  that many A.
- **The signal to noise ratio is not simply that of a pixel times the square root of the
  number of pixels**, because only the noise averages out over a resolution element. The rest of
  the [uncertainty](#uncertainty), mostly fringes in a bright target, is about the same in
  neighbouring pixels and stays. In our test data, this agrees with how much exposures differ
  where they overlap. So for a bright target it is only a little higher than for one pixel, and for
  a faint one, up to 2.7 times with elements of 7 pixels.
- If there are no sky lines to measure, the resolution is left out and the signal to noise ratio
  is per pixel.

#### The plot of a standard star

For a standard star, `final.fits` is plotted with its reference in orange, from the table in
`data/standards/spectroscopic`. Below it is the ratio of the two. The plot is with the star's
curves, such as `standards/20261109.900/LTT7987-SALT-20261109.png`.

- **It is not an independent test of the flux calibration.** The star was calibrated with its
  own curves, which were made to match this reference. So the ratio shows how well the
  smooth curves fit, and whether the exposures were combined well. It says nothing about light
  lost at the slit, clouds or the sky at another time. For a real test, calibrate the star
  with another one, in a copy of the folder of the night:
  `--stages fluxcal,trim,speccombine,telluric,plot --stdfolder ...`. The plot says so, and is
  then in the star's work folder.
- **Each point is an average** over the same wavelengths: the steps of the table, or 25 A if
  those are finer. So narrow lines do not have to match the points in the upper panel.
- **Open points are in the telluric bands** that were corrected in the spectrum. Many
  references, such as that of LTT7987, still have this absorption, so the ratio is above 1
  there. They do not count in the median and the scatter. An arrow is a point off the scale.
- **If the present curves are not in `standards`**, or nothing can be saved there, the plot
  is in the star's work folder.

### Header keywords

The header of the finished spectrum has SALT's keywords for the target, the telescope and the
instrument, and these:

| Keyword | Meaning |
| --- | --- |
| `EXPTIME` | Total exposure time (s) |
| `AIRMASS`, `JD` | Average over the exposures |
| `MJD-OBS`, `DATE-OBS`, `UTC-OBS`, `TIME-OBS` | Average of the times at which the exposures started (UTC) |
| `NCOMBINE` | Number of spectra that were combined: three chips for each exposure |
| `BCV`, `HCV` | Barycentric and heliocentric velocity correction (km/s). `BCV` was applied |
| `GJDN` | The Julian date for which these were calculated: the start of the exposure with the smallest grating angle |
| `DOPCOR01` | Written by IRAF when it applied `BCV` |
| `CLEANED` | Number of pixels that `clean` replaced |
| `HISTORY` | One line for each change by `clean`, with its wavelengths and kind |
| `ERRORS` | Only in `_err.fits`: this file is the uncertainty, not the flux |
| `REDUCED` | When the reduction was finished (UTC) |
| `REDUCER` | Who reduced it: the user name and the computer, as `user@computer` |
| `PIPELINE` | The pipeline and its version, such as `rusalt_claude 1.3` |

These describe one frame. In a combined spectrum they are from the exposure with the smallest
grating angle only, so look in `x1d/` for the others:

| Keyword | Meaning |
| --- | --- |
| `SKYWAVE` | The wavelength correction by `skylines`: `keep`, `shift`, `linear` or `quadratic` |
| `SKYWMIN`, `SKYWMAX` | First and last wavelength at which sky lines were measured (A). Only if corrected |
| `SKYWC0`, `SKYWC1`, `SKYWC2` | The polynomial of the offsets, highest power first. Only if corrected |
| `SLITRESP` | Whether `slitnormalize` corrected for light lost along the slit |
| `WAVESOLN`, `WAVEKEY` | The arc frame, and SALT's name for its wavelength solution, or `our own` |
| `WAVEUPD` | True if our own wavelengths replaced SALT's |
| `WAVEDIFF` | The largest difference between the two (A). Only for the first frame with each arc |

SALT's other keywords that change between exposures, such as `LST-OBS`, `TELALT` and `PA`, are
also from that exposure. The science frames in `rec/` to `fxb/` have two more in their first header:
`NIGHT`, and `CRGENTLE` if the original was used because SALT's cleaning cut into the target.

### Work folder

The files of one object are in `work/<object>`, such as `work/SN2026ahvu`. File names have the
kind of frame, the grating angle, the stage and the number of SALT's frame:
`sci13.25x1d0061c2.fits` is chip 2 of the extracted spectrum of frame 0061, at a grating angle
of 13.25. Arcs start with `arc`.

| In the work folder | Written by | What is in it |
| --- | --- | --- |
| `rec/` | `sorting` | The frames with wavelengths, with extensions `SCI` (counts) and `BPM` (1 for a bad pixel) |
| `wav/` | `skylines` | The same, with the wavelengths you chose |
| `nrm/` | `slitnormalize` | The same, corrected for the slit response |
| `bkg/` | `background` | Without the sky, but with its median added back. The extension `SKY` has what was subtracted |
| `lax/` | `lax` | The same, with the cosmic rays in the extension `CRM`. In `SCI` they have a large negative value |
| `fix/` | `fixpix` | `nrm/` with the cosmic rays replaced. This is what `extract` uses. In the extension `CRM`, 1 is a cosmic ray found by `lax`, and 2 a pixel in which the trace was restored |
| `fxb/` | `fixpix` | `bkg/` with the cosmic rays replaced. This is what `ds9` shows, and `--xsub` uses |
| `database/` | `extract` | The apertures and traces of `apall`: `apfix_*` for spectra, `apnrm_*` for arcs, and `apstart` for where `apall` starts |
| `x1d/` | `extract`, `split1d` | The extracted spectra in counts, one file for each frame and one for each chip |
| `std/` | `stdsensfunc` | Standard stars: the sensitivity curves, as text |
| `flx/` | `fluxcal`, `speccombine` | The flux calibrated chips. `scales.dat` has the numbers by which `speccombine` divides them, in the order of the file names |
| `trm/` | `trim` | The same, without the pixels at the edges |
| `tel/` | `mktelluric` | Standard stars: the telluric correction `telcor.dat` (wavelength, and the fraction of light that gets through) and its uncertainty `telerr.dat` |
| `sci_com.fits` | `speccombine` | The combined spectrum |
| `final.fits` | `telluric` | The same, with the telluric correction |
| `clean.fits` | `clean` | The same, with residuals and spikes removed. The finished spectrum is a copy of this one |
| `sci_com_err.fits`, `final_err.fits`, `clean_err.fits` | the same stages | The uncertainty of each |

The files in `x1d/`, `flx/` and `trm/` have five bands: 1 the optimally weighted spectrum, 2 the
unweighted spectrum, 3 the sky, 4 the uncertainty and 5 the arc. In `flx/` and `trm/` only bands
1 and 4 are calibrated, and the others are in counts. (In Python, which counts from 0, these are
`data[0]` to `data[4]`.) The pipeline expects one
aperture in each frame.

### Plots

The [plot of the finished spectrum](#the-plot-of-the-finished-spectrum) is with the finished files. These
are in the work folder. Those that ask you something are also shown in a window.

| Plot | Written by | What to look for |
| --- | --- | --- |
| `rec/arc*_lines.png` | `sorting` | If there is an arc, for [our own wavelengths](#quicklook-data-wavelengths-from-the-arcs). Top: the arc, with the lines that were identified. Are the strong ones? Bottom: how far they are from the fit. That should have no trend. Grey is beyond the last line, where the wavelengths are less certain |
| `rec/arc*_slit.png` | `sorting` | The same arc along the slit. Left: the curvature of its lines with the fit, and what the fit leaves. Right: three lines in 2D, in the original and the rectified frame, where they should be straight and on the dotted line. Each plot of an arc gives the rms of the lines from the fit, in A |
| `rec/sci*_sky.png` | `sorting` | Only for quicklook data. The same for sky lines in the science frame. They should be straight, but can be a little off the dotted line, because the spectrograph bends between the frame and its arc |
| `rec/sci*_waves.png` | `sorting` | [SALT's wavelengths and our own](#salts-wavelengths-or-our-own). Ours, in blue, should be closer to zero for the lines of the arc (top, and along the slit at the lower left) and for the sky lines (lower right). The rms of both, in A, are of the same lines |
| `rec/sci*_cosmics.png` | `sorting` | Only if SALT's cleaning cut into the target: the spectrum before and after it, and the part of the flux that was removed |
| `wav/sci*.png` | `skylines` | Top: do the sky lines of the frame match the true ones? Bottom: the offsets and the possible corrections. Grey is where nothing was measured, and a red cross is an outlier. The legend gives the rms of the offsets, in A, and what each correction would leave |
| `clean.png` | `clean` | `final.fits` with the numbered changes. Look for real lines among them |

## Standard stars from other nights

The result of every standard star is saved in a `standards` folder, labeled with
the night and the grating (`.900` is PG0900):

```
standards/20261109.900/std/          sensitivity curves, one per angle and chip
standards/20261109.900/tel/          telluric correction
standards/20261109.900/*.png, *.pdf  plot of the star with its reference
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
  `rusalt_claude.py --object LTT7987 --stages savestandard+`.

To reduce a standard star from a night without science data at the same setting,
say where the wavelengths are, with SALT's archive of a science observation from any
night. It does not have to be unpacked or reduced, so you can do the standard star first:

```
rusalt_claude.py standard.tar.bz2 --wavesol ../2026-1-MLT-004.20261109.tar.bz2
```

A product folder, or one `_wr.fits` frame for each setting, works too. The archive or
product folder is best, because it has SALT's own solution, gain corrections and bad
pixels. From a `_wr.fits` frame alone, the solution is worked out from the
header and the chip gaps. For our example night this is within 1.5 A of SALT's
everywhere and 0.3 A typically, and changes the sensitivity by up to 1%.

## Cleaning the final spectrum

The `clean` stage replaces four kinds of defects and leaves `final.fits` as it is:

- **Spikes and dips of a few pixels**, such as missed cosmic rays, anywhere. They
  must be clearly narrower than a line can be with this slit, more than 6 times
  the noise and more than 1.5% of the flux.
- **Wider ones that only one exposure has**, up to about 2.5 times the width of a line. A
  real line is in every exposure. They must be more than 5% of the flux in that exposure and 8
  times the noise. Where there is only one exposure, their edges must be steeper than those
  of any line or blend of lines can be.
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

`--cosmics suggested` uses the original for such frames without asking. This is the
default with `--noninteractive`, and for standard stars. `--cosmics salt` keeps SALT's
frames, and a warning is repeated at the end of the run. The brightest row is taken to be
the target.

If the original is missing, SALT's frame is used in any case. Only a rougher count of
flagged pixels is made then, with a warning if there are too many on the target. A frame
that SALT also flat-fielded cannot be compared, and SALT's is used too.

### Cosmic rays on the trace

A few real cosmic rays hit the target itself. SALT's cleaning replaces such pixels with a
value from their surroundings, which is far too low in the bright middle of the trace. That
leaves a dip in the spectrum that is nearly as wide as a line, so its width does not show that it
is false.

The `fixpix` stage finds these places in the frames. Only a few rows are spoiled, so the other
rows of the trace, and its profile at the wavelengths next to it, tell how much light there
should be. The spoiled pixels get that value. It also removes what is left of a
cosmic ray on the trace. The terminal and the log list the wavelengths. If a dip is not sharp
enough to be repaired here, the `clean` stage can still find it, by
[comparing the exposures](#cleaning-the-final-spectrum), and replaces it by a smooth curve.

Lines of the target or its host galaxy are kept, even if they are only in some of the rows:
a place is only changed if it is sharper than a line, or lines close together, can be. Of the narrow lines that we added
to our test frames, less than 1% were changed. The limits are at the top of `tracerepair.py`.

## Bad pixels

The `sorting` stage interpolates over bad pixels, along the row. SALT's mask is the night's own
`mRSSBpm*.fits`, or the copy of it in `data/bpm`. Some more are listed in
`data/bpm/bad_pixels_additional_2x4.txt`. They are always added:

- **Beside the dead column** near the middle of chip 1 (460 and parts of 459 and 462, counted
  from 0). SALT masks the dead column, but its neighbours are 3 to 16% too bright.
- **Single pixels and short pieces of columns** that differ by more than 20% from their
  neighbours, or 10% next to one of those.

A pixel is only listed if it was bad in the science frames of all three nights that were compared
(20261103, 20261109 and 20261221), at different grating angles. The chip gaps and the slit
ends were not searched. In SALT's `_wr` frames these pixels are replaced after the
fact, together with those that SALT filled in from them.

The list was measured in frames binned 2x4. For 2x1 and 2x2 the rows are scaled, but that was
not tested.

## Checking the wavelengths with sky lines

The `skylines` stage, right after `sorting`, compares each science frame with a
night-sky spectrum in pieces 150 A wide. It prints the offsets (measured minus
true wavelength) and their rms, all in Angstroms, shows a plot, suggests a choice
and asks for yours:

- `keep`: the wavelengths of the `sorting` stage.
- `shift`: remove the average offset.
- `linear` or `quadratic`: remove an offset that changes with wavelength.

**With 6 or more good pieces it suggests `linear`**, also when the offsets are small.
With fewer, a line is less certain. Then it suggests `keep` when the offsets are
below a tenth of a line width (about 0.6 A for a 1.5" slit with PG0900), and
otherwise `shift`, or `linear` if that is clearly better. It never suggests
`quadratic`, but you can choose it if the plot shows a clear bend.

Press Return to accept the suggestion. The choice can also be given with
`--skylines`; with `--noninteractive` the default is `suggested`.

- **Strong outliers are ignored.** A piece is one if it is more than 5 times the
  scatter, and more than a tenth of a line width, away from a smooth curve through
  the others. It is marked in the list and with a red cross in the plot, and is not
  used for the suggestion or the correction. With fewer than 6 pieces this cannot be
  judged.
- **To change your mind**, run `--stages skylines+`. Those of `sorting` stay in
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

## SALT's wavelengths or our own

SALT's archive has a wavelength solution, and the arcs from which it was made. With each arc we
also [work out our own](#quicklook-data-wavelengths-from-the-arcs), and `sorting` compares the two. If they differ by more than
1 A anywhere, it shows the differences and a [plot](#plots), and asks which to use:

- `ours`: our own. This is suggested, unless our solution is
  [doubtful](#quicklook-data-wavelengths-from-the-arcs), or the sky lines in the science frame fit SALT's better. (The
  spectrograph bends between a frame and its arc, which moves all lines. This shift is the same for
  both, and is ignored.)
- `salt`: SALT's.

With `--wavelengths` you give the answer in advance. With `--noninteractive`, and for standard stars, the suggestion
is followed. The header says what was done, in `WAVEKEY`, `WAVEUPD` and `WAVEDIFF`.

**Why ours?** For PG0900, we compared them on 20261103, 20261109 and 20261221:

- **At the slit ends**, SALT's wavelengths are up to 4 A off, because it takes the curvature of the slit to
  be the same at all wavelengths. This is seen in the lines of the arcs, and in the sky lines
  of all 20 frames.
- **Below 4000 A** at 13.25 degrees, SALT's are too red. Moonlight on 20261221 shows the
  absorption lines of the Sun: they were 2.5 A off at 3640 A and 1.5 A at 3800 A with SALT's, and at most
  0.3 A from 3560 to 4600 A with ours. The hydrogen lines near 3835 and 3889 A of the standard stars LTT7987 and
  EG21 agree with that. Below 3560 A there is no check.
- **At the target**, near the middle of the slit, they are the same within a few tenths of an A elsewhere.
  The flux of SN2026ahvu changes by less than 1% at most wavelengths above 3900 A.

**What it needs:** the original frame of SALT's arc (`mbxgpP*.fits`), which is in the archive. Without
it, SALT's wavelengths are used. With SALT's `_wr` frames, the change means that they are interpolated
once more, which makes them a little smoother. The original frames are only interpolated once.

A standard star with `--wavesol` gets the same comparison, if that is an archive or has the arcs.
Archives that version 1.1 unpacked for `--wavesol` do not have them: delete their folder to unpack them again.

## Quicklook data: wavelengths from the arcs

During a night, SALT's quick reduction gives frames such as `mbxgpP202612210067.fits`
without wavelengths. Put them in the folder of the night together with their arcs, and start
the pipeline as usual ([example](TUTORIAL.md#4-a-quicklook-during-the-night)). No option is
needed: if SALT has no solution for the night, `sorting` works it out from the arc with the same
setting, or the closest one if there are more. It asks nothing:

1. **First guess:** the grating equation and the optics of the camera give the wavelengths from
   the header alone, within about 4 A. No other night is needed. For PG0700, PG0900,
   PG1300 and PG2300 the numbers in it were fitted to SALT's solutions of November 2026. For
   another grating, a solution at the same setting from another night is tried first, if you give
   one with `--wavesol`.
2. **Lines:** the guess is shifted until the lines of the arc fall on those in the list of
   its lamp (`data/lines`, from PySALT), and a smooth correction is fitted to them.
3. **Slit:** the same lines are followed along the slit for its curvature. This is allowed to
   change with wavelength, which SALT's solutions do not have.

SALT fills the chip gaps in these frames with interpolated values. They are masked, as always.

**When not to trust it.** A warning is printed, and repeated at the end, if there are few lines, if
they scatter by more than 0.4 pixels, cover less than 60% of the frame or fit the lamp poorly, or
if the result is more than 10 A from the first guess. Look at the [plots](#plots) then. The
frame is still used. If no solution is found at all, the frame is skipped.

**How good it is.** For the eight arcs of 20261103 and 20261109, with PG0900:

- Between the first and last line, and above 4000 A, the wavelengths in the central row are within
  0.3 A of SALT's at most places. The largest difference is 1.4 A, at the bluest xenon line.
- At the slit ends SALT's are up to 3.7 A different. Sky lines above 4500 A in the science frames
  are up to 4.4 A off with SALT's solution, and up to 2.2 A with ours. The median is 0.7 A
  with SALT's and 0.4 A with ours, over the whole slit.
- Below 4000 A at 13.25 degrees, ours is bluer: by 1 to 2 A near 3750 A, and 5 A at 3500 A, where
  there are no lines. SALT uses a line at 3799.4 A that seems
  to be at 3797.9 A: with SALT's solution, six other argon lines from 3650 to 3864 A
  are 1 to 3 A off.
- SN2026ahvu, reduced both ways, has the same flux to 0.2% at most wavelengths.

The other gratings were only tested with simulated arcs. Without lines, the wavelengths come from
the model: for example below 6000 A with a neon lamp and PG0700.

## How the standard star gets its wavelengths

The standard gets the wavelengths of the science frame taken at the same setting,
because both use the same solution. It is not corrected with sky lines: its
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

## Source files

| File | What it does |
| --- | --- |
| `rusalt_claude.py` | The stages, listed at the top with the folders they write |
| `inputs.py` | Finds the frames in an archive, a folder or a list of files |
| `saltwave.py` | Reads and applies SALT's wavelength solutions |
| `arcwave.py` | Works out a wavelength solution from an arc |
| `wavecheck.py` | Compares SALT's wavelength solution with our own |
| `skywave.py` | Compares wavelengths with sky lines and corrects them |
| `slitlight.py` | Measures the light lost along the slit from sky lines |
| `slitobjects.py` | Finds the objects on the slit, and [chooses the target](#is-it-the-right-object) |
| `cosmics.py` | Checks SALT's cosmic ray cleaning |
| `tracerepair.py` | [Restores the trace](#cosmic-rays-on-the-trace) where a cosmic ray was replaced badly |
| `cleaning.py` | Removes residuals and spikes from the final spectrum |
| `finalplot.py` | Plots the finished spectrum, with a summary of the observation |
| `irafwindow.py` | Keeps PyRAF's window from ignoring the keyboard |
| `scaling.py` | Matches the spectra before they are combined |
| `uncertainty.py` | The uncertainty of the combined spectrum |
| `saltcal.py` | Sensitivity curves and flux calibration, from PySALT |
| `runlog.py` | Keeps the log file, and wraps long messages in the terminal at 72 columns |
| `standards.py` | Saves standard stars and finds the best one for a target |
| `cleanup2d.py` | A separate command, which [deletes the 2D frames](#freeing-disk-space) of finished reductions |
| `install.sh`, `install/` | Install the environment and the programs that conda does not have |
| `data/` | Standard stars, extinction curve, sky spectrum, lines of the arc lamps and bad pixels |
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

Tested one by one on SN2026ahvu and LTT7987. Together, all but the last change the flux
by less than 2% above 3700 A and up to 4% below that.

- **Errors were written into the wrong band.** `fluxcal` put the calibrated errors in
  the sky band (2), so `speccombine` scaled the spectra with errors in counts. They
  are now in band 3. Band 2 keeps the sky, in counts.
- **The rows for the sky fit were fixed** at 52-949, which only suits 4-pixel spatial
  binning. They now follow the binning.
- **Flux below -1e-17 was left out** when combining, which made faint targets too
  bright where the sky is bright.
- **Errors were treated as variances** when smoothing the sensitivity curve.
- **The flux turned down at the blue end.** The sensitivity curves were saved without
  their 40 points at each end, and their last value was used from there on. That made the
  flux at 3500-3540 A up to 20% too low, and other ends of chips wrong by up to 5%. The
  whole curve is now saved. Curves that were saved without their ends still work: they
  are continued with the same slope.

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
folder to also compare our rectified arcs and our own solutions with SALT's.

## Notes and caveats

**What it has been tested with.** So far this is only a small part of what RSS can do. With
anything else, check the [plots](#plots) and the finished spectrum with more care:

- **Grating and slit:** only the PG0900 grating, with the 1.5 arcsec longslit for the science
  target and a wide longslit for standard stars (4 arcsec for LTT7987). The grating angles were
  13.25, 15.125, 20 and 21.125 degrees. For other gratings,
  [our own wavelengths](#quicklook-data-wavelengths-from-the-arcs) were only tested with simulated
  arcs. The real arcs were of argon, neon and xenon.
- **Targets:** one fairly bright supernova on three nights (SN2026ahvu, in November and December
  2026), and two standard stars (LTT7987 and EG21). [Faint targets](#matching-the-spectra-before-they-are-combined),
  down to V about 22, were only tested in simulations.
- **Binning:** 2x4 (wavelength x slit). The binning in wavelength has to be 2: the pipeline stops
  with any other. Other binnings along the slit should work, but were not tested.
- **Computers:** Linux, and one Mac with Apple Silicon. It has not been tried on a Mac with Intel.

**What it does not do:**

- **Only longslit spectra.** Multi-object masks and spectropolarimetry are not supported, and the
  pipeline does not check for them.
- **One object for each frame.** For a second object on the slit, such as the host galaxy, reduce
  the frames again in another folder and [choose it](#is-it-the-right-object) in `apall`.
- **No flat fields.** The fringes in the red stay in the spectrum. If SALT flat-fielded the
  science frames, the [standard star](#how-the-standard-star-gets-its-wavelengths) does not get the
  same flat, and a warning is printed.
- **The water band at 8100-8370 A** is not in the telluric correction.

**How far to trust the result:**

- **The absolute flux is uncertain.** The part of the mirror that SALT uses changes during an
  observation, and light is lost at the slit. Expect the flux calibration to be right to 5% at best. In our one
  test with two standard stars, from different nights, the level differed by 9% and the shape by
  about 4%. If the level matters, scale the spectrum to photometry. The [uncertainty](#uncertainty)
  does not include this.
- **The wavelengths are least certain in the far blue.** There are no usable sky lines below 5200 A,
  and at 13.25 degrees nothing to check the wavelengths with below 3560 A.
- **`--noninteractive` can extract the wrong object**, because it takes the one nearest row 500.
  Look at the [warnings](#is-it-the-right-object) at the end of the run.
- **`clean` can remove a real narrow line** on top of a sky line or a telluric band. Compare with
  `final.fits` if [such a line](#cleaning-the-final-spectrum) matters.

## Future updates being considered

These are ideas and not promises, and have no dates.

- **Tests with other gratings, slits and binnings**, and with real faint targets.
- **Flat fields**, also for the standard star, to reduce the fringes in the red.
- **A telluric correction for the water band** at 8100-8370 A.
- **Several objects from the same frames**, such as a supernova and its host galaxy.
- **A version without IRAF**, only with Python packages such as astropy.
- **SALT/RSS in [PypeIt](https://pypeit.readthedocs.io/en/stable/)**, in the very long term. A first
  prototype exists. This could make a separate version without IRAF unnecessary.

If you try the pipeline with another setup, or find a problem, please
[open an issue](https://github.com/RutgersSN/rusalt-claude/issues).

## Version History

This `rusalt_claude` pipeline is based on the original [rusalt](https://github.com/cmccully/rusalt)
written by Curtis McCully. It was based on tools in [PySALT](https://doi.org/10.1117/12.857000), written
by Steve Crawford, et al. The `rusalt` pipeline was heavily modified and updated by Viraj Pandya, 
Youssef Eweis, Yssavo Camacho-Neves, and Saurabh W. Jha, with 
[updated versions](https://github.com/RutgersSN/RuSalt) culminating in `rusaltF.py` that formed the
basis of `rusalt_claude`.

### Version 1.3.1 (2027 January 2)

By Saurabh W. Jha and Claude Opus 5.6. The reductions themselves are the same as in version 1.3.
The changes:

- **Southern declinations have a real minus sign on the plots**, instead of a hyphen. The headers
  and the `.dat` file are unchanged.
- **The README has [notes and caveats](#notes-and-caveats)**, and
  [future updates being considered](#future-updates-being-considered).
- **The [tests](#tests) compare our wavelengths with SALT's only where our arc has lines**, and one
  has slightly wider limits. Two of them failed on data of 2026 November 3, where SALT's own
  solution is off by up to about 2 A.

### Version 1.3 (2026 December 30)

By Saurabh W. Jha and Claude Opus 5.6. The changes from version 1.2:

- **The object nearest row 500 is extracted**, and not the brightest one, which can be the
  alignment star. You can still [choose another](#is-it-the-right-object) in `apall`. The first
  question of `apall` is now `Recenter apertures?` instead of `Find apertures?`. Standard stars
  are extracted as before.
- **A saved aperture is kept exactly as you left it** when you repeat `extract`. Before, `apall`
  centered and resized it again, which could move it from the target to the alignment star
  if you [traced that star](#a-faint-target-trace-the-alignment-star).
- **Narrow dips from cosmic rays on the target are repaired** in the 2D frames, by the `fixpix`
  stage. [They came from SALT's cleaning](#cosmic-rays-on-the-trace), and were too wide for the
  `clean` stage. It now also finds wide spikes and dips, by
  [comparing the exposures](#cleaning-the-final-spectrum). To repair an earlier reduction, repeat it from `fixpix+`.
- **`cleanup2d.py`** [frees disk space](#freeing-disk-space), by deleting the 2D frames of
  finished reductions. `install.sh` adds the command to the environment.
- **`install.sh` only uses conda-forge.** With a new Miniconda or Anaconda, it no longer asks to
  accept the terms of Anaconda's own channel, or stops there.
- **`install.sh` shows that it is still running** while it builds or downloads something.
- **The rms of the wavelengths, in A, is on their plots**: for SALT's solution and ours, and for
  each correction with the sky lines.
- **The mouse pointer is no longer pulled out of the plot window** of `apall`. This happened
  after a zoom that left the aperture outside the plot, and again each time the window came
  to the front, so that clicks missed it.
- **`linear` is suggested for the sky lines** whenever [6 or more pieces](#checking-the-wavelengths-with-sky-lines)
  could be measured. Before, it was `keep` if the offsets were below about 0.6 A, and sometimes
  `quadratic`. If you accept it, the wavelengths of such frames change, by up to
  0.8 A in our test data. `--noninteractive` now also uses the
  suggestion, which moves the wavelengths of these data by up to 1.3 A. Before, it always kept
  them; `--skylines keep` still does.
- **A [plot of the finished spectrum](#the-plot-of-the-finished-spectrum)**, as PNG and PDF, with
  its uncertainty and a summary of the observation, with the
  [resolution](#resolution-and-signal-to-noise). A standard star is
  [compared with its reference](#the-plot-of-a-standard-star). The new last stage `plot` makes it. For
  nights that are already reduced, use `--stages plot`. The plot also shows when and by whom the
  spectrum was reduced, and with which version. This is also in the header of the FITS files
  (`REDUCED`, `REDUCER` and `PIPELINE`) and at the top of the `.dat` file, where the names of
  the columns are now in the fourth line, just above the data.
- **The [tutorial](TUTORIAL.md)** says that a quicklook is for
  [during the night](TUTORIAL.md#4-a-quicklook-during-the-night), and how to free disk space.

### Version 1.2 (2026 December 30)

By Saurabh W. Jha and Claude Opus 5.6. The main changes from version 1.1:

- **Work folders have the name of the object**, such as `work/SN2026ahvu`. The date is only
  added for a second night in the same place. Folders of versions 1.0 and 1.1 can still be
  used.
- **A folder for each night** is recommended (see [Run](#run)).
- **Reference tables** of all [stages](#stages), [options](#options) and
  [output files](#output-files) are in this README, and `--help` describes each stage.
- **A warning if the wrong star may be extracted**: when there is more than one bright object
  on the slit, or when the extracted one is [far from the usual row](#is-it-the-right-object).
- **`--wavesol` with an archive** now also uses its list of bad pixels, as it did with a folder.
- **[Our own wavelengths](#salts-wavelengths-or-our-own)** can replace SALT's, which are a few A off at the ends of the
  slit and below 4000 A. You are asked, with a plot. **With `--noninteractive` this is now the
  default.** `--wavelengths salt` gives the old result.
- **False dips from SALT's cosmic ray cleaning** are now also avoided with `--noninteractive`:
  if it cut into the target, the original frame is used. `--cosmics salt` gives the old result.
- **[Quicklook data](#quicklook-data-wavelengths-from-the-arcs)**, which SALT has not wavelength
  calibrated yet, can be reduced. The wavelengths are worked out from the arcs without
  questions, with plots to check them. (The old `--fastred` is not needed.)
- **Bright targets** are recognized by the `lax` stage, which then uses the limits of `--bright`.
- **The bad pixels** of frames binned 2x4 are known without SALT's `mRSSBpm2x4.fits`.
- **More bad pixels are replaced** than those in SALT's mask. The most visible ones are on both
  sides of a dead column. They left a false spike in a target near the middle of the slit, at
  3955 A for PG0900 at 13.25 degrees. See [Bad pixels](#bad-pixels).
- **The false drop in flux at the blue end is fixed.** Versions 1.0 and 1.1, and
  `rusaltF.py`, made the flux at 3500-3540 A up to 21% too low. Standard stars that were
  saved by them can still be used: with them, the flux there is right to about 4%.
- **Long messages** are wrapped at 72 columns, in the terminal and in the log.
- **A [tutorial](TUTORIAL.md)** with four example nights.

### Version 1.1 (2026 December 29)

By Saurabh W. Jha and Claude Opus 5.6. The main changes from version 1.0:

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

The first public version, by Saurabh W. Jha and Claude Opus 5.6. The main changes from `rusaltF.py`:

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
