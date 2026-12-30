# Licenses of the other programs and data

The pipeline itself has the MIT license, in `../LICENSE`. These are bundled here, or in the binary version, and keep their own licenses:

| What | Where | License |
| --- | --- | --- |
| Parts of PySALT | `saltcal.py`, `data/` (also the line lists in `data/lines`) | BSD, `../LICENSE.pysalt` |
| Sky spectrum of PypeIt | `data/sky` | BSD, `../LICENSE.pypeit` |
| Layout widget of Xaw3d | `install/xaw3d-layout` | MIT X Consortium, at the top of its files |
| SNID 5.0 | `install/snid`, binary version | GPL 3 or later, `gpl-3.0.txt` in the source archive |
| Super-SNID templates | `install/snid` | CC0 1.0, https://github.com/dkjmagill/QUB-SNID-Templates |
| IRAF 2.18.2 | binary version | IRAF license, in `x11iraf.txt` |
| xgterm (x11iraf 2.2) | binary version | `x11iraf.txt`, `x11iraf-nonfree.txt` |
| RVSAO 2.8.5 | binary version | `rvsao.txt` |
| PyRAF 2.2.4 | binary version | BSD, inside its wheel |

The standard star tables in `data/standards` are from ESO
(ftp://ftp.eso.org/pub/stecf/standards/hststan/).

The bad pixel mask in `data/bpm` is the one that SALT delivers with its data.

`install.sh` downloads everything else from its own web site.
