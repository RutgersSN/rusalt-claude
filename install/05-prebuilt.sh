#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Put the pre-built IRAF, xgterm, RVSAO and SNID in the active conda environment, if
# install.sh has found them for this computer. The scripts after this one then do not
# build them.
set -e
if [ -z "$PREBUILT" ]; then
    echo "No pre-built programs for this computer, so they are built from source"
    exit 0
fi
if [ -d "$CONDA_PREFIX/lib/iraf/extern/rvsao" ] && [ -x "$CONDA_PREFIX/bin/xgterm" ] &&
   [ -x "$CONDA_PREFIX/bin/snid" ]; then
    echo "The programs are already there"
    exit 0
fi
python "$(dirname "$0")/prebuilt.py" unpack "$PREBUILT"
echo "Installed the pre-built IRAF, xgterm, RVSAO and SNID"
