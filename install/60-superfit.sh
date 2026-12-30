#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Install Superfit (NGSF with its web page, https://github.com/dahowell/WebSuperfit)
# and its template bank into the active conda environment.
#
# Needs in the environment: dash, dash-bootstrap-components, extinction,
# pandas (conda-forge) and PyAstronomy (pip).
#
#   $CONDA_PREFIX/bin/{superfit,superfit-gui}
#   $CONDA_PREFIX/share/superfit/{NGSF,GUISuperfit}
set -euo pipefail

: "${CONDA_PREFIX:?activate the conda environment first}"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
share="$CONDA_PREFIX/share/superfit"
commit=13d7997ea3d96e5a654433625a2358cee6955466
source "$here/progress"

if [ -x "$CONDA_PREFIX/bin/superfit" ] && [ -d "$share/NGSF/bank" ]; then
    echo "Superfit is already installed in $CONDA_PREFIX"
    exit 0
fi

build=$(mktemp -d "${TMPDIR:-/tmp}/superfit.XXXXXX")
trap 'rm -rf "$build"' EXIT
echo "Downloading Superfit"
with_progress "$build/superfit.tar.gz" curl -fL --retry 3 -sS -o "$build/superfit.tar.gz" \
    "https://codeload.github.com/dahowell/WebSuperfit/tar.gz/$commit"
tar xzf "$build/superfit.tar.gz" -C "$build"
src="$build/WebSuperfit-$commit"

# numpy 1.25 and later no longer have np.math
sed -e 's/np\.math\.floor/math.floor/' -e '1s/^/import math\
/' "$src/NGSF/NGSF/Header_Binnings.py" > "$build/fixed.py"
mv "$build/fixed.py" "$src/NGSF/NGSF/Header_Binnings.py"

# pandas 3 hands out read-only arrays, which the extinction package refuses
gui="$src/GUISuperfit/mergedapp/pages/sggui.py"
sed -e 's/extinction\.ccm89(wavelength,/extinction.ccm89(np.array(wavelength),/' "$gui" > "$build/fixed.py"
mv "$build/fixed.py" "$gui"

mkdir -p "$share" "$CONDA_PREFIX/bin"
rm -rf "$share/NGSF" "$share/GUISuperfit"
mv "$src/NGSF" "$src/GUISuperfit" "$share/"
for prog in superfit superfit-gui; do
    { echo "#!$CONDA_PREFIX/bin/python"; cat "$here/superfit/$prog.py"; } > "$build/$prog"
    install -m 755 "$build/$prog" "$CONDA_PREFIX/bin/$prog"
done
echo "Superfit installed in $CONDA_PREFIX: superfit (command line) and superfit-gui (web page)"
