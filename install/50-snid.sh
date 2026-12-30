#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Install SNID 5.0 (Blondin & Tonry 2007) into the active conda environment,
# with the extended template set (768 templates).
#
# Needs pgplot (conda-forge) in the environment. gfortran is only used here, from
# a temporary environment of its own: conda's gfortran brings its own cc and
# would take the place of the system's compiler in the pipeline's environment.
#
#   $CONDA_PREFIX/bin/{snid,logwave,plotlnw}
#   $CONDA_PREFIX/share/snid/{templates,doc,test}
set -euo pipefail

: "${CONDA_PREFIX:?activate the conda environment first}"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
share="$CONDA_PREFIX/share/snid"
source "$here/progress"

if [ -x "$CONDA_PREFIX/bin/snid" ] && [ -s "$share/templates/templist" ]; then
    echo "SNID is already installed in $CONDA_PREFIX"
    exit 0
fi

build=$(mktemp -d "${TMPDIR:-/tmp}/snid.XXXXXX")
trap 'rm -rf "$build"' EXIT
tar xzf "$here/snid/snid-5.0-source.tar.gz" -C "$build"
src="$build/snid-5.0"
chmod -R u+w "$src"               # the packed files are read-only

if [ ! -x "$CONDA_PREFIX/bin/snid" ]; then      # it can be there from 05-prebuilt.sh
# SNID has its template directory compiled in. Let it use the variable SNID_TEMPLATES
# instead, which is set below while the environment is active, so that the program
# does not depend on the folder of the environment.
python - "$src/source/snidmore.f" <<'PY'
import re, sys
text = open(sys.argv[1], encoding="latin-1").read()
text, n = re.subn(r"(?m)^      tempdir='.*'$",
                  "      call getenv('SNID_TEMPLATES', tempdir)", text)
if n != 1:
    sys.exit("SNID: could not set the template directory in snidmore.f")
open(sys.argv[1], "w", encoding="latin-1").write(text)
PY

lib="$CONDA_PREFIX/lib"
origin='$$ORIGIN'                 # the folder of the program ($$ is for make)
if [ "$(uname)" = Darwin ]; then origin=@loader_path; fi
conda=${CONDA_EXE:-${MAMBA_EXE:-conda}}
echo "Getting a Fortran compiler, only to build SNID"
with_progress "" "$conda" create -y -q -p "$build/fortran" -c conda-forge --override-channels gfortran make
if [ "$(uname)" = Darwin ]; then
    SDKROOT=$(xcrun --show-sdk-path)
    export SDKROOT
fi
echo "Building SNID"
with_progress "" "$conda" run -p "$build/fortran" make -C "$src" snid logwave plotlnw \
    FC="gfortran" \
    FFLAGS="-O -fno-automatic -fallow-argument-mismatch -Wl,-rpath,'$origin/../lib'" \
    XLIBS="-L$lib -lX11" \
    PGLIBS="-L$lib -lpgplot -lpng -lz"
fi

# Templates first and programs last, so a failed install is not taken as done.
mkdir -p "$share" "$CONDA_PREFIX/bin"
tar xzf "$here/snid/snid-5.0-templates.tar.gz" -C "$share"
cp -R "$src/doc" "$src/test" "$src/gpl-3.0.txt" "$share/"

# PGPLOT finds its font file through PGPLOT_DIR. Set it only while the
# environment is active, and put back any earlier value afterwards.
act="$CONDA_PREFIX/etc/conda/activate.d"
deact="$CONDA_PREFIX/etc/conda/deactivate.d"
mkdir -p "$act" "$deact"
cat > "$act/snid-pgplot.sh" <<'SH'
if [ -n "${PGPLOT_DIR+x}" ]; then export _SNID_OLD_PGPLOT_DIR="$PGPLOT_DIR"; fi
export PGPLOT_DIR="$CONDA_PREFIX/share/pgplot"
export SNID_TEMPLATES="$CONDA_PREFIX/share/snid/templates/"
SH
cat > "$deact/snid-pgplot.sh" <<'SH'
if [ -n "${_SNID_OLD_PGPLOT_DIR+x}" ]; then
    export PGPLOT_DIR="$_SNID_OLD_PGPLOT_DIR"
    unset _SNID_OLD_PGPLOT_DIR
else
    unset PGPLOT_DIR
fi
unset SNID_TEMPLATES
SH
cat > "$act/snid-pgplot.csh" <<'SH'
if ( $?PGPLOT_DIR ) then
    setenv _SNID_OLD_PGPLOT_DIR "$PGPLOT_DIR"
endif
setenv PGPLOT_DIR "$CONDA_PREFIX/share/pgplot"
setenv SNID_TEMPLATES "$CONDA_PREFIX/share/snid/templates/"
SH
cat > "$deact/snid-pgplot.csh" <<'SH'
if ( $?_SNID_OLD_PGPLOT_DIR ) then
    setenv PGPLOT_DIR "$_SNID_OLD_PGPLOT_DIR"
    unsetenv _SNID_OLD_PGPLOT_DIR
else
    unsetenv PGPLOT_DIR
endif
unsetenv SNID_TEMPLATES
SH

for prog in logwave plotlnw snid; do
    if [ -e "$src/$prog" ]; then
        install -m 755 "$src/$prog" "$CONDA_PREFIX/bin/$prog"
    fi
done
echo "SNID 5.0 installed in $CONDA_PREFIX with $(grep -c . "$share/templates/templist") templates"
