#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Build IRAF in the active conda environment (5 to 10 minutes).
#
# Another IRAF on this computer is not touched. While the environment is active,
# the variable iraf points to this one; conda deactivate restores the old value.
set -e
version=2.18.2
root=$CONDA_PREFIX/lib/iraf
source "$(dirname "$0")/fetch"

# The settings of the environment, for sh and for csh. The setup.sh of another IRAF
# sets many variables, puts ~/.iraf/bin first in PATH and can alias xgterm, so set
# those aside until conda deactivate. (~/.iraf/bin goes to the end of PATH.)
mkdir -p "$CONDA_PREFIX"/etc/conda/{activate,deactivate}.d
cat > "$CONDA_PREFIX/etc/conda/activate.d/iraf.sh" <<'END'
for _v in iraf IRAFARCH arch \
    hlib hbin host F77 F2C MACH IRAF_VERSION XC_CFLAGS HSI_CF HSI_FF \
    HSI_LF HSI_XF HSI_LIBS HSI_LFLAGS HSI_F77LIBS HSI_OSLIBS; do
    eval "if [ -n \"\${$_v+set}\" ]; then export _RUSALT_OLD_$_v=\"\$$_v\"; fi"
    unset $_v
done
export iraf="$CONDA_PREFIX/lib/iraf/"
# Without this, PyRAF takes the name that another IRAF left in ~/.iraf/arch
_v=$(readlink "$CONDA_PREFIX/lib/iraf/bin" || true)
case $_v in bin.*) export IRAFARCH="${_v#bin.}" ;; esac
case ":$PATH:" in
*":$HOME/.iraf/bin:"*)
    PATH=$(printf %s "$PATH" | tr : '\n' | grep -vxF "$HOME/.iraf/bin" | tr '\n' :)
    export PATH="${PATH%:}:$HOME/.iraf/bin" ;;
esac
if alias xgterm > /dev/null 2>&1; then
    _RUSALT_OLD_ALIAS=$(alias xgterm)
    unalias xgterm
fi
unset _v
END
cat > "$CONDA_PREFIX/etc/conda/deactivate.d/iraf.sh" <<'END'
for _v in iraf IRAFARCH arch \
    hlib hbin host F77 F2C MACH IRAF_VERSION XC_CFLAGS HSI_CF HSI_FF \
    HSI_LF HSI_XF HSI_LIBS HSI_LFLAGS HSI_F77LIBS HSI_OSLIBS; do
    unset $_v
    eval "if [ -n \"\${_RUSALT_OLD_$_v+set}\" ]; then export $_v=\"\$_RUSALT_OLD_$_v\"; fi"
    unset _RUSALT_OLD_$_v
done
if [ -n "${_RUSALT_OLD_ALIAS:-}" ]; then
    eval "alias ${_RUSALT_OLD_ALIAS#alias }"
    unset _RUSALT_OLD_ALIAS
fi
unset _v
END
cat > "$CONDA_PREFIX/etc/conda/activate.d/iraf.csh" <<'END'
foreach _v (iraf IRAFARCH arch \
    hlib hbin host F77 F2C MACH IRAF_VERSION XC_CFLAGS HSI_CF HSI_FF \
    HSI_LF HSI_XF HSI_LIBS HSI_LFLAGS HSI_F77LIBS HSI_OSLIBS)
    printenv $_v > /dev/null
    if ($status == 0) then
        setenv _RUSALT_OLD_$_v "`printenv $_v`"
        unsetenv $_v
    endif
end
setenv iraf "$CONDA_PREFIX/lib/iraf/"
set _v = "`readlink $CONDA_PREFIX:q/lib/iraf/bin`"
if ("$_v" =~ bin.*) setenv IRAFARCH "$_v:e"
set _v = ()
foreach _d ($path:q)
    if ("$_d" != "$HOME/.iraf/bin") set _v = ($_v:q $_d:q)
end
if ($#_v != $#path) set path = ($_v:q $HOME:q/.iraf/bin)
unset _d
unalias xgterm
unset _v
END
cat > "$CONDA_PREFIX/etc/conda/deactivate.d/iraf.csh" <<'END'
foreach _v (iraf IRAFARCH arch \
    hlib hbin host F77 F2C MACH IRAF_VERSION XC_CFLAGS HSI_CF HSI_FF \
    HSI_LF HSI_XF HSI_LIBS HSI_LFLAGS HSI_F77LIBS HSI_OSLIBS)
    unsetenv $_v
    printenv _RUSALT_OLD_$_v > /dev/null
    if ($status == 0) then
        setenv $_v "`printenv _RUSALT_OLD_$_v`"
        unsetenv _RUSALT_OLD_$_v
    endif
end
unset _v
END

if [ -e "$root/.version-$version" ]; then
    echo "IRAF $version is already there"
    exit 0
fi

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
fetch iraf.tar.gz a2ae5ab3f72262f6145f5b187d8cb0793beb0ee3fc1180d4f843c747749c89ef \
    https://github.com/iraf-community/iraf/archive/refs/tags/v$version.tar.gz
tar xzf iraf.tar.gz
cd iraf-$version

# Keep the build away from the settings and login.cl of another IRAF
unset iraf IRAFARCH arch CFLAGS CPPFLAGS LDFLAGS
export CC=cc HOME=$work/home
mkdir "$HOME"
if [ "$(uname)" = Linux ]; then
    export CPPFLAGS="-I$CONDA_PREFIX/include"
    export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
fi
echo "Building IRAF $version. This takes 5 to 10 minutes"
log=${TMPDIR:-/tmp}/rusalt_iraf_build.log
build() { make && make install DESTDIR="$work/stage" prefix="$CONDA_PREFIX"; }
if ! with_progress "$log" build; then
    tail -20 "$log"
    echo "Building IRAF failed. The whole output is in $log"
    exit 1
fi
rm -rf "$root"
cp -a "$work/stage$CONDA_PREFIX/." "$CONDA_PREFIX/"
touch "$root/.version-$version"
rm -f "$log"
echo "Installed IRAF $version in $root"
