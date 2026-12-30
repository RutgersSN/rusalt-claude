#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Build xgterm, IRAF's graphics terminal, in the active conda environment.
#
# To show its window, a Mac also needs XQuartz. The pipeline itself needs neither.
set -e
version=2.2
here=$(cd "$(dirname "$0")" && pwd)

# Its colors and font
mkdir -p "$CONDA_PREFIX/share/X11/app-defaults"
install -m 644 "$here/XGterm" "$CONDA_PREFIX/share/X11/app-defaults/XGterm"

if [ -x "$CONDA_PREFIX/bin/xgterm" ]; then
    echo "xgterm is already there"
    exit 0
fi
source "$here/fetch"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
fetch x11iraf.tar.gz f5c6e0b56a1f68e8c15a766d8521ec47176c4f4cb3d38e48f142dd0261746f91 \
    https://github.com/iraf-community/x11iraf/archive/refs/tags/v$version.tar.gz
tar xzf x11iraf.tar.gz
cd x11iraf-$version

unset CFLAGS CPPFLAGS LDFLAGS
include=-I$CONDA_PREFIX/include
# The program finds the libraries from its own place ($$ is for make)
origin='$$ORIGIN'
if [ "$(uname)" = Darwin ]; then origin=@loader_path; fi
export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,'$origin/../lib'"

# x11iraf wants the library Xaw3d, which conda-forge does not have for Apple
# Silicon. It only needs one thing that the usual Xaw lacks, the Layout widget, so
# add that from xaw3d-layout/ and use Xaw for the rest.
cp -R "$here/xaw3d-layout" obm/layout
sed -i.orig 's|<X11/Xaw3d/Layout.h>|"layout/Layout.h"|' obm/ObmP.h
sed -i.orig 's/-lXaw3d/-lXaw/' xgterm/Makefile
# and do not mix in the libraries of XQuartz
sed -i.orig '/\/usr\/X11/d' obm/Makefile obm/ObmW/Makefile xgterm/Makefile
(cd obm/layout
 bison -y -d -o laygram.c laygram.y
 flex -o laylex.c laylex.l
 cc -O2 -std=gnu89 -w $include -DLAYOUT -DLayYYsetsource=yysetsource \
    -DLayYYsetdest=yysetdest -DLayYYparse=yyparse -c Layout.c laygram.c laylex.c)

export CFLAGS="-O2 -std=gnu11 -w $include"
options=(CC=cc "TCL_INCLUDE_DIR=$CONDA_PREFIX/include" TCL_LIB=-ltcl8.6)
echo "Building xgterm $version"
build() {
    make "${options[@]}" obm/libobm.a && ar r obm/libobm.a obm/layout/*.o &&
        make -C xgterm "${options[@]}"
}
if ! with_progress build.log build; then
    grep -i 'error' build.log | head -20
    tail -5 build.log
    exit 1
fi

# Programs in the window look up the terminal type "xgterm" with the system's
# ncurses or conda's, which can store it differently, so do it with both. One is
# enough if the other fails. Each writes to its own folder first, so that a crash
# cannot damage what the other one wrote. TERMINFO and TERMINFO_DIRS are unset, because
# conda's tic crashes on a Mac if they name a folder without xterm-r5, as in iTerm2.
share=$CONDA_PREFIX/share/xgterm
mkdir -p "$share/terminfo" "$CONDA_PREFIX/libexec" "$CONDA_PREFIX/share/man/man1"
# The Backspace key sends ^?, which not every ncurses has in its xterm-r5
sed -i.orig 's/use=xterm-r5/kbs=^?, use=xterm-r5/' xgterm/xgterm.terminfo
known=
for tic in /usr/bin/tic "$CONDA_PREFIX/bin/tic"; do
    if [ -x "$tic" ]; then
        rm -rf entry
        mkdir entry
        if (set +e; unset TERMINFO TERMINFO_DIRS
            "$tic" -o entry xgterm/xgterm.terminfo; exit $?) > tic.log 2>&1; then
            cp -R entry/. "$share/terminfo/"
            known=yes
        else
            echo "$tic did not work, which is no problem if the other one does"
        fi
    fi
done
if [ -z "$known" ]; then
    cat tic.log
    echo "The terminal type xgterm could not be stored"
    exit 1
fi
install -m644 xgterm/xgterm.man "$CONDA_PREFIX/share/man/man1/xgterm.1"
install -m755 xgterm/xgterm "$CONDA_PREFIX/libexec/xgterm"
# Without TERM_PROGRAM, the shell in the window does not take it for iTerm2, whose shell
# integration otherwise rings the bell of xgterm at each command
cat > "$CONDA_PREFIX/bin/xgterm" <<END
#!/bin/sh
unset TERM_PROGRAM
export TERMINFO="$share/terminfo"
exec "$CONDA_PREFIX/libexec/xgterm" "\$@"
END
chmod 755 "$CONDA_PREFIX/bin/xgterm"
echo "Installed xgterm $version"
