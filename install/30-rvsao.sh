#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Build RVSAO (xcsao, emsao and others) for the IRAF of the active environment.
# In PyRAF or the cl, load it with: rvsao
set -e
version=2.8.5
root=$CONDA_PREFIX/lib/iraf/extern/rvsao
if [ -x "$root/bin/x_rvsao.e" ]; then
    echo "RVSAO is already there"
    exit 0
fi
source "$(dirname "$0")/fetch"
export iraf=$CONDA_PREFIX/lib/iraf/
if [ ! -x "$iraf/unix/bin/mkpkg.e" ]; then
    echo "RVSAO needs the IRAF of this environment, which is missing"
    exit 1
fi
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
fetch rvsao.tar.gz 0ccd06a4ff4ba5a344787406145f1348ba0cfbaf7771e51e0356ce8e93979b1a \
    http://tdc-www.harvard.edu/iraf/rvsao/rvsao-$version.tar.gz \
    http://archive.ubuntu.com/ubuntu/pool/universe/i/iraf-rvsao/iraf-rvsao_$version.orig.tar.gz
tar xzf rvsao.tar.gz
cd rvsao-$version

unset IRAFARCH arch CFLAGS CPPFLAGS LDFLAGS
export CC=cc HOME=$work/home rvsao=$PWD/ PATH=$CONDA_PREFIX/bin:$PATH
mkdir "$HOME"
rm -rf bin bin.*
mkdir bin
# It needs a library of NOAO (the same change as in Debian and Homebrew)
sed -i.orig 's/^\([[:space:]]*!mkpkg\) nrelink/\1 -p noao nrelink/' mkpkg
echo "Building RVSAO $version"
with_progress build.log mkpkg -p rvsao update || true
if [ ! -x bin/x_rvsao.e ]; then
    tail -20 build.log
    exit 1
fi
# On a Mac, the names of the libraries' folders stay in it for debugging. Not needed
if [ "$(uname)" = Darwin ]; then strip -S bin/x_rvsao.e; fi
irafcl -c 'softools' \
    -c 'mkhelpdb helpdir=rvsao$lib/root.hd helpdb=rvsao$lib/helpdb.mip' >> build.log 2>&1 ||
    echo "The help pages of RVSAO could not be indexed"
# IRAF looks for its programs in a folder named after the computer, such as bin.macos64
arch=$(readlink "$iraf/bin" || true)
if [ -n "$arch" ] && [ "$arch" != bin ]; then ln -s bin "$arch"; fi
mkdir -p "$(dirname "$root")"
rm -rf "$root"
rm -f bin/librv.a
cp -a "$PWD" "$root"
echo "Installed RVSAO $version in $root"
