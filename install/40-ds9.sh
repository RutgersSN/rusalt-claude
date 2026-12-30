#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Install ds9 in the active conda environment.
#
# conda-forge has it for Linux. On a Mac it comes from the ds9 web site: the X11
# version if XQuartz is there, and otherwise the Mac version, which works without.
# To change to the X11 version later, install XQuartz, delete bin/ds9 in the
# environment and run install.sh again. Any other ds9 is not touched.
set -e
version=8.7
if [ -x "$CONDA_PREFIX/bin/ds9" ]; then
    echo "ds9 is already there"
    exit 0
fi
if [ "$(uname)" != Darwin ]; then
    "${CONDA_EXE:-conda}" install -y -p "$CONDA_PREFIX" -c conda-forge --override-channels ds9
    exit
fi

source "$(dirname "$0")/fetch"
if [ "$(uname -m)" = arm64 ]; then
    chip=arm64
    sum_x11=16f9401efe673485f95a5543a4ebd5b573ed1f8267a9bcacce263c4367becf1e
    sum_mac=a95299fa3c3630b98effe0be869b7c5981f6871c61e50aebe2d872490aab4f16
else
    chip=x86
    sum_x11=4121366dae9bdbc31dca2d8ff8b93ce301644fb7f9d4100f80b2ab783292c7ae
    sum_mac=a5d718aa95704c47f234e3da54362b45be4a396354074191dfd9dffab4d9bbfb
fi
site=https://ds9.si.edu
work=$(mktemp -d)
disk=$work/disk
trap 'hdiutil detach -quiet "$disk" 2> /dev/null || true; rm -rf "$work"' EXIT

if [ -e /opt/X11/lib/libX11.6.dylib ]; then
    file=darwinventura$chip/ds9.darwinventura$chip.$version.tar.gz
    fetch "$work/ds9.tar.gz" $sum_x11 "$site/download/$file" "$site/archive/$file"
    tar xzf "$work/ds9.tar.gz" -C "$work"
    # ds9 does not start without its zip file next to it
    install -m 644 "$work/ds9.zip" "$CONDA_PREFIX/bin/ds9.zip"
    install -m 755 "$work/ds9" "$CONDA_PREFIX/bin/ds9"
    echo "Installed ds9 $version (X11 version)"
    exit 0
fi

file=macosventura$chip/SAOImageDS9%20$version.dmg
fetch "$work/ds9.dmg" $sum_mac "$site/download/$file" "$site/archive/$file"
mkdir "$disk"
hdiutil attach -quiet -nobrowse -readonly -mountpoint "$disk" "$work/ds9.dmg"
folder=$CONDA_PREFIX/share/ds9
mkdir -p "$folder"
rm -rf "$folder/SAOImageDS9.app"
cp -R "$disk/SAOImageDS9.app" "$folder/"
cat > "$CONDA_PREFIX/bin/ds9" <<END
#!/bin/sh
exec "$folder/SAOImageDS9.app/Contents/MacOS/ds9" "\$@"
END
chmod 755 "$CONDA_PREFIX/bin/ds9"
echo "Installed ds9 $version (Mac version, because XQuartz is not there)"
