#!/bin/bash
# Install everything the pipeline needs in one conda environment.
#
#   bash install.sh             make or update the environment rusalt_claude
#   bash install.sh -p FOLDER   the same, in a folder of your choice
#
# The packages in environment.yml come from conda and pip. The scripts in install/
# then add the rest, only inside the environment. Each one does nothing if its
# program is already there, so this can be repeated safely. Programs that are in
# install/prebuilt for this computer are used from there. Otherwise they are built
# from source, which needs a C compiler.
#
# Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
target=(-n rusalt_claude)
if [ "$1" = -p ] && [ -n "$2" ]; then
    case $2 in /*) target=(-p "$2") ;; *) target=(-p "$PWD/$2") ;; esac
elif [ $# -gt 0 ]; then
    sed -n '2,13s/^# \{0,1\}//p' "$0"
    exit 1
fi

conda=${CONDA_EXE:-$(type -P conda)}
if [ -z "$conda" ]; then
    echo "conda was not found. Install Miniforge first: https://conda-forge.org/download"
    exit 1
fi
# Everything comes from conda-forge. Miniconda and Anaconda also look in their own channel,
# called defaults, and first ask to accept its terms. It is not needed, so for the commands
# here, defaults is conda-forge too. This changes no settings.
export CONDA_DEFAULT_CHANNELS=https://conda.anaconda.org/conda-forge
platform=$("$conda" info | sed -n 's/^ *platform : *//p')
export PREBUILT=$here/install/prebuilt/$platform
if [ -f "$PREBUILT/programs.tar.xz" ]; then
    # pip takes PyRAF from there as well, also when a newer one would need a compiler.
    # It takes a space in the folder as the end of the name, unless written as %20
    export PIP_FIND_LINKS="file://${PREBUILT// /%20}" PIP_PREFER_BINARY=1
    echo "Using the pre-built programs for $platform"
elif PREBUILT=; [ "$(uname)" = Darwin ] && ! xcode-select -p > /dev/null 2>&1; then
    echo "Apple's command line tools are needed. Run this, then try again:"
    echo "    xcode-select --install"
    exit 1
elif ! type cc > /dev/null 2>&1; then
    echo "A C compiler is needed. On Ubuntu: sudo apt install build-essential"
    exit 1
fi

# What is built on a Mac then also works on one with an older macOS
if [ "$(uname)" = Darwin ]; then export MACOSX_DEPLOYMENT_TARGET=11.0; fi

eval "$("$conda" shell.bash hook)"
if conda activate "${target[1]}" 2> /dev/null; then
    conda deactivate
    conda env update "${target[@]}" -f "$here/environment.yml" || exit 1
else
    conda env create "${target[@]}" -f "$here/environment.yml" || exit 1
fi
conda activate "${target[1]}" || exit 1

# So that these run by name from any folder
for program in rusalt_claude.py cleanup2d.py; do
    chmod +x "$here/$program"
    ln -sf "$here/$program" "$CONDA_PREFIX/bin/"
done

failed=
for script in "$here"/install/*.sh; do
    name=$(basename "$script" .sh)
    echo "===== $name ====="
    bash "$script" || failed="$failed $name"
done
if [ -n "$failed" ]; then
    echo "These parts were NOT installed:$failed"
    exit 1
fi
echo "Everything is installed. Start with: conda activate ${target[1]}"
