#!/bin/bash
# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
# Set up SNID-SAGE (Stoppa; https://github.com/FiorenSt/SNID-SAGE) in the active
# conda environment. The program itself comes from environment.yml (snid-sage).
# This downloads its templates (about 460 MB) into the environment, instead of
# into a SNID-SAGE folder wherever it is first run.
set -euo pipefail

: "${CONDA_PREFIX:?activate the conda environment first}"
if [ ! -x "$CONDA_PREFIX/bin/sage" ]; then
    echo "SNID-SAGE: the snid-sage package is not in this environment" >&2
    exit 1
fi

act="$CONDA_PREFIX/etc/conda/activate.d"
deact="$CONDA_PREFIX/etc/conda/deactivate.d"
mkdir -p "$act" "$deact"
cat > "$act/snid-sage.sh" <<'SH'
export SNID_SAGE_TEMPLATE_DIR="$CONDA_PREFIX/share/snid-sage/templates"
export SNID_SAGE_STATE_DIR="$HOME/.snid_sage"
SH
cat > "$deact/snid-sage.sh" <<'SH'
unset SNID_SAGE_TEMPLATE_DIR SNID_SAGE_STATE_DIR
SH
cat > "$act/snid-sage.csh" <<'SH'
setenv SNID_SAGE_TEMPLATE_DIR "$CONDA_PREFIX/share/snid-sage/templates"
setenv SNID_SAGE_STATE_DIR "$HOME/.snid_sage"
SH
cat > "$deact/snid-sage.csh" <<'SH'
unsetenv SNID_SAGE_TEMPLATE_DIR
unsetenv SNID_SAGE_STATE_DIR
SH

export SNID_SAGE_TEMPLATE_DIR="$CONDA_PREFIX/share/snid-sage/templates"
export SNID_SAGE_STATE_DIR="$HOME/.snid_sage"
source "$(dirname "${BASH_SOURCE[0]}")/progress"
echo "Getting the templates of SNID-SAGE"
with_progress "" snid-sage-download-templates       # does nothing if they are already there
if [ ! -s "$SNID_SAGE_TEMPLATE_DIR/template_index.json" ]; then
    echo "SNID-SAGE: the templates did not download" >&2
    exit 1
fi
echo "SNID-SAGE is ready: sage (command line) and snid-sage (window)"
