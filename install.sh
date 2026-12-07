#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "Installing BindFlow into: $(python -c 'import sys; print(sys.executable)')"
python -m pip install -e "$HERE"
echo
if [[ ! -f "$HERE/env.sh" ]]; then
    cp "$HERE/env.example.sh" "$HERE/env.sh"
    echo "Created $HERE/env.sh — edit LIGANDMPNN_DIR / MPNN_PYTHON / FOLDX_BIN / ROSETTA_BIN / SMINA_BIN."
fi
echo "Then: source $HERE/env.sh"
echo
bindflow --version
echo
echo "Next:"
echo "  bindflow init --mode p2p --out my_project --name my_target"
echo "  bindflow doctor --config my_project/config.yaml"
echo "  bindflow run    --config my_project/config.yaml --dry-run"
