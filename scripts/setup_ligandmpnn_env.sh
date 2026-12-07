#!/usr/bin/env bash
# One-click LigandMPNN + BindFlow environment setup.
#
# What it does:
#   1. creates (or reuses) a conda env named "ligandmpnn"
#   2. installs LigandMPNN's pinned requirements (PyTorch/CUDA included)
#   3. clones LigandMPNN and downloads its model weights if missing
#   4. installs BindFlow in editable mode
#   5. writes env.sh with the resolved paths
#
# Requirements: conda, git, wget/curl, internet access (unless --skip-clone
# and --skip-weights are used with an existing LigandMPNN directory), and a
# CUDA driver compatible with the PyTorch wheel.
#
# Usage:
#   bash scripts/setup_ligandmpnn_env.sh
#   bash scripts/setup_ligandmpnn_env.sh --env-name ligandmpnn --ligandmpnn-dir /opt/LigandMPNN
#   bash scripts/setup_ligandmpnn_env.sh --skip-weights --skip-clone
set -euo pipefail

# A system PYTHONPATH can make the conda env import Debian's pip (PEP 668).
unset PYTHONPATH PYTHONHOME

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Preserve tool paths from an existing env.sh unless overridden by arguments.
if [[ -f "$ROOT/env.sh" ]]; then
    # shellcheck disable=SC1091
    source "$ROOT/env.sh" || true
fi

ENV_NAME="ligandmpnn"
PYTHON_VERSION="3.10"
LIGANDMPNN_DIR="${LIGANDMPNN_DIR:-$ROOT/third_party/LigandMPNN}"
REPO_URL="https://github.com/dauparas/LigandMPNN.git"
FOLDX_BIN="${FOLDX_BIN:-}"
ROSETTA_BIN="${ROSETTA_BIN:-}"
SMINA_BIN="${SMINA_BIN:-$ROOT/tools/smina}"
SKIP_CLONE=0
SKIP_WEIGHTS=0
SKIP_DEPS=0
FORCE=0

usage() {
    awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "${BASH_SOURCE[0]}"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --env-name) ENV_NAME="$2"; shift 2 ;;
        --ligandmpnn-dir) LIGANDMPNN_DIR="$2"; shift 2 ;;
        --repo-url) REPO_URL="$2"; shift 2 ;;
        --foldx-bin) FOLDX_BIN="$2"; shift 2 ;;
        --rosetta-bin) ROSETTA_BIN="$2"; shift 2 ;;
        --smina-bin) SMINA_BIN="$2"; shift 2 ;;
        --skip-clone) SKIP_CLONE=1; shift ;;
        --skip-weights) SKIP_WEIGHTS=1; shift ;;
        --skip-deps) SKIP_DEPS=1; shift ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage; exit 2 ;;
    esac
done

need() { command -v "$1" >/dev/null 2>&1 || { echo "Missing: $1" >&2; exit 1; }; }
need git
if [[ "$SKIP_WEIGHTS" -eq 0 ]]; then
    need wget
fi

# --- locate conda ---------------------------------------------------------
if ! command -v conda >/dev/null 2>&1; then
    for f in "$HOME/miniconda3/etc/profile.d/conda.sh" "$HOME/anaconda3/etc/profile.d/conda.sh" /opt/conda/etc/profile.d/conda.sh; do
        if [[ -f "$f" ]]; then source "$f"; break; fi
    done
fi
command -v conda >/dev/null 2>&1 || { echo "conda not found; install Miniconda first" >&2; exit 1; }

# --- conda env ------------------------------------------------------------
if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    if [[ "$FORCE" -eq 1 ]]; then
        echo "Removing existing env $ENV_NAME"
        conda env remove -y -n "$ENV_NAME"
    else
        echo "Reusing existing conda env: $ENV_NAME"
    fi
fi
if ! conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    conda create -y -n "$ENV_NAME" "python=$PYTHON_VERSION"
fi

# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_NAME"

# PEP 668 guard: never fall back to the system Python/pip.  If activation did
# not take effect, stop with an actionable message instead of letting pip
# install into an externally-managed system environment.
if [[ -z "${CONDA_PREFIX:-}" || "$CONDA_PREFIX" != */envs/"$ENV_NAME" ]]; then
    echo "ERROR: conda activation failed; expected env $ENV_NAME, got '${CONDA_PREFIX:-<empty>}'." >&2
    echo "Run: source \"$(conda info --base)/etc/profile.d/conda.sh\" && conda activate $ENV_NAME" >&2
    exit 1
fi
PY="$CONDA_PREFIX/bin/python"
if [[ ! -x "$PY" ]]; then
    echo "ERROR: env Python not found: $PY" >&2
    exit 1
fi
PIP_FILE="$("$PY" -c 'import pip; print(pip.__file__)' 2>/dev/null || true)"
if [[ "$PIP_FILE" != "$CONDA_PREFIX"/* ]]; then
    echo "pip is not from the conda env (got '${PIP_FILE:-<missing>}')."
    echo "Installing pip/setuptools inside $ENV_NAME with conda ..."
    conda install -y -n "$ENV_NAME" -c conda-forge "setuptools<81" wheel pip
    PIP_FILE="$("$PY" -c 'import pip; print(pip.__file__)')"
fi
if [[ "$PIP_FILE" != "$CONDA_PREFIX"/* ]]; then
    echo "ERROR: pip still resolves outside $CONDA_PREFIX: $PIP_FILE" >&2
    echo "Check PYTHONPATH/PYTHONHOME and that $ENV_NAME is a real conda env." >&2
    exit 1
fi
echo "Using Python: $PY"
"$PY" -c 'import sys; print(sys.version.split()[0], sys.prefix)'

# --- smina ----------------------------------------------------------------
if [[ ! -x "$SMINA_BIN" ]]; then
    if command -v smina >/dev/null 2>&1; then
        SMINA_BIN="$(command -v smina)"
    else
        echo "Installing smina from conda-forge ..."
        conda install -y -c conda-forge smina || true
        SMINA_BIN="$(command -v smina || echo /path/to/smina)"
    fi
fi

# --- LigandMPNN -----------------------------------------------------------
if [[ ! -f "$LIGANDMPNN_DIR/run.py" ]]; then
    if [[ "$SKIP_CLONE" -eq 1 ]]; then
        echo "LigandMPNN not found at $LIGANDMPNN_DIR and --skip-clone was set" >&2
        exit 1
    fi
    mkdir -p "$(dirname "$LIGANDMPNN_DIR")"
    git clone --depth 1 "$REPO_URL" "$LIGANDMPNN_DIR"
fi

if [[ "$SKIP_WEIGHTS" -eq 0 ]]; then
    mkdir -p "$LIGANDMPNN_DIR/model_params"
    echo "Downloading LigandMPNN model weights (~118 MB) ..."
    ( cd "$LIGANDMPNN_DIR" && bash get_model_params.sh "$LIGANDMPNN_DIR/model_params" )
fi
for weight in ligandmpnn_v_32_010_25.pt ligandmpnn_v_32_020_25.pt proteinmpnn_v_48_020.pt; do
    if [[ ! -s "$LIGANDMPNN_DIR/model_params/$weight" ]]; then
        echo "Missing model weight: $LIGANDMPNN_DIR/model_params/$weight" >&2
        echo "Run without --skip-weights or place the weights manually." >&2
        exit 1
    fi
done

# --- Python deps + BindFlow ----------------------------------------------
# Always invoke pip through the env's own interpreter, never the system pip.
# prody 2.4.1 still imports pkg_resources, which is shipped by setuptools.
# Newer Python/pip envs do not install setuptools automatically.
"$PY" -m pip install --upgrade pip "setuptools<81" wheel
if [[ "$SKIP_DEPS" -eq 0 ]]; then
    "$PY" -m pip install -r "$LIGANDMPNN_DIR/requirements.txt"
else
    echo "Skipping LigandMPNN requirements (--skip-deps)"
fi
"$PY" -m pip install -e "$ROOT"

# --- env.sh ---------------------------------------------------------------
cat > "$ROOT/env.sh" <<EOF
# Generated by scripts/setup_ligandmpnn_env.sh
export LIGANDMPNN_DIR="$LIGANDMPNN_DIR"
export MPNN_PYTHON="$PY"
export FOLDX_BIN="${FOLDX_BIN:-/path/to/Foldx5.1/foldx}"
export ROSETTA_BIN="${ROSETTA_BIN:-/path/to/rosetta/source/bin}"
export SMINA_BIN="$SMINA_BIN"
EOF

# --- sanity check ---------------------------------------------------------
"$PY" - <<'EOF'
import torch
print(f"torch {torch.__version__} | CUDA available: {torch.cuda.is_available()}")
EOF

echo
echo "Setup complete."
echo "Next:"
echo "  source $ROOT/env.sh"
echo "  edit FOLDX_BIN / ROSETTA_BIN in $ROOT/env.sh if needed"
echo "  bindflow doctor --config $ROOT/configs/cyclopeptide_9N9N.yaml"
