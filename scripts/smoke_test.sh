#!/usr/bin/env bash
# Fast checks that do not launch FoldX/Rosetta/smina.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$HERE"

if [[ -f "$HERE/env.sh" ]]; then
    # shellcheck disable=SC1091
    source "$HERE/env.sh"
fi

bindflow() {
    if command -v bindflow >/dev/null 2>&1; then
        command bindflow "$@"
    else
        python -m bindflow.cli "$@"
    fi
}

echo "== unit tests =="
python -m unittest discover -s tests -v

echo
echo "== CLI =="
bindflow --help >/dev/null
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
bindflow init --mode p2p --out "$tmp/project" --name smoke
test -f "$tmp/project/config.yaml"
echo "Smoke test passed."
