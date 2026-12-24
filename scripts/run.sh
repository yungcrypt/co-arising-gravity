#!/usr/bin/env bash
set -euo pipefail

# Resolve workspace root and VM-local ext4 cache directory (avoids FUSE/virtiofs overhead)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKSPACE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$WORKSPACE_DIR"

PROJECT_HASH="$(pwd -P | sha1sum | cut -c1-8)"
PROJECT_CACHE_DIR="$HOME/.cache/projects/$(basename "$PWD")-$PROJECT_HASH"
VENV_DIR="$PROJECT_CACHE_DIR/venv"
export PYTHONPYCACHEPREFIX="$PROJECT_CACHE_DIR/pycache"
export PYTHONPATH="$WORKSPACE_DIR/src${PYTHONPATH:+:$PYTHONPATH}"

mkdir -p "$PROJECT_CACHE_DIR/pycache"

if [[ "${1:-}" == "--init-venv" ]]; then
    if [[ ! -d "$VENV_DIR" ]]; then
        python3 -m venv "$VENV_DIR"
    fi
    echo "Initialized venv at: $VENV_DIR"
    exit 0
fi

if [[ "${1:-}" == "--install-deps" ]]; then
    if [[ ! -d "$VENV_DIR" ]]; then
        python3 -m venv "$VENV_DIR"
    fi
    "$VENV_DIR/bin/pip" install --cache-dir "$PROJECT_CACHE_DIR/pip" -r "$WORKSPACE_DIR/requirements.txt"
    exit 0
fi

if [[ -x "$VENV_DIR/bin/python" ]]; then
    PYTHON_BIN="$VENV_DIR/bin/python"
else
    PYTHON_BIN="python3"
fi

if [[ "${1:-}" == "--test" ]]; then
    shift
    exec "$PYTHON_BIN" -m unittest discover -s "$WORKSPACE_DIR/tests" -v "$@"
fi

if [[ $# -eq 0 ]]; then
    echo "Usage:"
    echo "  ./scripts/run.sh <script.py> [args...]"
    echo "  ./scripts/run.sh --test"
    echo "  ./scripts/run.sh --init-venv"
    echo "  ./scripts/run.sh --install-deps"
    exit 1
fi

exec "$PYTHON_BIN" "$@"
