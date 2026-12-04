#!/usr/bin/env bash
# Run the taskblaster CLI with this directory on PYTHONPATH, so the flat
# layout (pipeline.py / tasks.py / workflow.py) is importable by tb.
# Usage: ./tb.sh init tasks | ./tb.sh workflow workflow.py | ./tb.sh run .
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="${HERE}${PYTHONPATH:+:${PYTHONPATH}}"
exec tb "$@"
