#!/bin/sh
set -eu
cd "$(dirname "$0")"
python_exec="${PYTHON:-python3}"
if [ "${1:-}" = "--quick" ]; then
    "$python_exec" verify.py
    exit 0
fi
exec "$python_exec" replay.py "$@"
