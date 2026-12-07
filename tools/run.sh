#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
cd "$MERCURY_TMP"
exec "$CONDA_PYTHON" -B "$MERCURY_PROJECT/mercury_gpu.py" "$@"
