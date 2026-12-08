#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
mercury_prepare_environment
cd "$MERCURY_WORK_ROOT"
exec "$CONDA_PYTHON" -B "$MERCURY_PROJECT/mercury_gpu.py" "$@"
