#!/usr/bin/env bash
# Usage: bash install.sh [work-dir] [--skip-build]
# Existing config.yml / *.txt are retained. No simulation is started.
set -euo pipefail
source "$(dirname "$0")/tools/environment.sh"
exec "$CONDA_PYTHON" -B "$MERCURY_PROJECT/mercury_case.py" install "$@"
