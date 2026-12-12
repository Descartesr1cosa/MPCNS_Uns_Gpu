#!/usr/bin/env bash
# Usage: bash install.sh [directory [Mercury|Lunar|Mars]] [--env-path PREFIX] [--rebuild|--skip-build]
# Default destination: <source>/run; build cache: <source>/build.
set -euo pipefail
source "$(dirname "$0")/tools/environment.sh"
[[ -n "$MERCURY_PYTHON" ]] || { echo "Python >= 3.10 is required; set MERCURY_PYTHON or activate Conda." >&2; exit 1; }
exec "$MERCURY_PYTHON" -B "$MERCURY_PROJECT/mercury_case.py" install "$@"
