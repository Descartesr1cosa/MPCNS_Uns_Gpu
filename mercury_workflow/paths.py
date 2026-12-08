"""Locations for one installation; no filesystem changes on import."""
from pathlib import Path
import os

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parent
WORK_ROOT = Path(os.environ.get("MERCURY_WORK_ROOT", PROJECT / "run")).expanduser().resolve()
BUILD_ROOT = Path(os.environ.get("MERCURY_BUILD_ROOT", PROJECT / "build")).expanduser().resolve()
RUNTIME_ROOT = WORK_ROOT / ".runtime"
