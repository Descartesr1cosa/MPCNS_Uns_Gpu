"""Keep generated cases outside the source checkout.

New runs live in the sibling Run directory. The former TEMP location remains
accepted for reading/reproducing old studies; compiled targets live in build/.
"""
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RUN_ROOT = REPO.parent / 'Run'
BUILD_ROOT = REPO / 'build'


def checked_work_directory(path, parser):
    work = Path(path).resolve()
    roots = (RUN_ROOT.resolve(), (REPO.parent / 'TEMP').resolve())
    if not any(work != root and work.is_relative_to(root) for root in roots):
        parser.error('work must be a subdirectory of workspace/Run (legacy workspace/TEMP is also accepted)')
    return work
