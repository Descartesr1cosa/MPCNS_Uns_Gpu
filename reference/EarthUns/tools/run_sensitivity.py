"""Sequential, one-factor Earth startup/inner-boundary/dissipation checks.

One solver rank; 648 cells by default; all output under workspace/Run.
Each entry is an independent run, never a continuation or a retuned initial state.
"""
import argparse
import json
import os
from pathlib import Path
from run_paths import checked_work_directory
import subprocess
import sys

CASES = {
    'baseline': [],
    'radial6': ['--density-power', '6'],
    'low10': ['--inner-n', '10'],
    'static1': ['--initialization', 'static', '--inner-n', '1'],
    'screen10': ['--screen-radius', '10'],
    'screen14': ['--screen-radius', '14'],
    'field_outflow': ['--inner-bc', 'field_outflow'],
    'thermal1': ['--thermal-slope-fraction', '1'],
    'first_order': ['--method', 'conservative'],
    # Follow-up combination, used only AFTER the one-factor study.
    'radial6_outflow': ['--density-power', '6', '--inner-bc', 'field_outflow'],
    'hybrid': ['--riemann', 'hybrid'],
    'radial6_hybrid': ['--density-power', '6', '--riemann', 'hybrid'],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--panel', type=int, choices=(3, 5, 7), default=3)
    ap.add_argument('--cases', nargs='+', choices=tuple(CASES), default=list(CASES)[:9])
    ap.add_argument('--end-seconds', type=float, default=1200)
    ap.add_argument('--wall-seconds', type=float, default=20)
    args = ap.parse_args()
    work = checked_work_directory(args.work, ap)
    if work.exists() and any(work.iterdir()):
        ap.error('choose an empty directory')
    if not 0 < args.end_seconds <= 1200 or not 0 < args.wall_seconds <= 120:
        ap.error('bounded study limits exceeded')
    work.mkdir(parents=True, exist_ok=True)
    (work/'tmp').mkdir()
    env = os.environ.copy()
    env.update(TEMP=str(work/'tmp'), TMP=str(work/'tmp'), TMPDIR=str(work/'tmp'),
               PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    runs = []
    for case in dict.fromkeys(args.cases):
        command = [sys.executable, '-B', str(Path(__file__).with_name('run_convergence.py')),
                   '--work', str(work/case), '--panels', str(args.panel), '--ranks', '1',
                   '--method', 'muscl', '--solar-wind-boundary', '--end-seconds', str(args.end_seconds),
                   '--wall-seconds', str(args.wall_seconds), *CASES[case]]
        print('CASE', case, flush=True)
        rc = subprocess.run(command, env=env, check=False).returncode
        runs.append({'case': case, 'command': command, 'runner_returncode': rc})
        (work/'matrix.json').write_text(json.dumps({'panel': args.panel, 'runs': runs}, indent=2), encoding='utf-8')
        if rc:
            raise SystemExit(rc)
    print('Sensitivity runs recorded. Solver failures and resource stops require analysis.', flush=True)


if __name__ == '__main__':
    main()
