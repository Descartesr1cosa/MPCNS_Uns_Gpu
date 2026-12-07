"""Sequential, bounded Earth smoke runs. Standard-library Python only.

Copies input templates into workspace/Run; uses an already built executable.
Never compiles, installs packages, or launches more than two MPI solver ranks.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
from run_paths import BUILD_ROOT, RUN_ROOT, checked_work_directory
import shutil
import subprocess
import time


def main() -> None:
    repo = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=BUILD_ROOT)
    parser.add_argument("--work", type=Path, default=RUN_ROOT / "earth_smoke")
    parser.add_argument("--ranks", type=int, choices=(1, 2), default=1)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--case", choices=("northward", "southward", "both"), default="both")
    args = parser.parse_args()
    work = checked_work_directory(args.work, parser)
    build = args.build.resolve()
    suffix = ".exe" if os.name == "nt" else ""
    pre, solver = build / ("Preprocess/mpcns_pre" + suffix), build / ("EarthUns/EarthUns" + suffix)
    if not pre.is_file() or not solver.is_file():
        parser.error("build EarthUns and mpcns_pre before using this runner")
    if args.ranks == 2 and not shutil.which(args.mpiexec):
        parser.error("--mpiexec is required for two ranks")
    if work.exists() and any(work.iterdir()):
        parser.error("--work must be empty; choose a new Run subdirectory to preserve earlier results")
    work.mkdir(parents=True, exist_ok=True)
    (work / "tmp").mkdir(exist_ok=True)
    (work / "logs").mkdir(exist_ok=True)
    for file in (repo / "EarthUns/cases").glob("*.yml"):
        shutil.copyfile(file, work / file.name)
    env = os.environ.copy()
    env.update(TMP=str(work / "tmp"), TEMP=str(work / "tmp"), TMPDIR=str(work / "tmp"),
               PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []

    def run(name: str, command: list[str]) -> None:
        print(f"{name}: {' '.join(command)}", flush=True)
        start = time.monotonic()
        with (work / "logs" / f"{name}.log").open("w", encoding="utf-8") as log:
            # No shell or compiler helpers. The solver also has a 300-step cap.
            # On Windows: runner + mpiexec + smpd + 2 ranks = at most 5 processes.
            result = subprocess.run(command, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
        runs.append(dict(name=name, command=command, seconds=time.monotonic()-start, returncode=result.returncode))
        (work / "runs.json").write_text(json.dumps(runs, indent=2), encoding="utf-8")
        if result.returncode:
            raise SystemExit(f"{name} failed; inspect {work / 'logs' / (name + '.log')}")

    # proc_num is the existing preprocessor CLI key; nproc is a YAML alias.
    run("mesh", [str(pre), "mesh.yml", f"proc_num={args.ranks}"])
    cases = ("northward", "southward") if args.case == "both" else (args.case,)
    for case in cases:
        command = [str(solver), f"{case}.yml", f"nproc={args.ranks}"]
        if args.ranks > 1:
            command = [args.mpiexec, "-n", str(args.ranks)] + command
        run(case, command)
    print(f"Completed bounded startup runs in {work}", flush=True)


if __name__ == "__main__":
    main()
