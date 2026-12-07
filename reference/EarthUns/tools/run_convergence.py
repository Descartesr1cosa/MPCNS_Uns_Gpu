"""Bounded, sequential Earth grid study. A failed solver is a recorded result.

At most 8232 cells, 12000 steps, 1200 physical seconds and 120 wall seconds/run.
No build, package installation, git operation or output outside workspace/Run.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
from run_paths import BUILD_ROOT, checked_work_directory
import subprocess
import time


def main() -> None:
    repo = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--build", type=Path, default=BUILD_ROOT)
    ap.add_argument("--panels", type=int, choices=(3, 5, 7), nargs="+", default=[3, 5, 7])
    ap.add_argument("--ranks", type=int, choices=(1, 2), default=1)
    ap.add_argument("--mpiexec", default="mpiexec")
    ap.add_argument("--energy-sync", action="store_true", help="experimental, explicitly nonconservative")
    ap.add_argument("--method", choices=("legacy", "conservative", "muscl"), default="legacy",
                    help="conservative/muscl use CT-compatible Poynting flux and contact CT with LLF")
    ap.add_argument("--uct", type=float, choices=(0, 0.5), default=0)
    ap.add_argument("--solar-wind-boundary", action="store_true", help="screen initial dipole and prescribe total IMF at inflow")
    ap.add_argument("--end-seconds", type=float, default=1200)
    ap.add_argument("--wall-seconds", type=float, default=60)
    ap.add_argument("--max-steps", type=int, default=12000)
    ap.add_argument("--inner-n", type=float, default=350, help="initial plasma density, not a boundary reservoir")
    ap.add_argument("--density-power", type=float, default=0, help="radial initial profile exponent; 0 retains the dense plateau")
    ap.add_argument("--initialization", choices=("magnetosphere", "static"), default="magnetosphere")
    ap.add_argument("--inner-bc", choices=("reflect", "field_outflow"), default="reflect")
    ap.add_argument("--screen-radius", type=float, default=12)
    ap.add_argument("--screen-width", type=float, default=4)
    ap.add_argument("--thermal-slope-fraction", type=float, default=.5)
    ap.add_argument("--riemann", choices=("llf", "hybrid"), default="llf")
    ap.add_argument("--hlld-min-beta", type=float, default=1)
    args = ap.parse_args()
    if not 0 < args.end_seconds <= 1200 or not 0 < args.wall_seconds <= 120 or not 0 < args.max_steps <= 12000:
        ap.error("run exceeds the bounded study limits")
    if args.method != "legacy" and args.energy_sync:
        ap.error("the conservative methods must not use nonconservative energy synchronization")
    if not 0 < args.inner_n <= 1000 or not 0 <= args.density_power <= 12 or not 0 < args.thermal_slope_fraction <= 1:
        ap.error("invalid sensitivity parameters")
    if not 0 < args.screen_width < 2*args.screen_radius:
        ap.error("invalid screening radius/width")
    if not 0 < args.hlld_min_beta <= 100:
        ap.error("hybrid beta threshold must be in (0,100]")
    if args.method != "legacy":
        args.uct = 0
    work = checked_work_directory(args.work, ap)
    if work.exists() and any(work.iterdir()):
        ap.error("choose an empty work directory; existing studies are never overwritten")
    build = args.build.resolve()
    ext = ".exe" if os.name == "nt" else ""
    pre = build / ("Preprocess/mpcns_pre" + ext)
    solver = build / ("EarthUns/EarthUns" + ext)
    if not pre.is_file() or not solver.is_file():
        ap.error("build mpcns_pre and EarthUns first")
    work.mkdir(parents=True, exist_ok=True)
    (work / "tmp").mkdir()
    env = os.environ.copy()
    env.update(TEMP=str(work / "tmp"), TMP=str(work / "tmp"), TMPDIR=str(work / "tmp"),
               PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    manifest = {"panels": sorted(set(args.panels)), "ranks": args.ranks,
                "method": args.method, "energy_sync": args.energy_sync, "uct": args.uct, "solar_wind_boundary": args.solar_wind_boundary,
                "solar_wind": {"n_cm3": 5, "p_nPa": 0.007, "u_km_s": [-400, 0, 0], "B_nT": [0, -2.5, 5]},
                "initial_state": {"inner_n_cm3": args.inner_n, "inner_p_nPa": 0.0048, "transition_r_Re": 8,
                                  "mode": args.initialization, "density_power": args.density_power,
                                  "density_reference_r_Re": 3.5, "background_n_cm3": 1,
                                  "screen_radius_Re": args.screen_radius, "screen_width_Re": args.screen_width},
                "inner_bc": args.inner_bc, "thermal_slope_fraction": args.thermal_slope_fraction, "riemann": args.riemann,
                "hlld_min_beta": args.hlld_min_beta,
                "end_seconds": args.end_seconds, "wall_limit_seconds": args.wall_seconds, "max_steps": args.max_steps,
                "solver_sha256": hashlib.sha256(solver.read_bytes()).hexdigest(), "runs": []}
    manifest["source_sha256"] = {str(p.relative_to(repo)).replace("\\", "/"): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in sorted((repo/"EarthUns").rglob("*"))
                                if p.is_file() and p.suffix in (".cpp", ".h", ".py", ".txt")}
    for panel in manifest["panels"]:
        nr = 4*panel
        folder = work / f"n{panel}"
        folder.mkdir()
        # Keep the radial mapping's endpoint cell-size ratio fixed while refining
        # angular AND radial resolution, instead of holding per-cell growth fixed.
        growth = (1.12**13)**(1/(nr-1))
        mesh = {"task": "generate", "mesh_source": "cubed_sphere", "cs_ncube": panel, "cs_nr": nr,
                "cs_nsolid": 0, "cs_r_in": 3.5, "cs_r_surf": 0, "cs_r_stretch": growth,
                "cs_ellipsoid": "true", "cs_ell_lo": "[-40, -25, -25]", "cs_ell_hi": "[20, 25, 25]",
                "partition_method": "rcb", "nproc": args.ranks, "write_vtk": "false", "output_dir": "geometry"}
        physics = {"task": "run", "nproc": args.ranks, "geometry_dir": "geometry", "output_dir": "solution",
                   "gamma": 5/3, "sw_n_cc": 5, "sw_p_nPa": 0.007, "sw_u_kms": "[-400, 0, 0]", "sw_B_nT": "[0, -2.5, 5]",
                   "earth_dipole_eq_nT": 30000, "earth_dipole_tilt_deg": 0, "earth_initialization": args.initialization,
                   "earth_inner_n_cc": args.inner_n, "earth_inner_p_nPa": 0.0048, "earth_transition_r": 8, "earth_transition_width": 2,
                   "earth_initial_density_power": args.density_power, "earth_initial_density_radius": 3.5,
                   "earth_initial_background_n_cc": 1, "earth_inner_bc": args.inner_bc,
                   "earth_screen_radius": args.screen_radius, "earth_screen_width": args.screen_width,
                   "earth_thermal_slope_fraction": args.thermal_slope_fraction,
                   "earth_hlld_min_beta": args.hlld_min_beta,
                   "bc_default": "farfield", "CFL": 0.35, "earth_end_time_s": args.end_seconds,
                   "earth_sample_interval_s": 60, "earth_wall_limit_s": args.wall_seconds,
                   "earth_ct_energy_sync": int(args.energy_sync), "earth_solar_wind_boundary": int(args.solar_wind_boundary),
                   "earth_uct": args.uct,
                   "earth_riemann": args.riemann, "earth_ct_scheme": "weighted" if args.method=="legacy" else "contact",
                   "earth_ct_energy_flux": int(args.method!="legacy"), "earth_second_order": int(args.method=="muscl"),
                   "max_Nstep": args.max_steps, "log_every": 500, "output_every": 0, "write_vtk": "false", "earth_write_csv": "true"}
        for name, values in (("mesh.yml", mesh), ("run.yml", physics)):
            (folder / name).write_text("".join(f"{k}: {v}\n" for k, v in values.items()), encoding="utf-8")
        entry = {"panel": panel, "radial": nr, "cells": 6*panel*panel*nr, "growth": growth}
        for stage, command in (("mesh", [str(pre), "mesh.yml"]), ("solver", [str(solver), "run.yml"])):
            if stage == "solver" and args.ranks > 1:
                command = [args.mpiexec, "-n", str(args.ranks)] + command
            print(f"n{panel} {stage}: {entry['cells']} cells, {args.ranks} rank(s)", flush=True)
            start = time.monotonic()
            with (folder / (stage + ".log")).open("w", encoding="utf-8") as log:
                rc = subprocess.run(command, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, check=False).returncode
            entry[stage] = {"returncode": rc, "seconds": time.monotonic()-start, "command": command}
            if stage == "mesh" and rc:
                raise SystemExit(f"mesh failed: {folder}")
        manifest["runs"].append(entry)
        (work / "study.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(f"n{panel} solver exit={entry['solver']['returncode']}; saved history and status", flush=True)
    failed = sum(r["solver"]["returncode"] != 0 for r in manifest["runs"])
    print(f"Study recorded; solver failures: {failed}/{len(manifest['runs'])}. Analyze before claiming convergence.")


if __name__ == "__main__":
    main()
