#!/usr/bin/env python3
"""Small real-GPU integration test of an installed Lunar / Mars case (install -> stages -> restart -> refine).

usage: MERCURY_WORK_ROOT=<dir> python -B tools/test_models.py Lunar|Mars [--device N]
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mercury_gpu as mg
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("model", choices=["Lunar", "Mars"])
parser.add_argument("--device", type=int, default=0)
args = parser.parse_args()
model, program = args.model, mg.MODELS[args.model]["program"]
out = mg.confined(mg.TMP/f"workflow_{model}_{time.time_ns()}")
case = out/"CASE"
checks = []


def command(argv, log, *, succeeds=True):
    env = os.environ.copy()
    env["MERCURY_BUILD_ROOT"] = str(mg.BUILD_ROOT)
    result = subprocess.run([str(x) for x in argv], cwd=mg.TMP, env=env, capture_output=True, text=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(result.stdout+result.stderr)
    if (result.returncode == 0) != succeeds:
        raise AssertionError(f"Unexpected return code {result.returncode}: {argv}\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}")
    checks.append({"command": [str(x) for x in argv], "returncode": result.returncode, "log": str(log)})


def stage(name, *extra, succeeds=True):
    exe = "mpcns_pre" if name.startswith(("01", "03")) else program
    device = [] if exe == "mpcns_pre" else [f"device={args.device}"]
    command([case/name/exe, *device, *extra], out/f"test_{len(checks):02d}.log", succeeds=succeeds)


def same(a, b, what):
    with np.load(a) as x, np.load(b) as y:
        for key in x.files:
            if key != "bundle_sha256":
                assert np.array_equal(x[key], y[key]), f"{what}: {key} differs"


def report(folder):
    return json.loads((folder/"DATA/report.json").read_text())


command(["bash", mg.PROJECT/"install.sh", out, model, "--skip-build"], out/"install.log")
run = case/f"02_{model}Run"
stage("01_Meshgen", "--dry-run")
stage("01_Meshgen", *(["cs_ncube=5", "cs_nr=14", "cs_nsolid=6"] if model == "Lunar" else ["cs_ncube=4", "cs_nr=14"]))
common = ["max_Time=1000", "write_profile=1"]
stage(run.name, *common, "max_Nstep=4", "log_every=2", "restart_step=2", "output_step=3")
first = report(run)
assert first["steps_completed"] == 4 and first["last_diagnostics"]["finite"]
stage(run.name, *common, "restart_checkpoint=DATA/final.npz", "max_Nstep=2", "log_every=1", "restart_step=1", "output_step=0")
resumed = report(run)
assert resumed["initial"]["step"] == 4 and resumed["final"]["step"] == 6
quiet = ["write_vtk=0", "write_fields=0", "restart_step=0"]
stage(run.name, *common, "output_dir=CONTROL", "max_Nstep=6", *quiet)
same(run/"DATA/final.npz", run/"CONTROL/final.npz", "restart")
stage(run.name, *common, "restart_checkpoint=DATA/final.npz", "output_dir=CONTINUE", "max_Nstep=1", *quiet)
stage(run.name, *common, "output_dir=CONTROL7", "max_Nstep=7", *quiet)
same(run/"CONTINUE/final.npz", run/"CONTROL7/final.npz", "restart into a fresh directory")
assert not list((run/"CONTROL").rglob("*.vtu")) and not (run/"CONTROL/fields_final.unsb").exists()
entries = ET.parse(run/"DATA/solution.pvd").findall("./Collection/DataSet")
assert len(entries) == 4
for entry in entries:
    pvtu = run/"DATA"/entry.attrib["file"]
    pieces = ET.parse(pvtu).findall(".//Piece")
    assert pieces and all((pvtu.parent/p.attrib["Source"]).is_file() for p in pieces)
# native fields restart (init_fields) continues from the exported time
stage(run.name, *common, f"init_fields={run/'DATA/fields_final.unsb'}", "output_dir=FROMFIELDS", "max_Nstep=1", *quiet)
assert json.loads((run/"FROMFIELDS/report.json").read_text())["initial"]["time"] == resumed["final"]["time"]
fine_cells = None
if model == "Lunar":
    # output_times_s: the step lands on the requested time and leaves a timed fields file
    target = 1.0
    stage(run.name, *common, "output_dir=TIMED", f"output_times_s={target}", "max_Nstep=100",
          f"max_Time={1.5*target/(1.7374e6/4e5)}", "restart_step=0")
    stamp = list((run/"TIMED").glob("fields_t*s.unsb"))
    assert len(stamp) == 1 and abs(float(stamp[0].name[8:-6])-target) < 1e-3, stamp
    stage("03_LunarRefine", "refine_max_level=1", "refine_solid_max_level=0")
    fine = case/"04_LunarRunFine"
    stage(fine.name, "max_Nstep=3", "max_Time=1000", "log_every=1", "restart_step=2", "output_step=0", "write_vtk=0")
    refined = report(fine)
    assert refined["initial"]["time"] == resumed["final"]["time"]
    assert refined["initial"]["nc"] > first["initial"]["nc"] and refined["steps_completed"] == 3
    assert refined["last_diagnostics"]["finite"] and (fine/"DATA/fields_final.unsb").is_file()
    fine_cells = refined["initial"]["nc"]
else:
    stage(run.name, *common, "is_Crustal_Bfield=1", "output_dir=CRUSTAL", "max_Nstep=3")
    assert json.loads((run/"CRUSTAL/report.json").read_text())["steps_completed"] == 3
# rejected requests
stage("01_Meshgen", f"output_dir={mg.ROOT/'outside_installation_probe'}", succeeds=False)
assert not (mg.ROOT/"outside_installation_probe").exists()
stage(run.name, "--dry-run", "nproc=2", succeeds=False)
stage(run.name, "max_Nstep=1", succeeds=False)                                  # would overwrite DATA
stage(run.name, "restart_checkpoint=DATA/final.npz", "CFL=0.3", succeeds=False)  # changed numerics
config = case/"01_Meshgen/mesh.txt"
config.write_text(config.read_text()+"\n// User edit must survive reinstall.\n")
before = hashlib.sha256(config.read_bytes()).hexdigest()
command(["bash", mg.PROJECT/"install.sh", out, "--skip-build"], out/"reinstall.log")
assert hashlib.sha256(config.read_bytes()).hexdigest() == before
command(["bash", mg.PROJECT/"install.sh", out, "Mercury", "--skip-build"], out/"reject_mix.log", succeeds=False)
result = {"status": "passed", "model": model, "directory": str(out), "coarse_cells": first["initial"]["nc"],
          "fine_cells": fine_cells, "restart_bitwise_equal": True, "vtk_entries": len(entries), "checks": checks}
(out/"validation.json").write_text(json.dumps(result, indent=2))
print(json.dumps({k: v for k, v in result.items() if k != "checks"}, indent=2))
