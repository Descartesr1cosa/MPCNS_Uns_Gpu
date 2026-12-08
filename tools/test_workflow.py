#!/usr/bin/env python3
"""Small real-GPU integration test inside the selected installation."""
from pathlib import Path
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

installed = len(sys.argv) == 3 and sys.argv[1] == "--installed"
if len(sys.argv) > 1 and not installed:
    raise SystemExit("usage: test_workflow.py [--installed NEW_INSTALLATION]")
out = mg.confined(Path(sys.argv[2])) if installed else mg.confined(mg.TMP / f"workflow_test_{time.time_ns()}")
case = out / "CASE"
checks = []


def command(args, log, *, succeeds=True):
    env = os.environ.copy()
    env["MERCURY_BUILD_ROOT"] = str(mg.BUILD_ROOT)
    result = subprocess.run([str(x) for x in args], cwd=mg.TMP, env=env, capture_output=True, text=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(result.stdout + result.stderr)
    if (result.returncode == 0) != succeeds:
        raise AssertionError(f"Unexpected return code {result.returncode}: {args}\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}")
    checks.append({"command": [str(x) for x in args], "returncode": result.returncode, "log": str(log)})
    return result


def stage(name, *args, succeeds=True):
    exe = "mpcns_pre" if name.startswith(("01", "03")) else "MercuryUns"
    return command([case / name / exe, *args], out / f"test_{len(checks):02d}.log", succeeds=succeeds)


if not installed:
    command(["bash", mg.PROJECT / "install.sh", out, "--skip-build"], out / "install.log")
mesh = case / "01_Meshgen"
coarse = case / "02_MercuryRun"
fine = case / "04_MercuryRunFine"
stage("01_Meshgen", "--dry-run")
stage("01_Meshgen", "cs_ncube=4", "cs_nr=12", "cs_nsolid=3")
stage("02_MercuryRun", "max_Nstep=4", "max_Time=1", "log_every=2", "restart_step=2", "output_step=3")
first = json.loads((coarse / "DATA/report.json").read_text())
assert first["steps_completed"] == 4 and first["last_diagnostics"]["finite"]
stage("02_MercuryRun", "restart_checkpoint=DATA/final.npz", "max_Nstep=2", "max_Time=1",
      "log_every=1", "restart_step=1", "output_step=0")
resumed = json.loads((coarse / "DATA/report.json").read_text())
assert resumed["initial"]["step"] == 4 and resumed["final"]["step"] == 6
stage("02_MercuryRun", "output_dir=CONTROL", "max_Nstep=6", "max_Time=1",
      "log_every=6", "restart_step=0", "write_vtk=0", "write_fields=0")
with np.load(coarse / "DATA/final.npz") as a, np.load(coarse / "CONTROL/final.npz") as b:
    for key in ("time", "U_H", "U_Na", "Phi", "correction"):
        assert np.array_equal(a[key], b[key]), f"Restart differs in {key}"
# Restart into a fresh output directory must copy the matching bundle and remain exact.
stage("02_MercuryRun", "restart_checkpoint=DATA/final.npz", "output_dir=CONTINUE",
      "max_Nstep=1", "max_Time=1", "write_vtk=0", "write_fields=0", "restart_step=0")
stage("02_MercuryRun", "output_dir=CONTROL7", "max_Nstep=7", "max_Time=1",
      "write_vtk=0", "write_fields=0", "restart_step=0")
with np.load(coarse / "CONTINUE/final.npz") as a, np.load(coarse / "CONTROL7/final.npz") as b:
    for key in ("time", "U_H", "U_Na", "Phi", "correction"):
        assert np.array_equal(a[key], b[key]), f"Restart into fresh output differs in {key}"
vtk_entries = ET.parse(coarse / "DATA/solution.pvd").findall("./Collection/DataSet")
assert all((coarse / "DATA" / x.attrib["file"]).is_file() for x in vtk_entries)
# Follow PVD -> PVTU -> VTU, catching truncation of long native output filenames.
for entry in vtk_entries:
    pvtu = coarse / "DATA" / entry.attrib["file"]
    pieces = ET.parse(pvtu).findall(".//Piece")
    assert pieces, f"No pieces in {pvtu}"
    for piece in pieces:
        vtu = pvtu.parent / piece.attrib["Source"]
        assert vtu.is_file(), f"Missing VTK piece: {vtu}"
        data = vtu.read_bytes()
        # Native VTU uses raw appended binary, which is not parseable as plain XML.
        header = data.split(b"<AppendedData", 1)[0] + b"</VTKFile>" if b"<AppendedData" in data else data
        element = ET.fromstring(header).find(".//Piece")
        assert element is not None and int(element.attrib["NumberOfCells"]) == first["initial"]["nc"]
assert len(vtk_entries) == 4
assert [x["step"] for x in json.loads((coarse / "DATA/outputs.json").read_text())] == [0, 3, 4, 6]
assert not list((coarse / "CONTROL").rglob("*.vtu"))
assert not (coarse / "CONTROL/fields_final.unsb").exists()
stage("03_MercuryRefine", "refine_max_level=1", "refine_solid_max_level=0")
stage("04_MercuryRunFine", "max_Nstep=3", "max_Time=1", "log_every=1",
      "restart_step=2", "output_step=0", "write_vtk=0")
refined = json.loads((fine / "DATA/report.json").read_text())
assert refined["initial"]["time"] == resumed["final"]["time"]
assert refined["initial"]["nc"] > first["initial"]["nc"]
assert refined["steps_completed"] == 3 and refined["last_diagnostics"]["finite"]
assert (fine / "DATA/fields_final.unsb").is_file()
assert not list((fine / "DATA").rglob("*.vtu"))
# Reject output outside the selected installation, unsupported modes and output replacement.
stage("01_Meshgen", f"output_dir={mg.ROOT/'outside_installation_probe'}", succeeds=False)
assert not (mg.ROOT / "outside_installation_probe").exists()
stage("04_MercuryRunFine", "--dry-run", "time_order=2", succeeds=False)
stage("04_MercuryRunFine", "--dry-run", "nproc=2", succeeds=False)
stage("04_MercuryRunFine", "max_Nstep=1", succeeds=False)
# A changed numerical parameter must not be silently ignored by native restart.
stage("02_MercuryRun", "restart_checkpoint=DATA/final.npz", "CFL=0.5", succeeds=False)
config = mesh / "mesh.txt"
config.write_text(config.read_text() + "\n// User edit must survive reinstall.\n")
before = hashlib.sha256(config.read_bytes()).hexdigest()
command(["bash", mg.PROJECT / "install.sh", out, "--skip-build"], out / "reinstall.log")
assert hashlib.sha256(config.read_bytes()).hexdigest() == before
# A missing checkpoint should yield the intended failure summary, not a cleanup error.
command([sys.executable, "-B", mg.PROJECT / "tools/run_stability.py",
         coarse / "DATA/mercury.bundle", "--output", out / "invalid_checkpoint",
         "--steps", "1", "--restart", out / "missing.npz"],
        out / "invalid_checkpoint.log", succeeds=False)
failed = json.loads((out / "invalid_checkpoint/summary.json").read_text())
assert failed["status"] == "failed" and failed["steps_completed"] == 0
assert "missing.npz" in failed["failure"]
report = {
    "status": "passed", "directory": str(out), "checks": checks,
    "coarse_cells": first["initial"]["nc"], "fine_cells": refined["initial"]["nc"],
    "restart_bitwise_equal": True, "restart_new_directory_bitwise_equal": True, "coarse_final": resumed["final"], "fine_final": refined["final"],
    "vtk_entries": len(vtk_entries), "vtk_piece_references_valid": True, "preserved_user_inputs": True,
    "all_outputs_confined": True,
}
(out / "validation.json").write_text(json.dumps(report, indent=2))
print(json.dumps(report, indent=2))
