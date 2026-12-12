#!/usr/bin/env python3
"""Lunar / Mars CPU-vs-CUDA numerical and restart regression; every artifact stays in the work root.

usage: MERCURY_WORK_ROOT=<dir> python -B tools/validate_models.py Lunar|Mars [--device N] [--prefix NAME]
"""
from pathlib import Path
import argparse
import json
import struct
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mercury_gpu as mg
import numpy as np
from mercury_workflow.config import load_config

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("model", choices=["Lunar", "Mars"])
parser.add_argument("--device", type=int, default=0)
parser.add_argument("--prefix", default=None)
args = parser.parse_args()
model, species = args.model, mg.MODELS[args.model]["species"]
base = mg.confined(mg.TMP/"run"/(args.prefix or f"validate_{model}_{mg.time.time_ns()}"))
base.mkdir(parents=True, exist_ok=False)
template = mg.PROJECT/"case_template"/model
run_stage = template/next(s for s in mg.MODELS[model]["stages"] if s.startswith("02_"))
physics, _ = load_config(run_stage/"config.yml")
for key in ("task", "geometry_dir", "output_dir", "init_fields", "restart_checkpoint", "device", "nproc",
            "max_Nstep", "log_every", "output_step", "restart_step", "write_vtk", "write_fields", "write_profile"):
    physics.pop(key, None)

mesh_overrides = (dict(cs_ncube=5, cs_nr=14, cs_nsolid=6) if model == "Lunar" else dict(cs_ncube=6, cs_nr=18))
mg.command([mg.BUILD_ROOT/"Preprocess/mpcns_pre", template/"01_Meshgen/mesh.txt", template/"01_Meshgen/partition.txt",
            *[f"{k}={v}" for k, v in mesh_overrides.items()], "proc_num=1", "write_vtk=0",
            f"output_dir={base/'geometry'}"], base/"mesh.log")
wave = base/"wave.txt"
wave.write_text("# tau_s n_cc T_K Bx_nT By_nT Bz_nT\n0 5 1.5e5 0 0 2\n2 8 2.0e5 0 1 6\n4 6 1.7e5 0 0 12\n")

# name: (overrides, CPU steps, tolerance)
if model == "Lunar":
    cases = {
        "ilu": ({}, 40, 1e-10),
        "jacobi_tight": (dict(induction_ilu=0, induction_rtol=1e-11, induction_max_it=40000, induction_restart=100), 3, 1e-9),
        "step_wave": (dict(sw_wave="step", sw_wave_t0_s=0.5), 100, 1e-10),
        "table_wave": (dict(sw_wave="table", sw_wave_table=wave), 100, 1e-10),
        "sine_muscl": (dict(sw_wave="sine", sw_wave_period_s=8, sw_wave_t0_s=0, second_order=1), 100, 1e-10),
        "smooth_conductor": (dict(sw_wave="smooth", sw_wave_t0_s=0.5, sw_wave_duration_s=3, lunar_resistive=0), 100, 1e-10),
        "ramp_nohall_slip": (dict(sw_wave="ramp", sw_wave_t0_s=0.5, sw_wave_duration_s=3, is_Hall_Efield=0,
                                  lunar_absorbing_surface=0), 100, 1e-10),
        "explicit": (dict(is_Hall_Efield=0, lunar_resistive=0), 100, 1e-10),
    }
else:
    cases = {
        "base": ({}, 200, 1e-8),
        "crustal_muscl": (dict(is_Crustal_Bfield=1, second_order=1), 100, 1e-8),
        "no_hall_ambipolar": (dict(is_Hall_Efield=0, is_Ambipolar_Efield=0), 100, 1e-8),
    }


def export(name, overrides, steps):
    params = dict(physics, geometry_dir=base/"geometry", bundle=base/f"{name}.bundle", output_dir=base/f"cpu_{name}",
                  write_vtk=0, cpu_steps=steps, max_Time=1000, **overrides)
    mg.command([mg.BUILD_ROOT/mg.MODELS[model]["export"], "-", *[f"{k}={v}" for k, v in params.items()]],
               base/f"{name}.log")
    return base/f"{name}.bundle"


def cpu_state(bundle):
    with open(str(bundle)+".cpu.state", "rb") as f:
        _, ns, nc, nf, step, t = struct.unpack("<Qqqqqd", f.read(48))
        out = {"U_"+s: np.fromfile(f, "<f8", 5*nc).reshape(nc, 5) for s in species}
        out["Phi"] = np.fromfile(f, "<f8", nf)
    return step, t, out


results = {}
for name, (overrides, steps, tolerance) in cases.items():
    bundle = export(name, overrides, steps)
    step, t, reference = cpu_state(bundle)
    solver = mg.Solver(bundle, args.device, model)
    try:
        for _ in range(step):
            solver.step(1000.-solver.info()["time"])
        report = solver.save(base/f"{name}.npz")
        state = solver.state()
    finally:
        solver.close()
    errors = {k: float(np.linalg.norm(a-state[k])/max(np.linalg.norm(a), 1e-300)) for k, a in reference.items()}
    assert report["finite"] and report["divB_relative"] < 1e-11, report
    assert abs(report["time"]-t) <= 1e-9*abs(t), (report["time"], t)
    assert max(errors.values()) < tolerance, (name, errors)
    results[name] = {"passed": True, "steps": step, "time": t, "max_l2_relative": max(errors.values()),
                     "tolerance": tolerance, "divB_relative": report["divB_relative"]}
    print(name, json.dumps(results[name]), flush=True)

# checkpoint/restart must be bitwise identical; a checkpoint of another bundle must be refused
first = next(iter(cases))
bundle = base/f"{first}.bundle"
solver = mg.Solver(bundle, args.device, model)
try:
    for _ in range(10):
        solver.step(1000.)
    solver.save(base/"restart10.npz")
    for _ in range(10):
        solver.step(1000.)
    exact, exact_time = solver.state(), solver.info()["time"]
finally:
    solver.close()
solver = mg.Solver(bundle, args.device, model)
try:
    solver.restore(base/"restart10.npz")
    for _ in range(10):
        solver.step(1000.)
    resumed = solver.state()
    equal = {k: bool(np.array_equal(exact[k], resumed[k])) for k in exact}
    assert all(equal.values()) and exact_time == solver.info()["time"], equal
    results["checkpoint_restart"] = {"passed": True, "bitwise_equal": all(equal.values())}
    try:
        solver.restore(base/f"{list(cases)[-1]}.npz")
    except ValueError:
        results["reject_wrong_bundle"] = {"passed": True}
    else:
        raise AssertionError("Accepted incompatible checkpoint")
finally:
    solver.close()
# an unconverged induction solve is an explicit failure that leaves the state untouched
bundle = export("nonconvergence", dict(induction_max_it=1, induction_rtol=1e-14, induction_ilu=0), 0)
solver = mg.Solver(bundle, args.device, model)
try:
    for _ in range(3):
        try:
            solver.step(1000.)
        except RuntimeError as exc:
            assert "GMRES failed to converge" in str(exc)
            results["reject_nonconvergence"] = {"passed": True, "message": str(exc)}
            break
    else:
        raise AssertionError("Failed to reject unconverged solve")
finally:
    solver.close()
(base/"validation.json").write_text(json.dumps(results, indent=2, allow_nan=False))
print(json.dumps({"passed": list(results), "report": str(base/"validation.json")}), flush=True)
