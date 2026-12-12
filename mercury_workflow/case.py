"""Execute the CPU-style case stages (Mercury, Lunar, Mars) using the CUDA solvers."""
import argparse
import ctypes as ct
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import mercury_gpu as mg
import numpy as np
from .config import CONTROL_KEYS, boolean, load_config, number
from .models import MODELS, model_of_stage

BUILD = mg.BUILD_ROOT


def atomic_json(path, value):
    path = mg.confined(path)
    temporary = mg.confined(str(path) + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    os.replace(temporary, path)


def native(argv, log):
    """Stream native program output and retain its exact command/log."""
    log = mg.confined(log)
    atomic_json(log.with_suffix(".command.json"), [str(x) for x in argv])
    with log.open("w") as stream:
        process = subprocess.Popen([str(x) for x in argv], cwd=mg.TMP,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        try:
            for line in process.stdout:
                stream.write(line)
                print(line, end="", flush=True)
            code = process.wait()
        except BaseException:
            process.terminate()
            process.wait()
            raise
    if code:
        raise RuntimeError(f"Command exited {code}; see {log}")


def arguments(values):
    return [f"{key}={value}" for key, value in sorted(values.items())]


def require_build(model):
    rels = ["Preprocess/mpcns_pre"]
    if model:
        rels += [MODELS[model]["export"], MODELS[model]["library"]]
    for rel in rels:
        if not (BUILD / rel).is_file():
            raise ValueError(f"Missing {BUILD / rel}; run install.sh first")


def checked_values(stage, config, overrides):
    values, sources = load_config(config, overrides)
    model = model_of_stage(stage.name)
    expected, _ = MODELS[model or "Mercury"]["stages"][stage.name]
    if values.get("task") != expected:
        raise ValueError(f"{stage.name} requires task: {expected}")
    for key in ("nproc", "proc_num"):
        if str(values.get(key, "1")) not in {"1", "auto"}:
            raise ValueError("This single-GPU workflow requires nproc: 1 (one complete mesh)")
    if values.get("mpi_launcher") or values.get("mpi_args"):
        raise ValueError("Do not launch this single-GPU workflow through mpirun/srun")
    # Reject external MPI launch even if it accidentally appears to work.
    for key in ("OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMIX_SIZE", "SLURM_NTASKS"):
        if int(os.environ.get(key, "1")) > 1:
            raise ValueError("Run the stage once directly, not inside a multi-rank MPI launch")
    output = mg.confined(values.get("output_dir", stage / ("DATA" if expected == "run" else "geometry")))
    values["output_dir"] = str(output)
    if expected == "run":
        for key, default, minimum in [("max_Nstep", 1000000, 1), ("log_every", 100, 1),
                                     ("output_step", 0, 0), ("restart_step", 500, 0), ("device", 0, 0)]:
            number(values, key, default, integer=True, minimum=minimum)
        number(values, "max_Time", 25.0, minimum=0.0)
        for key in ("write_vtk", "write_fields", "write_profile"):
            boolean(values, key, True)
        if model == "Mercury":   # the Lunar/Mars references force these off themselves
            for key in ("steady", "implicit_ideal", "induction_ilu"):
                if boolean(values, key):
                    raise ValueError(f"GPU backend does not support {key}=1")
            if number(values, "time_order", 1, integer=True) != 1:
                raise ValueError("GPU backend supports time_order=1 only")
        if model == "Lunar":
            output_times(values)
        if not values.get("geometry_dir"):
            raise ValueError("Set geometry_dir in config.yml")
    return values, sources


def lunar_time_unit(values):
    """L_ref / U_ref in seconds, with the Lunar defaults of LunarParams::from_params."""
    return float(values.get("L_ref", 1.7374e6)) / float(values.get("U_ref", 4e5))


def output_times(values):
    """Lunar output_times_s: nondimensional times at which the step is shortened and a dump written."""
    text = str(values.get("output_times_s", "")).replace(",", " ").split()
    return sorted(float(x) / lunar_time_unit(values) for x in text)


def preprocess(values, sources):
    out = mg.confined(values["output_dir"])
    # Never replace a mesh that may be referenced by a saved checkpoint.
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Mesh output already contains files: {out}; choose a new output_dir")
    out.mkdir(parents=True, exist_ok=True)
    params = dict(values)
    params.pop("nproc", None)
    params["proc_num"] = "1"
    atomic_json(out / "effective_parameters.json", {"parameters": values, "sources": sources})
    native([BUILD / "Preprocess/mpcns_pre", "-", *arguments(params)], out / "preprocess.log")
    for file in ["global.unsb", "part_00000.unsb"] + (["fine_fields.unsb"] if values["task"] == "refine" else []):
        if not (out / file).exists():
            raise RuntimeError(f"Preprocessor did not produce {out / file}")
    print(f"Completed {values['task']}: {out}")


def write_collection(out, views):
    root = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
    collection = ET.SubElement(root, "Collection")
    for view in views:
        ET.SubElement(collection, "DataSet", timestep=format(view["time"], ".17g"),
                      group="", part="0", file=view["file"])
    temporary = mg.confined(out / "solution.pvd.tmp")
    ET.ElementTree(root).write(temporary, encoding="utf-8", xml_declaration=True)
    os.replace(temporary, out / "solution.pvd")


def export_state(solver, meta, out, run_id, write_vtk, write_fields, views, fields_name="fields_final.unsb"):
    state, info = solver.state(), solver.info()
    snapshot = mg.confined(out / "exports" / f"{run_id}_step_{info['step']:09d}_v{int(write_vtk)}f{int(write_fields)}")
    snapshot.mkdir(parents=True, exist_ok=False)
    raw = snapshot / "gpu.state"
    mg.write_state(raw, state, info["step"], info["time"], solver.model)
    params = dict(meta["physics_parameters"], geometry_dir=meta["geometry"],
                  state_in=str(raw), output_dir=str(snapshot), cpu_steps="0",
                  write_vtk=str(int(write_vtk)))
    native([BUILD / MODELS[solver.model]["export"], "-", *arguments(params)], snapshot / "export.log")
    if write_fields:
        temporary = mg.confined(out / (fields_name + ".tmp"))
        shutil.copyfile(snapshot / "fields_final.unsb", temporary)
        os.replace(temporary, out / fields_name)
    if write_vtk:
        dataset = ET.parse(snapshot / "solution.pvd").find("./Collection/DataSet")
        if dataset is None:
            raise RuntimeError("Native exporter did not produce a ParaView dataset")
        views[:] = [view for view in views if view["time"] != info["time"]]
        views.append({"time": info["time"], "step": info["step"],
                      "file": str((snapshot / dataset.attrib["file"]).relative_to(out))})
        atomic_json(out / "outputs.json", views)
        write_collection(out, views)
    # This exchange file is reproducible from npz; retain final/periodic outputs only.
    raw.unlink()


def run_solver(values, sources, model):
    out = mg.confined(values["output_dir"])
    out.mkdir(parents=True, exist_ok=True)
    # flock protects the complete solve/export lifetime, and is released on crashes.
    with mg.confined(out / ".run.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Another process is using {out}")
        _run_locked(values, sources, out, model)


def _run_locked(values, sources, out, model):
    spec = MODELS[model]
    physics = {k: v for k, v in values.items() if k not in CONTROL_KEYS}
    geometry = Path(values["geometry_dir"])
    mesh = geometry / "part_00000.unsb"
    if not mesh.is_file():
        raise ValueError(f"Missing {mesh}; run stage 01/03 first")
    mesh_hash = mg.digest(mesh)
    restart = Path(values["restart_checkpoint"]) if values.get("restart_checkpoint") else None
    name = f"{model.lower()}.bundle"
    bundle = mg.confined(out / name)
    if restart:
        old = restart.parent
        meta = json.loads((old / "case.json").read_text())
        if meta["physics_parameters"] != physics or meta["mesh_sha256"] != mesh_hash:
            raise ValueError("Native restart requires unchanged mesh/physics/numerics; use init_fields in a fresh output_dir after changes")
        if out != old.resolve():
            if any(x.name != ".run.lock" for x in out.iterdir()):
                raise ValueError("For restart into a new output_dir, choose an empty directory")
            shutil.copyfile(old / name, bundle)
        if mg.digest(bundle) != meta["bundle_sha256"]:
            raise ValueError("Bundle was changed since the checkpoint was created")
    else:
        if any(x.name != ".run.lock" for x in out.iterdir()):
            raise ValueError(f"Output already contains a run: {out}; set restart_checkpoint or choose a new output_dir")
        params = dict(physics, geometry_dir=str(geometry), bundle=str(bundle),
                      cpu_steps="0", write_vtk="0", output_dir=str(out / "adapter"))
        if values.get("init_fields"):
            if not Path(values["init_fields"]).is_file():
                raise ValueError(f"Missing init_fields: {values['init_fields']}")
            params["init_fields"] = values["init_fields"]
        native([BUILD / spec["export"], "-", *arguments(params)], out / "prepare.log")
        meta = {"geometry": str(geometry), "mesh_sha256": mesh_hash,
                "physics_parameters": physics, "bundle_sha256": mg.digest(bundle),
                "init_fields": values.get("init_fields", "")}
    meta["geometry"] = str(geometry)
    atomic_json(out / "case.json", meta)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f")
    atomic_json(out / f"parameters_{run_id}.json", {"parameters": values, "sources": sources})
    device = number(values, "device", 0, integer=True)
    target = number(values, "max_Time", 25.0)
    limit = number(values, "max_Nstep", 1000000, integer=True)
    log_every = number(values, "log_every", 100, integer=True)
    if model == "Lunar" and values.get("max_Time_s"):
        target = float(values["max_Time_s"]) / lunar_time_unit(values)
    output_every = number(values, "output_step", 0, integer=True)
    checkpoint_every = number(values, "restart_step", 500, integer=True)
    write_vtk = boolean(values, "write_vtk", True)
    write_fields = boolean(values, "write_fields", True)
    profile = boolean(values, "write_profile", True)
    views = json.loads((out / "outputs.json").read_text()) if (out / "outputs.json").exists() else []
    libcuda = ct.CDLL(str(Path(os.environ.get("CUDA_HOME", "/usr/local/cuda")) / "lib64/libcudart.so"))
    libcuda.cudaMemGetInfo.argtypes = [ct.POINTER(ct.c_size_t), ct.POINTER(ct.c_size_t)]

    def memory():
        free, total = ct.c_size_t(), ct.c_size_t()
        if libcuda.cudaMemGetInfo(ct.byref(free), ct.byref(total)):
            raise RuntimeError("cudaMemGetInfo failed")
        return {"gpu_used_bytes": total.value-free.value, "gpu_total_bytes": total.value}

    solver = None
    initial = None
    compute = diagnostic = output_time = 0.0
    done = gmres_total = gmres_max = 0
    residual_max = 0.0
    dt_min, dt_max = None, None
    mem_min = mem_max = None
    last = None
    stop = "step_limit"
    error = None
    init_start = time.perf_counter()
    started = init_start
    last_export_step, last_export_vtk, last_export_fields = None, False, False
    try:
        solver = mg.Solver(bundle, device, model)
        if restart:
            solver.restore(restart)
        initial = solver.info()
        init_seconds = time.perf_counter() - init_start
        started = time.perf_counter()
        print(f"CUDA float64 | {solver.device} | {initial['nc']:,} cells | start t={initial['time']:.12g}", flush=True)
        print(f"Target t={target:g}; at most {limit:,} added steps; output {out}", flush=True)
        with (out / "diagnostics.jsonl").open("a") as log, (out / "steps.jsonl").open("a") as step_log:
            def sample():
                nonlocal diagnostic, last, mem_min, mem_max
                tick = time.perf_counter()
                last = solver.diagnostics()
                last.update(memory(), run_id=run_id, compute_seconds=compute)
                used = last["gpu_used_bytes"]
                mem_min = used if mem_min is None else min(mem_min, used)
                mem_max = used if mem_max is None else max(mem_max, used)
                diagnostic += time.perf_counter() - tick
                log.write(json.dumps(last, allow_nan=False) + "\n")
                log.flush()
                atomic_json(out / "status.json", {"status": "running", **last})
                print(f"step {last['step']:8d}  t={last['time']:.9g}  dt={last['dt']:.3e}  "
                      f"GMRES={last['induction_iterations']:3d}/{last['induction_residual']:.2e}  "
                      f"divB={last['divB_relative']:.3e}  GPU={used/1024**3:.3f} GiB  "
                      f"compute={compute/max(done,1):.4f} s/step", flush=True)
                if model == "Lunar":
                    print(f"              rho=[{last['min_rho_H']:.3e}, {last['max_rho_H']:.3e}]  min(p)={last['min_p_H']:.3e}  "
                          f"|u|max={last['max_u_H']:.3e}  |B|max={last['max_B']:.3e}  mass={last['mass_H']:.8e}  "
                          f"floored={last['floored']}", flush=True)
                elif model == "Mars":
                    for sp in solver.species:
                        print(f"      {sp:<4s} mass={last['mass_'+sp]:.5e}  rho=[{last['min_rho_'+sp]:.3e}, "
                              f"{last['max_rho_'+sp]:.3e}]  pmin={last['min_p_'+sp]:.3e}  |u|max={last['max_u_'+sp]:.3e}", flush=True)
                bounded = [f"min_{q}_{sp}" for q in ("rho", "p") for sp in solver.species]
                if not last["finite"] or min(last[k] for k in bounded) <= 0:
                    raise RuntimeError("Non-finite or non-positive state")

            def export(vtk, fields):
                nonlocal output_time, last_export_step, last_export_vtk, last_export_fields
                current_step = solver.info()["step"]
                if current_step == last_export_step and (not vtk or last_export_vtk) and (not fields or last_export_fields):
                    return
                tick = time.perf_counter()
                export_state(solver, meta, out, run_id, vtk, fields, views)
                output_time += time.perf_counter() - tick
                last_export_step, last_export_vtk, last_export_fields = current_step, vtk, fields

            sample()
            if write_vtk:
                export(True, False)
            pending = [t for t in (output_times(values) if model == "Lunar" else [])
                       if t > initial["time"] * (1 + 1e-12)]
            for _ in range(limit):
                if solver.info()["time"] >= target * (1 - 1e-12):
                    stop = "end_time"
                    break
                now = solver.info()["time"]
                cap = target - now
                if pending:
                    cap = min(cap, pending[0] - now)
                tick = time.perf_counter()
                dt = solver.step(cap)
                elapsed = time.perf_counter() - tick
                compute += elapsed
                done += 1
                info = solver.info()
                gmres_total += info["induction_iterations"]
                gmres_max = max(gmres_max, info["induction_iterations"])
                residual_max = max(residual_max, info["induction_residual"])
                dt_min = dt if dt_min is None else min(dt_min, dt)
                dt_max = dt if dt_max is None else max(dt_max, dt)
                if profile:
                    step_log.write(json.dumps({**info, "run_id": run_id, "compute_seconds": elapsed}) + "\n")
                    step_log.flush()
                if pending and info["time"] >= pending[0] * (1 - 1e-12):
                    pending.pop(0)
                    sample()
                    stamp = f"fields_t{info['time'] * lunar_time_unit(values):09.3f}s.unsb"
                    tick = time.perf_counter()
                    export_state(solver, meta, out, run_id + "_timed", write_vtk, True, views, stamp)
                    output_time += time.perf_counter() - tick
                if log_every and done % log_every == 0:
                    sample()
                if checkpoint_every and done % checkpoint_every == 0:
                    tick = time.perf_counter()
                    solver.save(out / "latest.npz")
                    output_time += time.perf_counter() - tick
                want_fields = bool(checkpoint_every and done % checkpoint_every == 0 and write_fields)
                want_vtk = bool(output_every and done % output_every == 0 and write_vtk)
                if want_fields or want_vtk:
                    export(want_vtk, want_fields)
            if solver.info()["time"] >= target * (1 - 1e-12):
                stop = "end_time"
            if last["step"] != solver.info()["step"]:
                sample()
            tick = time.perf_counter()
            solver.save(out / "final.npz")
            output_time += time.perf_counter() - tick
            if write_vtk or write_fields:
                export(write_vtk, write_fields)
    except BaseException as exc:
        error = f"{type(exc).__name__}: {exc}"
        stop = "failure"
        raise
    finally:
        if solver is not None:
            report = {
                "status": "failed" if error else "completed", "error": error, "run_id": run_id,
                "backend": "single GPU CUDA float64", "device": solver.device,
                "bundle_sha256": solver.hash, "initial": initial, "final": solver.info(),
                "stop_reason": stop, "steps_completed": done, "target_time": target,
                "compute_seconds": compute, "compute_seconds_per_step": compute/max(done,1),
                "diagnostic_seconds": diagnostic, "output_seconds": output_time,
                "initialization_seconds": locals().get("init_seconds"),
                "wall_seconds": time.perf_counter()-started,
                "gmres_iterations_mean": gmres_total/max(done,1), "gmres_iterations_max": gmres_max,
                "gmres_residual_max": residual_max, "dt_min": dt_min, "dt_max": dt_max,
                "gpu_used_bytes_min": mem_min, "gpu_used_bytes_max": mem_max,
                "last_diagnostics": last,
            }
            atomic_json(out / f"report_{run_id}.json", report)
            atomic_json(out / "report.json", report)
            atomic_json(out / "status.json", report)
            if profile:
                atomic_json(out / "load_profile.json", report)
            solver.close()
            print(f"{report['status']}: {done} added steps, compute {compute:.3f} s "
                  f"({compute/max(done,1):.6f} s/step); see {out/'report.json'}", flush=True)


def main(invocation_dir):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    run = sub.add_parser("run", help="read a stage's config.yml; accepts key=value overrides")
    run.add_argument("stage")
    run.add_argument("--dry-run", action="store_true", help="show resolved parameters without generating a mesh or using a GPU")
    run.add_argument("parameters", nargs="*")
    args, extra = parser.parse_known_args()
    stage = mg.confined((invocation_dir / args.stage).resolve())
    model = model_of_stage(stage.name)
    params = args.parameters + extra
    config = stage / "config.yml"
    files = [x for x in params if "=" not in x]
    if files:
        if len(files) != 1 or not files[0].endswith((".yml", ".yaml")):
            raise ValueError("Expected optional config.yml and key=value overrides")
        config = (stage / files[0]).resolve()
        params.remove(files[0])
    values, sources = checked_values(stage, config, params)
    if args.dry_run:
        print(json.dumps({"stage": str(stage), "parameters": values, "sources": sources}, indent=2, ensure_ascii=False))
        return
    require_build(model if values["task"] == "run" else None)
    if values["task"] == "run":
        run_solver(values, sources, model)
    else:
        preprocess(values, sources)
