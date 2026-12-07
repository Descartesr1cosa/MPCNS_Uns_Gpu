#!/usr/bin/env python3
"""Numerical and restart regression; every artifact stays in Mercury4/tmp."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import mercury_gpu as mg
import argparse
import json
import numpy as np
from types import SimpleNamespace as NS

parser=argparse.ArgumentParser()
parser.add_argument("--prefix",default="validation_"+str(mg.time.time_ns()))
args=parser.parse_args()
base=mg.confined(mg.TMP/"run"/args.prefix);base.mkdir(parents=True,exist_ok=True)
results={}
for mode,settings in {
    "full":[],
    "no_hall":["is_Hall_Efield=0"],
    "explicit":["is_Hall_Efield=0","is_Mercury_resistance=0"],
    "no_sources":["chemistry=0","lorentz_force=0","is_Ambipolar_Efield=0"],
}.items():
    name=args.prefix+"_"+mode
    mg.prepare_case(NS(name=name,ncube=3,nr=8,nsolid=2,cpu_steps=10,end_time=25.,set=settings,geometry=None))
    bundle=mg.TMP/"run"/name/"mercury.bundle"
    solver=mg.Mercury(bundle)
    try:
        for i in range(10):solver.step(25.-solver.info()["time"])
        report=solver.save(base/(mode+".npz"))
        values=mg.compare(mg.read_state(str(bundle)+".cpu.state"),mg.read_state(base/(mode+".state")))
        assert report["finite"] and report["divB_relative"]<1e-11
        assert all(values[k]["l2_relative"]<1e-8 for k in ("U_H","U_Na","Phi")),values
        assert values["time_abs"]<1e-10
        results[mode]={"passed":True,"comparison":values,"diagnostics":report}
    finally:solver.close()
bundle=mg.TMP/"run"/(args.prefix+"_full")/"mercury.bundle"
solver=mg.Mercury(bundle)
try:
    for i in range(10):solver.step(25.)
    solver.save(base/"restart10.npz")
    for i in range(10):solver.step(25.)
    exact=solver.state();exact_info=solver.info()
finally:solver.close()
solver=mg.Mercury(bundle)
try:
    solver.restore(base/"restart10.npz")
    for i in range(10):solver.step(25.)
    resumed=solver.state()
    equality={k:bool(np.array_equal(exact[k],resumed[k])) for k in exact}
    assert all(equality.values()) and exact_info["time"]==solver.info()["time"],equality
    results["checkpoint_restart"]={"passed":True,"bitwise_equal":equality}
    try:solver.restore(base/"no_hall.npz")
    except ValueError:results["reject_wrong_bundle"]={"passed":True}
    else:raise AssertionError("Accepted incompatible checkpoint")
finally:solver.close()
try:mg.confined("/tmp/mercury_gpu_should_not_write")
except ValueError:results["reject_external_write_path"]={"passed":True}
else:raise AssertionError("Accepted external output path")
name=args.prefix+"_nonconvergence"
mg.prepare_case(NS(name=name,ncube=3,nr=8,nsolid=2,cpu_steps=0,end_time=25.,
                   set=["induction_max_it=1","induction_rtol=1e-14"],geometry=None))
solver=mg.Mercury(mg.TMP/"run"/name/"mercury.bundle")
try:
    try:solver.step(1.)
    except RuntimeError as exc:
        assert "GMRES failed to converge" in str(exc)
        assert solver.info()["step"]==0
        results["reject_nonconvergence"]={"passed":True,"message":str(exc)}
    else:raise AssertionError("Failed to reject unconverged solve")
finally:solver.close()
(base/"validation.json").write_text(json.dumps(results,indent=2,allow_nan=False))
print(json.dumps({"passed":list(results),"report":str(base/"validation.json")}),flush=True)
