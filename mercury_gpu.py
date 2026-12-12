#!/usr/bin/env python3
"""Conda Python driver for the single-GPU Mercury two-ion Hall-MHD solver."""
from pathlib import Path
import os
from mercury_workflow.paths import PROJECT, ROOT, WORK_ROOT, BUILD_ROOT, RUNTIME_ROOT
from mercury_workflow.models import MODELS
# TMP remains an alias for the low-level CLI and historical validation scripts.
TMP = WORK_ROOT
def confined(path):
    path = Path(path).expanduser().resolve()
    if not path.is_relative_to(TMP.resolve()):
        raise ValueError(f"Generated files must be inside installation {WORK_ROOT}: {path}")
    return path
def environment():
    WORK_ROOT.mkdir(parents=True, exist_ok=True)
    for name in ("cache", "home", "mpi", "shm"):
        confined(RUNTIME_ROOT / name).mkdir(parents=True, exist_ok=True)
    mpi = os.environ.get("MERCURY_MPI_ROOT", "")
    cuda = os.environ.get("CUDA_HOME", "")
    updates = {
        "MERCURY_WORK_ROOT": str(WORK_ROOT), "MERCURY_BUILD_ROOT": str(BUILD_ROOT),
        "TMPDIR": str(RUNTIME_ROOT), "TMP": str(RUNTIME_ROOT), "TEMP": str(RUNTIME_ROOT),
        "HOME": str(RUNTIME_ROOT/"home"), "XDG_CACHE_HOME": str(RUNTIME_ROOT/"cache"),
        "CUDA_CACHE_PATH": str(RUNTIME_ROOT/"cache/cuda"), "PYTHONDONTWRITEBYTECODE": "1",
        "MPLCONFIGDIR": str(RUNTIME_ROOT/"cache/matplotlib"),
        "OMPI_MCA_btl_sm_backing_directory": str(RUNTIME_ROOT/"shm"),
        "OMPI_MCA_orte_tmpdir_base": str(RUNTIME_ROOT/"mpi"),
        "PMIX_MCA_ptl_base_tmpdir": str(RUNTIME_ROOT/"mpi"),
        "PRTE_MCA_prte_tmpdir_base": str(RUNTIME_ROOT/"mpi"),
        "OMPI_ALLOW_RUN_AS_ROOT": "1", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
        "CUBLAS_WORKSPACE_CONFIG": ":4096:8", "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    os.environ.update(updates)
    if mpi:
        os.environ.update(OPAL_PREFIX=mpi, PRTE_PREFIX=mpi, PMIX_PREFIX=mpi)
    for prefix, libdir in ((mpi, "lib"), (cuda, "lib64")):
        if prefix:
            os.environ["PATH"] = f"{prefix}/bin:" + os.environ.get("PATH", "")
            os.environ["LD_LIBRARY_PATH"] = f"{prefix}/{libdir}:" + os.environ.get("LD_LIBRARY_PATH", "")
    os.chdir(WORK_ROOT)

environment()
import argparse
import ctypes as ct
import hashlib
import json
import re
import struct
import subprocess
import sys
import time
import numpy as np

DP = ct.POINTER(ct.c_double)
IP = ct.POINTER(ct.c_int64)
def ptr(a): return a.ctypes.data_as(DP)
def library(model="Mercury"):
    lib = ct.CDLL(str(BUILD_ROOT/MODELS[model]["library"]))
    lib.mg_create.argtypes = [ct.c_char_p, ct.c_int]; lib.mg_create.restype = ct.c_void_p
    lib.mg_destroy.argtypes = [ct.c_void_p]
    lib.mg_device.argtypes = [ct.c_void_p]; lib.mg_device.restype = ct.c_char_p
    lib.mg_error.restype = ct.c_char_p
    lib.mg_config_size.restype = ct.c_size_t
    lib.mg_step.argtypes = [ct.c_void_p, ct.c_double]; lib.mg_step.restype = ct.c_double
    lib.mg_info.argtypes = [ct.c_void_p, DP, IP]
    # Mercury passes the two species separately, the other models one species-major array.
    fields = 4 if model == "Mercury" else 3
    lib.mg_state.argtypes = [ct.c_void_p, *([DP]*fields), ct.c_int, ct.c_double, ct.c_int64]
    return lib
def read_bundle(path, lib, model="Mercury"):
    arrays = []
    for header in MODELS[model]["headers"]:
        arrays += re.findall(r"X\((int|V|double),(\w+)\)", (PROJECT/header).read_text())
    out = {}
    with open(path,"rb") as f:
        magic, version = struct.unpack("<QQ", f.read(16))
        expected = {"Mercury": 0x344750554352454D, "Lunar": 0x3152414E554C474D, "Mars": 0x315352414D55474D}[model]
        if magic != expected or version != 1: raise ValueError(f"Invalid {model} bundle")
        f.seek(lib.mg_config_size(),1)
        for typ, name in arrays:
            n, = struct.unpack("<Q",f.read(8))
            dtype = np.dtype("<i4" if typ == "int" else "<f8")
            factor = 3 if typ == "V" else 1
            a = np.fromfile(f, dtype=dtype, count=n*factor)
            if a.size != n*factor: raise ValueError("Truncated bundle")
            out[name] = a.reshape(-1,3) if typ == "V" else a
        if f.read(1): raise ValueError("Unexpected bundle data")
    return out
def digest(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""): h.update(block)
    return h.hexdigest()
def write_state(path, state, step, t, model="Mercury"):
    """Exchange file read by the native adapter (state_in=...)."""
    species = MODELS[model]["species"]
    nc, nf = len(state["U_"+species[0]]), len(state["Phi"])
    with open(path, "wb") as f:
        if model == "Mercury":
            f.write(struct.pack("<Qqqqd", 0x315354415443524D, nc, nf, step, t))
        else:
            f.write(struct.pack("<Qqqqqd", 0x315441545344484D, len(species), nc, nf, step, t))
        for key in [*("U_"+s for s in species), "Phi"]:
            np.asarray(state[key], dtype="<f8").tofile(f)
class Solver:
    def __init__(self,bundle,device=0,model="Mercury"):
        self.model=model;self.species=MODELS[model]["species"]
        self.bundle=Path(bundle).resolve();self.lib=library(model)
        self.mesh=read_bundle(self.bundle,self.lib,model)
        self.hash=digest(self.bundle)
        self.handle=self.lib.mg_create(os.fsencode(self.bundle),device)
        if not self.handle: raise RuntimeError(self.lib.mg_error().decode())
        self.device=self.lib.mg_device(self.handle).decode()
    def close(self):
        if self.handle: self.lib.mg_destroy(self.handle);self.handle=None
    def info(self):
        x=np.zeros(4);i=np.zeros(6,dtype=np.int64)
        self.lib.mg_info(self.handle,ptr(x),i.ctypes.data_as(IP))
        out=dict(time=float(x[0]),dt=float(x[1]),induction_residual=float(x[2]),
                 gamma=float(x[3]),nc=int(i[0]),nf=int(i[1]),ne=int(i[2]),
                 step=int(i[3]),induction_iterations=int(i[4]))
        if self.model=="Lunar": out["floored"]=int(i[5])   # cells lifted to the density floor since (re)start
        return out
    def _buffers(self, info):
        nc=info["nc"]
        if self.model=="Mercury":
            return [np.empty((nc,5)),np.empty((nc,5)),np.empty(info["nf"]),np.empty(info["ne"])]
        return [np.empty((len(self.species),nc,5)),np.empty(info["nf"]),np.empty(info["ne"])]
    def keys(self):
        return [*("U_"+s for s in self.species), "Phi", "correction"]
    def state(self):
        arrays=self._buffers(self.info())
        if self.lib.mg_state(self.handle,*(ptr(a) for a in arrays),0,0.,0):
            raise RuntimeError(self.lib.mg_error().decode())
        if self.model!="Mercury":
            arrays=[*arrays[0],arrays[1],arrays[2]]
        return dict(zip(self.keys(),arrays))
    def step(self,cap):
        dt=self.lib.mg_step(self.handle,cap)
        if dt<=0: raise RuntimeError(self.lib.mg_error().decode())
        return dt
    def diagnostics(self,state=None):
        state=self.state() if state is None else state
        info=self.info();m=self.mesh;fluid=m["mat"]==0;V=m["vol"]
        total=state["Phi"]+m["pbg"];vals=m["cs"]*total[m["cf"]]
        div=np.add.reduceat(vals,m["cp"][:-1])
        den=np.add.reduceat(np.abs(total[m["cf"]]),m["cp"][:-1])
        info["divB_relative"]=float(np.max(np.abs(div)/np.maximum(den,1e-300)))
        info["divB_per_volume"]=float(np.max(np.abs(div)/V))
        info["finite"]=all(bool(np.isfinite(a).all()) for a in state.values())
        for species in self.species:
            u=state["U_"+species][fluid];rho=u[:,0]
            pressure=(info["gamma"]-1)*(u[:,4]-.5*np.sum(u[:,1:4]**2,axis=1)/rho)
            info["min_rho_"+species]=float(rho.min())
            info["min_p_"+species]=float(pressure.min())
            info["mass_"+species]=float(np.sum(rho*V[fluid]))
            if self.model!="Mercury":
                info["max_rho_"+species]=float(rho.max())
                info["max_u_"+species]=float(np.max(np.linalg.norm(u[:,1:4],axis=1)/rho))
        if self.model!="Mercury":
            b=np.add.reduceat(m["recon"]*state["Phi"][m["cf"]][:,None],m["cp"][:-1],axis=0)+m["bg"]
            info["max_B"]=float(np.max(np.linalg.norm(b[fluid],axis=1)))
        return info
    def save(self,path):
        path=confined(path);path.parent.mkdir(parents=True,exist_ok=True)
        info=self.info();state=self.state();temporary=confined(str(path)+".tmp")
        with temporary.open("wb") as f:
            np.savez(f,version=np.array(1),bundle_sha256=self.hash,time=info["time"],step=info["step"],**state)
        os.replace(temporary,path)
        raw=confined(path.with_suffix(".state"))
        write_state(raw,state,info["step"],info["time"],self.model)
        return self.diagnostics(state)
    def restore(self,path):
        with np.load(path,allow_pickle=False) as z:
            if int(z["version"])!=1 or str(z["bundle_sha256"])!=self.hash:
                raise ValueError("Checkpoint version or mesh/physics bundle mismatch")
            info=self.info();nc=info["nc"]
            shapes=[*([(nc,5)]*len(self.species)),(info["nf"],),(info["ne"],)]
            a=[np.ascontiguousarray(z[k],dtype=np.float64) for k in self.keys()]
            if any(x.shape!=shape or not np.isfinite(x).all() for x,shape in zip(a,shapes)):
                raise ValueError("Invalid checkpoint arrays")
            t=float(z["time"]);step=int(z["step"])
            if not np.isfinite(t) or step<0: raise ValueError("Invalid checkpoint time/step")
            if self.model!="Mercury":
                a=[np.ascontiguousarray(np.stack(a[:-2])),a[-2],a[-1]]
            if self.lib.mg_state(self.handle,*(ptr(x) for x in a),1,t,step):
                raise RuntimeError(self.lib.mg_error().decode())
Mercury = Solver  # the Mercury tools construct Mercury(bundle, device)

def command(args,log):
    with confined(log).open("w") as f:
        result=subprocess.run([str(a) for a in args],cwd=TMP,stdout=f,stderr=subprocess.STDOUT)
    tail=Path(log).read_text(errors="replace").splitlines()[-5:]
    print("\n".join(tail),flush=True)
    if result.returncode: raise RuntimeError(f"Command failed ({result.returncode}); see {log}")
def prepare_case(a):
    work=confined(TMP/"run"/a.name)
    work.mkdir(parents=True,exist_ok=True)
    if (work/"mercury.bundle").exists(): raise ValueError(f"Case already exists: {work}; choose a new --name")
    template=PROJECT/"reference/case_template/Mercury"
    overrides=list(a.set)
    geometry = Path(a.geometry).resolve() if a.geometry else work/"geometry"
    if not a.geometry:
        command([BUILD_ROOT/"Preprocess/mpcns_pre",template/"01_Meshgen/mesh.txt",
                 f"cs_ncube={a.ncube}",f"cs_nr={a.nr}",f"cs_nsolid={a.nsolid}",
                 "proc_num=1","write_vtk=0",f"output_dir={work/'geometry'}"],work/"mesh.log")
    argv=[BUILD_ROOT/"mercury_export",template/"02_MercuryRun/physics.txt",template/"02_MercuryRun/numerics.txt",
          *overrides,f"geometry_dir={geometry}",f"bundle={work/'mercury.bundle'}",
          f"cpu_steps={a.cpu_steps}",f"max_Time={a.end_time}",f"output_dir={work/'cpu_output'}","write_vtk=0"]
    command(argv,work/"export.log")
    metadata={"command":[str(x) for x in argv],"overrides":overrides,"ncube":a.ncube,"nr":a.nr,"nsolid":a.nsolid,
              "bundle_sha256":digest(work/"mercury.bundle"),"geometry":str(geometry)}
    (work/"case.json").write_text(json.dumps(metadata,indent=2))
    print(f"Prepared {work/'mercury.bundle'}",flush=True)

def read_state(path):
    with open(path,"rb") as f:
        magic,n,nf,step,t=struct.unpack("<Qqqqd",f.read(40))
        if magic!=0x315354415443524D: raise ValueError("Invalid state magic")
        h=np.fromfile(f,"<f8",5*n).reshape(n,5);na=np.fromfile(f,"<f8",5*n).reshape(n,5);phi=np.fromfile(f,"<f8",nf)
    return {"U_H":h,"U_Na":na,"Phi":phi,"step":step,"time":t}
def compare(cpu,gpu):
    out={}
    if cpu["step"]!=gpu["step"]: raise ValueError("Step count differs")
    out["time_abs"]=abs(cpu["time"]-gpu["time"])
    for key in ("U_H","U_Na","Phi"):
        a,b=cpu[key],gpu[key]
        out[key]={"linf_abs":float(np.max(np.abs(a-b))),
                  "l2_relative":float(np.linalg.norm(a-b)/max(np.linalg.norm(a),1e-300))}
    return out
def run_case(a):
    if a.steps<=0 or a.end_time<=0 or a.dt_max<=0 or a.log_every<=0:raise ValueError("steps, times and log interval must be positive")
    bundle=Path(a.bundle).resolve();work=confined(a.output or bundle.parent/"gpu")
    work.mkdir(parents=True,exist_ok=True)
    if (work/"final.npz").exists():raise ValueError("Output already has final.npz; choose a new --output")
    solver=Mercury(bundle,a.device)
    try:
        if a.restart:solver.restore(a.restart)
        start_info=solver.info();start=time.perf_counter();iterations=0;worst=0.;dts=[]
        print(json.dumps({"backend":"CUDA float64", "device":solver.device, **start_info}),flush=True)
        with (work/"diagnostics.jsonl").open("w") as log:
            for k in range(a.steps):
                now=solver.info()["time"]
                if now>=a.end_time:break
                dt=solver.step(min(a.dt_max,a.end_time-now));dts.append(dt)
                info=solver.info();iterations+=info["induction_iterations"];worst=max(worst,info["induction_residual"])
                if (k+1)%a.log_every==0:
                    diag=solver.diagnostics();line=json.dumps(diag,allow_nan=False);log.write(line+"\n");log.flush();print(line,flush=True)
                if a.checkpoint_every and (k+1)%a.checkpoint_every==0:solver.save(work/"latest.npz")
            wall=time.perf_counter()-start
            final=solver.save(work/"final.npz")
            report={"backend":"CUDA float64","device":solver.device,"bundle":str(bundle),"bundle_sha256":solver.hash,
                    "start_step":start_info["step"],"steps_run":len(dts),"wall_seconds":wall,
                    "target_time":a.end_time,"stop_reason":"end_time" if final["time"]>=a.end_time else "step_limit",
                    "seconds_per_step":wall/max(len(dts),1),"gmres_iterations_total":iterations,"gmres_worst_relative_residual":worst,**final}
            (work/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
            np.savetxt(work/"dts.txt",dts,fmt="%.17g")
            if a.compare:
                values=compare(read_state(a.compare),read_state(work/"final.state"))
                (work/"comparison.json").write_text(json.dumps(values,indent=2));print(json.dumps(values),flush=True)
                if values["time_abs"]>1e-9 or any(values[k]["l2_relative"]>a.tolerance for k in ("U_H","U_Na","Phi")):
                    raise RuntimeError("CPU/GPU comparison exceeded tolerance")
            print(json.dumps(report,allow_nan=False),flush=True)
    finally:solver.close()


def convert_checkpoint(a):
    case=Path(a.case).resolve();metadata=json.loads((case/"case.json").read_text())
    bundle=case/"mercury.bundle";work=confined(a.output);work.mkdir(parents=True,exist_ok=True)
    if (work/"fields_final.unsb").exists():raise ValueError("Conversion output exists; choose a new --output")
    with np.load(a.checkpoint,allow_pickle=False) as z:
        if int(z["version"])!=1 or str(z["bundle_sha256"])!=digest(bundle):
            raise ValueError("Checkpoint does not belong to this case")
        h,na,phi=(np.ascontiguousarray(z[k],dtype="<f8") for k in ("U_H","U_Na","Phi"))
        if h.ndim!=2 or h.shape[1]!=5 or na.shape!=h.shape or phi.ndim!=1:
            raise ValueError("Invalid checkpoint dimensions")
        if any(not np.isfinite(x).all() for x in (h,na,phi)):raise ValueError("Non-finite checkpoint")
        raw=work/"converted.state"
        with raw.open("wb") as f:
            f.write(struct.pack("<Qqqqd",0x315354415443524D,len(h),len(phi),int(z["step"]),float(z["time"])))
            for value in (h,na,phi):value.tofile(f)
    argv=metadata["command"]+[f"state_in={raw}",f"output_dir={work}","cpu_steps=0","write_vtk=1"]
    command(argv,work/"convert.log")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    b=sub.add_parser("build")
    p=sub.add_parser("prepare");p.add_argument("--name",required=True);p.add_argument("--ncube",type=int,default=12)
    p.add_argument("--nr",type=int,default=28);p.add_argument("--nsolid",type=int,default=4)
    p.add_argument("--geometry",help="Existing single-rank geometry directory (read only)")
    p.add_argument("--cpu-steps",type=int,default=0);p.add_argument("--end-time",type=float,default=25.)
    p.add_argument("--set",action="append",default=[])
    r=sub.add_parser("run");r.add_argument("bundle");r.add_argument("--device",type=int,default=0)
    r.add_argument("--steps",type=int,default=100);r.add_argument("--end-time",type=float,default=25.)
    r.add_argument("--dt-max",type=float,default=1e100);r.add_argument("--log-every",type=int,default=100)
    r.add_argument("--output");r.add_argument("--restart");r.add_argument("--checkpoint-every",type=int,default=0)
    r.add_argument("--compare");r.add_argument("--tolerance",type=float,default=1e-7)
    c=sub.add_parser("convert");c.add_argument("case");c.add_argument("checkpoint");c.add_argument("--output",required=True)
    a=parser.parse_args()
    if a.command=="build":command(["bash",PROJECT/"tools/build.sh"],TMP/"build.log")
    elif a.command=="prepare":prepare_case(a)
    elif a.command=="run":run_case(a)
    elif a.command=="convert":convert_checkpoint(a)
if __name__=="__main__":
    try:main()
    except Exception as exc:print(f"ERROR: {exc}",file=sys.stderr);sys.exit(1)
