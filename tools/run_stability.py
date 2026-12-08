#!/usr/bin/env python3
"""Bounded GPU stability run with separate compute/diagnostic/checkpoint timing."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import mercury_gpu as mg
import argparse,ctypes as ct,json,time,os,traceback
import numpy as np
a=argparse.ArgumentParser()
a.add_argument('bundle');a.add_argument('--output',required=True)
a.add_argument('--steps',type=int,default=200);a.add_argument('--end-time',type=float,default=25.6)
a.add_argument('--device',type=int,default=0);a.add_argument('--sample-every',type=int,default=50)
a.add_argument('--checkpoint-every',type=int,default=500);a.add_argument('--restart')
a.add_argument('--wall-seconds',type=float,default=7200)
args=a.parse_args()
out=mg.confined(args.output);out.mkdir(parents=True,exist_ok=True)
if (out/'summary.json').exists():raise RuntimeError('Choose a fresh output directory')
(out/'pid').write_text(str(os.getpid()))
cuda=ct.CDLL(str(Path(os.environ.get('CUDA_HOME','/usr/local/cuda'))/'lib64/libcudart.so'))
cuda.cudaMemGetInfo.argtypes=[ct.POINTER(ct.c_size_t),ct.POINTER(ct.c_size_t)]
def memory():
    free,total=ct.c_size_t(),ct.c_size_t()
    rc=cuda.cudaMemGetInfo(ct.byref(free),ct.byref(total))
    if rc:raise RuntimeError('cudaMemGetInfo error '+str(rc))
    return dict(gpu_used_bytes=total.value-free.value,gpu_free_bytes=free.value,gpu_total_bytes=total.value)
def write_status(data):
    tmp=out/'status.json.tmp';tmp.write_text(json.dumps(data,indent=2,allow_nan=False));os.replace(tmp,out/'status.json')
solver=None;start=time.perf_counter();compute_s=diagnostic_s=checkpoint_s=0.;steps=[];samples=[];failure=None;stop='step_limit'
initial=None;init_s=None;checkpoint_path=None
try:
    solver=mg.Mercury(args.bundle,args.device)
    if args.restart:solver.restore(args.restart)
    init_s=time.perf_counter()-start
    initial=solver.info()
    start=time.perf_counter()
    old=None;oldtime=None;initial_dt=None;checkpoint_path=None
    def sample():
        global old,oldtime,diagnostic_s
        t=time.perf_counter();state=solver.state();d=solver.diagnostics(state)
        if old is not None:
            dt=d['time']-oldtime;fluid=solver.mesh['mat']==0;V=solver.mesh['vol'][fluid]
            for name in ['H','Na']:
                rho=state['U_'+name][fluid,0];dr=rho-old['U_'+name][fluid,0]
                d['sample_relative_rho_rate_'+name]=float(np.sqrt(np.sum(V*dr*dr)/max(np.sum(V*rho*rho),1e-300))/dt)
            phi=state['Phi'];change=phi-old['Phi'];total=phi+solver.mesh['pbg']
            d['sample_relative_Phi_rate']=float(np.linalg.norm(change)/max(np.linalg.norm(total),1e-300)/dt)
            d['sample_delta_time']=dt
        old=state;oldtime=d['time'];d.update(memory())
        if steps:
            tail=steps[-args.sample_every:]
            d.update(window_compute_s_per_step=float(np.mean([x['compute_seconds'] for x in tail])),
                     window_gmres_iterations_mean=float(np.mean([x['induction_iterations'] for x in tail])),
                     window_gmres_residual_max=max(x['induction_residual'] for x in tail))
        samples.append(d);diagnostic_s+=time.perf_counter()-t
        write_status({'status':'running','compute_seconds':compute_s,'diagnostic_seconds':diagnostic_s,
                      'checkpoint_seconds':checkpoint_s,'wall_seconds':time.perf_counter()-start,**d})
        with (out/'diagnostics.jsonl').open('a') as f:f.write(json.dumps(d,allow_nan=False)+'\n')
        print(json.dumps(d,allow_nan=False),flush=True)
        if not d['finite'] or min(d['min_rho_H'],d['min_rho_Na'],d['min_p_H'],d['min_p_Na'])<=0:
            raise RuntimeError('Non-finite/non-positive state')
        if d['divB_relative']>1e-8:raise RuntimeError('Relative divB exceeded 1e-8')
    sample()
    with (out/'steps.jsonl').open('w',buffering=1) as stepfile:
        for k in range(args.steps):
            info=solver.info()
            if info['time']>=args.end_time:stop='end_time';break
            if time.perf_counter()-start>=args.wall_seconds:stop='wall_limit';break
            t=time.perf_counter()
            dt=solver.step(args.end_time-info['time'])
            elapsed=time.perf_counter()-t;compute_s+=elapsed
            row={**solver.info(),'compute_seconds':elapsed,**memory()}
            steps.append(row);stepfile.write(json.dumps(row,allow_nan=False)+'\n')
            if initial_dt is None:initial_dt=dt
            if dt<initial_dt*1e-6:raise RuntimeError('CFL step collapsed by more than 1e6')
            if (k+1)%args.sample_every==0:sample()
            if args.checkpoint_every>0 and (k+1)%args.checkpoint_every==0:
                t=time.perf_counter();solver.save(out/'latest.npz');checkpoint_s+=time.perf_counter()-t;checkpoint_path=str(out/'latest.npz')
    if not samples or samples[-1]['step']!=solver.info()['step']:sample()
    t=time.perf_counter();solver.save(out/'final.npz');checkpoint_s+=time.perf_counter()-t;checkpoint_path=str(out/'final.npz')
except Exception as exc:
    failure=str(exc);stop='failure';traceback.print_exc()
finally:
    if solver is not None:
        final=solver.info()
        summary={'status':'failed' if failure else 'completed','failure':failure,'stop_reason':stop,
          'bundle':str(Path(args.bundle).resolve()),'bundle_sha256':solver.hash,'device':solver.device,
          'initial':initial,'final':final,'steps_completed':len(steps),'compute_seconds':compute_s,
          'compute_seconds_per_step':compute_s/max(len(steps),1),'diagnostic_seconds':diagnostic_s,
          'checkpoint_seconds':checkpoint_s,'initialization_seconds':init_s,
          'wall_seconds_excluding_initialization':time.perf_counter()-start,
          'checkpoint':checkpoint_path,'last_diagnostics':samples[-1] if samples else None}
        if steps:
            summary.update(gmres_iterations_mean=float(np.mean([x['induction_iterations'] for x in steps])),
              gmres_iterations_max=max(x['induction_iterations'] for x in steps),
              gmres_residual_max=max(x['induction_residual'] for x in steps),
              dt_min=min(x['dt'] for x in steps),dt_max=max(x['dt'] for x in steps),
              gpu_used_bytes_min=min(x['gpu_used_bytes'] for x in steps),gpu_used_bytes_max=max(x['gpu_used_bytes'] for x in steps))
        (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False));write_status(summary)
        print(json.dumps(summary,allow_nan=False),flush=True);solver.close()
if failure:sys.exit(1)
