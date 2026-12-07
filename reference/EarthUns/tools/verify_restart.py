"""Bounded end-to-end Earth checkpoint -> local refinement -> MPI continuation.

At most 8232 base cells, one/two MPI ranks, 60 s startup and 30 s continuation.
All generated data stays in a new work directory under workspace/Run.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
from run_paths import BUILD_ROOT, checked_work_directory
import subprocess
import time


def write_config(path, values):
    path.write_text(''.join(f'{k}: {v}\n' for k, v in values.items()), encoding='utf-8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--build', type=Path, default=BUILD_ROOT)
    ap.add_argument('--mpiexec', default='mpiexec')
    ap.add_argument('--spherical-snap', action='store_true', help='also move refined vertices radially; changes the geometry')
    ap.add_argument('--panel', type=int, choices=(3,5,7), default=5)
    args = ap.parse_args()
    work = checked_work_directory(args.work, ap)
    if work.exists() and any(work.iterdir()):
        ap.error('choose a new empty work directory')
    work.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    suffix = '.exe' if os.name == 'nt' else ''
    pre = args.build.resolve()/('Preprocess/mpcns_pre'+suffix)
    solver = args.build.resolve()/('EarthUns/EarthUns'+suffix)
    results = []

    def execute(folder, stage, command):
        start = time.monotonic()
        with (folder/(stage+'.log')).open('w', encoding='utf-8') as log:
            proc = subprocess.run(list(map(str, command)), cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=120)
        results.append(dict(folder=folder.name, stage=stage, returncode=proc.returncode, seconds=time.monotonic()-start))
        (work/'verification.json').write_text(json.dumps(results, indent=2))
        if proc.returncode:
            raise RuntimeError(f'{stage} failed; see {folder/(stage+".log")}')

    coarse = work/'coarse'; coarse.mkdir()
    radial = 4*args.panel
    mesh = dict(task='generate', mesh_source='cubed_sphere', cs_ncube=args.panel, cs_nr=radial, cs_nsolid=0,
                cs_r_in=3.5, cs_r_surf=0, cs_r_stretch=(1.12**13)**(1/(radial-1)), cs_ellipsoid='true',
                cs_ell_lo='[-40,-25,-25]', cs_ell_hi='[20,25,25]', proc_num=1,
                partition_method='rcb', write_vtk='false', output_dir='geometry')
    physics = dict(task='run', nproc=1, geometry_dir='geometry', output_dir='solution',
                   gamma=5/3, sw_n_cc=5, sw_p_nPa=.007, sw_u_kms='[-400,0,0]', sw_B_nT='[0,-2.5,5]',
                   earth_initialization='magnetosphere', earth_inner_n_cc=350, earth_inner_p_nPa=.0048,
                   earth_transition_r=8, earth_transition_width=2, earth_initial_density_power=6,
                   earth_initial_density_radius=3.5, earth_initial_background_n_cc=1,
                   earth_riemann='hybrid', earth_hlld_min_beta=1, earth_inner_bc='reflect',
                   earth_second_order=1, earth_ct_scheme='contact', earth_ct_energy_flux=1,
                   earth_solar_wind_boundary=1, earth_screen_radius=12, earth_screen_width=4,
                   earth_end_time_s=60, earth_sample_interval_s=10, earth_wall_limit_s=90,
                   max_Nstep=2000, log_every=10, write_vtk='false', earth_write_csv='true', write_fields='true')
    write_config(coarse/'mesh.yml', mesh); write_config(coarse/'run.yml', physics)
    execute(coarse, 'mesh', [pre, 'mesh.yml'])
    execute(coarse, 'solver', [args.mpiexec, '-n', 1, solver, 'run.yml'])
    with (coarse/'solution/diagnostics.csv').open() as f: coarse_final = list(csv.DictReader(f))[-1]
    if abs(float(coarse_final['time_s'])-60)>1e-9: raise RuntimeError('coarse run did not reach 60 s')
    for level in (2, 3):
        fine = work/f'level{level}'; fine.mkdir()
        refinement = dict(task='refine', coarse_dir='../coarse/geometry', coarse_fields='../coarse/solution/fields_final.unsb',
                          output_dir='geometry', proc_num=2, partition_method='rcb', write_vtk='false',
                          refine_max_level=level, refine_spherical_snap=int(args.spherical_snap), refine_balance_2to1='true',
                          refine_prolong_linear=int(level==3), refine_region_1='box 7 -12 -12 18 12 12 2',
                          refine_region_2='box -30 -10 -3 -6 10 3 2')
        if level==3: refinement['refine_region_3']='box 9 -4 -4 16 4 4 3'
        write_config(fine/'refine.yml', refinement)
        refined_physics = dict(physics, nproc=2, init_fields='geometry/fine_fields.unsb', earth_end_time_s=90,
                               earth_sample_interval_s=10, max_Nstep=2000, log_every=20, restart_step=200)
        write_config(fine/'run.yml', refined_physics)
        execute(fine, 'refine', [pre, 'refine.yml'])
        execute(fine, 'solver', [args.mpiexec, '-n', 2, solver, 'run.yml'])
        with (fine/'solution/diagnostics.csv').open() as f: diagnostics = list(csv.DictReader(f))
        first, last = diagnostics[0], diagnostics[-1]
        assert abs(float(first['time_s'])-60)<1e-9
        assert first['step']==coarse_final['step']
        assert abs(float(last['time_s'])-90)<1e-9
        for key in ('mass_nd','E1_nd'):
            assert abs(float(first[key])/float(coarse_final[key])-1)<1e-11, key
        for d in diagnostics:
            assert all(math.isfinite(float(d[k])) for k in ('divB_relative','rho_min_nd','p_min_nd'))
            assert float(d['divB_relative'])<1e-10
            assert float(d['rho_min_nd'])>0 and float(d['p_min_nd'])>0
            assert abs(float(d['mass_balance_error']))<1e-10
            assert abs(float(d['E1_balance_error']))<1e-10
        results.append(dict(level=level, checks='passed', first_time_s=float(first['time_s']),
                            final_time_s=float(last['time_s']), first_step=int(first['step']), final_step=int(last['step']),
                            divB=float(last['divB_relative']), mass_error=float(last['mass_balance_error']), E1_error=float(last['E1_balance_error'])))
        (work/'verification.json').write_text(json.dumps(results, indent=2))
        print(f'Level {level}: checkpoint time/step, global conservation, positive state and 2-rank continuation passed', flush=True)


if __name__=='__main__': main()
