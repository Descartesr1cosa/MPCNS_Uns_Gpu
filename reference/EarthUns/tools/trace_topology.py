"""Independent, bounded field-line connectivity check of an Earth final snapshot.

Interpolate the perturbation b only; add the analytical dipole at each query.
This is a diagnostic interpolation, NOT a divergence-preserving solver or proof
of a resolved separatrix. Two neighbour counts and step sizes expose sensitivity.
"""
import argparse
import ast
import csv
import json
import os
from pathlib import Path
from run_paths import checked_work_directory
for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.spatial import cKDTree


def dipole(points, moment):
    r2 = np.sum(points*points, axis=1)
    return (3*np.sum(points*moment, axis=1)[:, None]*points/r2[:, None]-moment)/(r2**1.5)[:, None]


def trace(field, seeds, inner_radius, outside, step=.1, max_length=160):
    """Vectorized midpoint tracing in both directions; no threaded queries."""
    n = len(seeds)
    points = np.concatenate((seeds, seeds)).copy()
    direction = np.r_[np.ones(n), -np.ones(n)]
    state = np.zeros(2*n, dtype=int)  # 1 inner, 2 outer, 3 null/unsupported, 4 length limit
    for _ in range(int(max_length/step)):
        active = np.flatnonzero(state == 0)
        if not len(active):
            break
        x = points[active]
        inside = np.linalg.norm(x, axis=1) <= inner_radius
        out = outside(x)
        state[active[inside]] = 1
        state[active[out & ~inside]] = 2
        active = active[~(inside | out)]
        if not len(active):
            continue
        x = points[active]
        b = field(x)
        norm = np.linalg.norm(b, axis=1)
        valid = np.isfinite(norm) & (norm > 1e-12)
        state[active[~valid]] = 3
        active, x, b, norm = active[valid], x[valid], b[valid], norm[valid]
        mid = x + (.5*step*direction[active]/norm)[:, None]*b
        bm = field(mid)
        nm = np.linalg.norm(bm, axis=1)
        valid = np.isfinite(nm) & (nm > 1e-12)
        state[active[~valid]] = 3
        points[active[valid]] = x[valid]+(step*direction[active[valid]]/nm[valid])[:, None]*bm[valid]
    state[state == 0] = 4
    codes = np.column_stack((state[:n], state[n:]))
    labels = ['closed' if np.all(c == 1) else 'IMF' if np.all(c == 2)
              else 'open' if set(c) == {1, 2} else 'unknown' for c in codes]
    return labels, codes.tolist()


def bracket(xs, labels):
    closed = [i for i, label in enumerate(labels) if label == 'closed']
    if not closed or closed[0] != 0 or closed != list(range(closed[-1]+1)):
        return None
    j = closed[-1]+1
    if j >= len(xs) or labels[j] == 'unknown':
        return None
    return [float(xs[j-1]), float(xs[j])]


def config(path):
    return dict(line.split(':', 1) for line in path.read_text().splitlines() if ':' in line and not line.startswith('#'))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('work', type=Path, help='one run_convergence study directory')
    ap.add_argument('--panel', type=int, choices=(3,5,7), default=5)
    ap.add_argument('--plots', action='store_true')
    args = ap.parse_args()
    work = checked_work_directory(args.work, ap)
    folder = work/f'n{args.panel}'
    rows = []
    for path in sorted((folder/'solution').glob('cells_final_r*.csv')):
        with path.open(encoding='utf-8-sig', newline='') as f:
            rows.extend({k: float(v) for k,v in r.items()} for r in csv.DictReader(f))
    if not rows or len({r['gid'] for r in rows}) != len(rows):
        ap.error('missing or duplicate owned cell data')
    if 'bx_nT' not in rows[0]:
        ap.error('requires explicit perturbation b output; do not subtract an analytical dipole from old total cell averages')
    prm, mesh = config(folder/'run.yml'), config(folder/'mesh.yml')
    tilt = np.deg2rad(float(prm.get('earth_dipole_tilt_deg', 0)))
    moment = -float(prm.get('earth_dipole_eq_nT', 30000))*np.array([np.sin(tilt),0,np.cos(tilt)])
    inner = float(mesh['cs_r_in'])
    lo, hi = np.array(ast.literal_eval(mesh['cs_ell_lo'])), np.array(ast.literal_eval(mesh['cs_ell_hi']))
    center, axes = .5*(lo+hi), .5*(hi-lo)
    outside = lambda x: np.sum(((x-center)/axes)**2, axis=1) >= 1
    centers = np.array([[r[q] for q in ('x_Re','y_Re','z_Re')] for r in rows])
    perturb = np.array([[r[q] for q in ('bx_nT','by_nT','bz_nT')] for r in rows])
    lengths = np.cbrt([r['volume_Re3'] for r in rows])
    tree = cKDTree(centers)
    axis = sorted(r['x_Re'] for r in rows if r['x_Re']>0 and abs(r['y_Re'])<1e-8 and abs(r['z_Re'])<1e-8)
    xs = np.arange(max(inner+.5, axis[0]), min(18., axis[-1])+.001, .25)
    seeds = np.column_stack((xs,np.zeros_like(xs),np.zeros_like(xs)))
    status = dict(line.split('=',1) for line in (folder/'solution/run_status.txt').read_text().splitlines() if '=' in line)
    result = {'time_s': float(status['time_s']), 'solver_stop': status['stop'],
              'qualification': 'interpolation-sensitive connectivity support, not a resolved topological surface',
              'inner_stop_radius_Re': inner, 'seed_spacing_Re': .25, 'methods': []}
    for neighbours, step in ((8,.12),(16,.06)):
        def field(x):
            distance, index = tree.query(x, k=neighbours, workers=1)
            weights = 1/np.maximum(distance, 1e-10)**2
            values = np.sum(weights[:,:,None]*perturb[index],axis=1)/np.sum(weights,axis=1)[:,None]
            values += dipole(x,moment)
            values[distance[:,0] > 2*lengths[index[:,0]]] = np.nan
            return values
        labels,codes = trace(field,seeds,inner,outside,step)
        result['methods'].append({'neighbours': neighbours, 'step_Re': step,
                                  'last_closed_bracket_Re': bracket(xs,labels),
                                  'seeds': [{'x_Re': float(x), 'connectivity': label, 'end_codes': code}
                                            for x,label,code in zip(xs,labels,codes)]})
    br = [m['last_closed_bracket_Re'] for m in result['methods']]
    result['bracket_union_Re'] = [min(b[0] for b in br),max(b[1] for b in br)] if all(br) else None
    result['classification_agreement_fraction'] = sum(a['connectivity']==b['connectivity']
        for a,b in zip(result['methods'][0]['seeds'],result['methods'][1]['seeds']))/len(xs)
    output = work/f'topology_n{args.panel}.json'
    output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('Topology',folder.name,'brackets',br,'agreement',result['classification_agreement_fraction'])
    if args.plots:
        os.environ['MPLCONFIGDIR'] = str(work/'tmp/matplotlib')
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(10,3),constrained_layout=True)
        values={'closed':0,'open':1,'IMF':2,'unknown':3}
        for j,m in enumerate(result['methods']):
            ax.plot(xs,[values[s['connectivity']]+j*.08 for s in m['seeds']],'.-',label=f"k={m['neighbours']}, step={m['step_Re']} Re")
        ax.set(xlabel='Sunward seed x [Re]',yticks=list(values.values()),yticklabels=list(values),
               title=f"Connectivity at t={result['time_s']:.1f} s (perturbation interpolation; mesh uncertainty remains)")
        ax.legend();ax.grid(alpha=.2);fig.savefig(work/f'topology_n{args.panel}.png',dpi=150);plt.close(fig)


if __name__ == '__main__':
    main()
