"""Server-side Earth diagnostics and actual polyhedral XY/XZ cuts.

The slices retain cell-centered finite-volume data; plotting does not smooth it.
Connectivity diagnostics use the existing independent perturbation interpolator.
"""
import argparse
import ast
import csv
import gzip
import json
import os
from pathlib import Path
import sys
import zipfile

os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('VTK_SMP_MAX_THREADS', '1')


def config(path):
    values = {}
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        line = line.split('#', 1)[0].strip()
        if ':' not in line:
            continue
        key, value = line.split(':', 1)
        try:
            values[key.strip()] = ast.literal_eval(value.strip())
        except (ValueError, SyntaxError):
            values[key.strip()] = value.strip()
    return values


def analyze(run, repo, out):
    sys.path.insert(0, str(repo / 'EarthUns/tools'))
    import analyze_convergence as ac
    prm = config(run / 'run.yml')
    sw = dict(n_cm3=prm['sw_n_cc'], p_nPa=prm['sw_p_nPa'],
              u_km_s=prm['sw_u_kms'], B_nT=prm['sw_B_nT'])
    solution = run / 'solution'
    status = dict(line.split('=', 1) for line in (solution / 'run_status.txt').read_text(encoding='utf-8-sig').splitlines() if '=' in line)
    diag = ac.read_csv(solution / 'diagnostics.csv')
    hist = ac.read_csv(solution / 'steady_history.csv')
    groups = ac.axis_history(solution)
    positions = {t: ac.boundaries(rows, sw) for t, rows in groups.items()}
    result = dict(run=str(run), status=status, references=ac.reference(sw),
                  final_boundaries=positions[max(positions)],
                  steady=ac.steady(hist, status, diag, positions),
                  max_relative_divB=max(d['divB_relative'] for d in diag),
                  max_mass_balance_error=max(abs(d['mass_balance_error']) for d in diag),
                  max_E1_balance_error=max(abs(d['E1_balance_error']) for d in diag),
                  min_sampled_density_nd=min(d['rho_min_nd'] for d in diag),
                  min_sampled_pressure_nd=min(d['p_min_nd'] for d in diag),
                  final_diagnostics=diag[-1],
                  positions=[dict(time_s=t, **p) for t, p in sorted(positions.items())])
    (out / 'analysis.json').write_text(json.dumps(result, indent=2, allow_nan=False))
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True)
    for ax, region, threshold in zip(axes, ('global', 'dayside'), (2, 1)):
        for field in ('rho', 'p', 'u', 'b'):
            rows = [h for h in hist if h['interval_s'] > 0]
            ax.semilogy([h['time_s'] for h in rows], [100*h[region+'_'+field] for h in rows], label=field)
        ax.axhline(threshold, color='k', linestyle='--', label=f'{threshold}% criterion')
        ax.set(xlabel='Physical time [s]', ylabel='Change over sampled interval [%]', title=region)
        ax.grid(alpha=.2); ax.legend()
    fig.suptitle('Temporal change diagnostics; stationary state not established' if not result['steady']['passed'] else 'Temporal acceptance checks passed')
    fig.savefig(out / 'temporal_changes.png', dpi=160); plt.close(fig)
    print('ANALYSIS', json.dumps({k: result[k] for k in ('status', 'final_boundaries', 'steady')}), flush=True)
    return result


def topology(run, repo, out):
    import numpy as np
    from scipy.spatial import cKDTree
    sys.path.insert(0, str(repo / 'EarthUns/tools'))
    import trace_topology as tt
    rows = []
    for path in sorted((run / 'solution').glob('cells_final_r*.csv')):
        with path.open(newline='') as f:
            rows += [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows or len({r['gid'] for r in rows}) != len(rows):
        raise ValueError('missing cells or duplicated owned global IDs')
    prm = config(run / 'run.yml')
    # Refined runs keep the original mesh description as base_mesh.yml.
    mesh = config(run / ('base_mesh.yml' if (run / 'base_mesh.yml').exists() else 'mesh.yml'))
    tilt = np.deg2rad(prm.get('earth_dipole_tilt_deg', 0))
    moment = -prm.get('earth_dipole_eq_nT', 30000) * np.array([np.sin(tilt), 0, np.cos(tilt)])
    inner = mesh['cs_r_in']
    lo, hi = np.array(mesh['cs_ell_lo']), np.array(mesh['cs_ell_hi'])
    center, radii = (lo+hi)/2, (hi-lo)/2
    outside = lambda x: np.sum(((x-center)/radii)**2, axis=1) >= 1
    centers = np.array([[r[q] for q in ('x_Re','y_Re','z_Re')] for r in rows])
    perturb = np.array([[r[q] for q in ('bx_nT','by_nT','bz_nT')] for r in rows])
    lengths = np.cbrt([r['volume_Re3'] for r in rows])
    tree = cKDTree(centers)
    xs = np.arange(inner+.5, 18.001, .25)
    seeds = np.column_stack((xs, np.zeros_like(xs), np.zeros_like(xs)))
    result = {'qualification': 'interpolation-sensitive connectivity, not a converged topological surface', 'methods': []}
    for neighbours, step in ((8,.12),(16,.06)):
        def field(x):
            distance, index = tree.query(x, k=neighbours, workers=1)
            weights = 1/np.maximum(distance, 1e-10)**2
            values = np.sum(weights[:,:,None]*perturb[index],axis=1)/weights.sum(axis=1)[:,None]
            values += tt.dipole(x,moment)
            values[distance[:,0] > 2*lengths[index[:,0]]] = np.nan
            return values
        labels, codes = tt.trace(field,seeds,inner,outside,step)
        result['methods'].append(dict(neighbours=neighbours, step_Re=step,
            last_closed_bracket_Re=tt.bracket(xs, labels),
            seeds=[dict(x_Re=float(x),connectivity=label,end_codes=code) for x,label,code in zip(xs,labels,codes)]))
    (out / 'topology.json').write_text(json.dumps(result, indent=2))
    print('TOPOLOGY', [m['last_closed_bracket_Re'] for m in result['methods']], flush=True)
    return result


def slices(pvtu, out, time_s):
    import numpy as np
    from vtkmodules.vtkIOXML import vtkXMLPolyDataWriter, vtkXMLPUnstructuredGridReader
    from vtkmodules.vtkCommonDataModel import vtkPlane, vtkPolyData
    from vtkmodules.vtkFiltersCore import vtkCutter, vtkTriangleFilter, vtkCleanPolyData
    from vtkmodules.util.numpy_support import vtk_to_numpy
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
    from matplotlib.patches import Circle
    reader = vtkXMLPUnstructuredGridReader(); reader.SetFileName(str(pvtu)); reader.Update()
    grid = reader.GetOutput()
    if grid.GetNumberOfCells() == 0:
        raise ValueError('VTK reader returned no cells')
    summary = {'source':str(pvtu), 'source_cells':grid.GetNumberOfCells(), 'time_s':time_s,
               'method':'Geometric plane/polyhedron intersection with original cell-centered values; no smoothing', 'planes':{}}
    for name, normal, dims in (('xy',(0,0,1),(0,1)),('xz',(0,1,0),(0,2))):
        plane = vtkPlane(); plane.SetOrigin(0,0,0); plane.SetNormal(*normal)
        cutter = vtkCutter(); cutter.SetCutFunction(plane); cutter.SetInputData(grid); cutter.GenerateTrianglesOff(); cutter.Update()
        cut = cutter.GetOutput()
        if cut.GetNumberOfCells() == 0:
            raise ValueError('empty '+name+' slice')
        # Hanging-node edges that lie exactly on the plane can yield point/line
        # intersections encoded as zero-area polygons. Retain the area-bearing
        # intersections and their original cell fields; do not average values.
        raw_cells = cut.GetNumberOfCells()
        cleaner = vtkCleanPolyData(); cleaner.SetInputData(cut)
        cleaner.ToleranceIsAbsoluteOn(); cleaner.SetAbsoluteTolerance(0.0)
        cleaner.Update(); cut = cleaner.GetOutput()
        raw_points = vtk_to_numpy(cut.GetPoints().GetData())
        valid = vtkPolyData(); valid.SetPoints(cut.GetPoints()); valid.Allocate(raw_cells)
        valid.GetCellData().CopyAllocate(cut.GetCellData(), raw_cells)
        for c in range(cut.GetNumberOfCells()):
            cell = cut.GetCell(c)
            if cell.GetCellDimension() != 2:
                continue
            q = np.array([raw_points[cell.GetPointId(i)] for i in range(cell.GetNumberOfPoints())])[:,dims]
            q = q-q[0]  # avoid cancellation for near-collinear intersections
            area = .5*abs(np.sum(q[:,0]*np.roll(q[:,1],-1)-q[:,1]*np.roll(q[:,0],-1)))
            if area <= 1e-12:
                continue
            new_id = valid.InsertNextCell(cell.GetCellType(), cell.GetPointIds())
            valid.GetCellData().CopyData(cut.GetCellData(), c, new_id)
        cut = valid
        if cut.GetNumberOfCells() == 0:
            raise ValueError('no area-bearing polygons in '+name+' slice')
        writer = vtkXMLPolyDataWriter(); writer.SetFileName(str(out/(name+'.vtp'))); writer.SetInputData(cut)
        writer.SetDataModeToAppended(); writer.SetCompressorTypeToZLib()
        if writer.Write() != 1:
            raise OSError('failed to write slice')
        points = vtk_to_numpy(cut.GetPoints().GetData())
        polys = [np.array([points[cut.GetCell(c).GetPointId(i)] for i in range(cut.GetCell(c).GetNumberOfPoints())]) for c in range(cut.GetNumberOfCells())]
        cd = cut.GetCellData()
        arrays = {cd.GetArrayName(i):vtk_to_numpy(cd.GetArray(i)) for i in range(cd.GetNumberOfArrays())}
        for key in ('n_cm3','p_nPa','u_km_s','B_nT','b_nT','plasma_beta'):
            if key not in arrays or len(arrays[key]) != len(polys) or not np.isfinite(arrays[key]).all():
                raise ValueError('missing, mismatched or nonfinite slice field '+key)
        coords = [p[:,dims] for p in polys]
        areas = [.5*abs(np.sum(p[:,0]*np.roll(p[:,1],-1)-p[:,1]*np.roll(p[:,0],-1))) for p in coords]
        if min(areas) <= 1e-14 or np.max(np.abs(points[:,2 if name=='xy' else 1])) > 1e-8:
            raise ValueError('degenerate or off-plane slice geometry')
        columns = ['x_Re','y_Re','z_Re','area_Re2','n_cm3','p_nPa','ux_km_s','uy_km_s','uz_km_s','Bx_nT','By_nT','Bz_nT','bx_nT','by_nT','bz_nT','plasma_beta']
        with gzip.open(out/(name+'_cells.csv.gz'),'wt',newline='') as f:
            w=csv.writer(f);w.writerow(columns)
            for c,p in enumerate(polys):
                w.writerow([*p.mean(axis=0),areas[c],arrays['n_cm3'][c],arrays['p_nPa'][c],*arrays['u_km_s'][c],*arrays['B_nT'][c],*arrays['b_nT'][c],arrays['plasma_beta'][c]])
        # Portable Tecplot FE triangle data, with physical fields cell centered.
        tri=vtkTriangleFilter();tri.SetInputData(cut);tri.Update();mesh=tri.GetOutput()
        pts=vtk_to_numpy(mesh.GetPoints().GetData()); data=mesh.GetCellData()
        physical=[vtk_to_numpy(data.GetArray(k)) for k in ('n_cm3','p_nPa','u_km_s','B_nT','b_nT','plasma_beta')]
        values=np.column_stack(physical)
        with gzip.open(out/(name+'.dat.gz'),'wt') as f:
            f.write('TITLE="Earth '+name+' at '+str(time_s)+' s"\nVARIABLES='+','.join('"'+x+'"' for x in columns[:3]+columns[4:])+'\n')
            f.write(f'ZONE N={len(pts)}, E={mesh.GetNumberOfCells()}, DATAPACKING=BLOCK, ZONETYPE=FETRIANGLE, VARLOCATION=([4-15]=CELLCENTERED)\n')
            for block in [*pts.T,*values.T]:
                for start in range(0,len(block),8): f.write(' '.join(f'{x:.10g}' for x in block[start:start+8])+'\n')
            for c in range(mesh.GetNumberOfCells()):
                cell=mesh.GetCell(c);f.write(' '.join(str(cell.GetPointId(i)+1) for i in range(3))+'\n')
        bnorm=np.linalg.norm(arrays['B_nT'],axis=1)
        fields=[('Density [cm^-3]',arrays['n_cm3'],'viridis','log'),('Thermal pressure [nPa]',arrays['p_nPa'],'magma','log'),
                ('Velocity Ux [km/s]',arrays['u_km_s'][:,0],'RdBu_r','sym'),('Magnetic Bz [nT]',arrays['B_nT'][:,2],'RdBu_r','sym'),
                ('Magnetic magnitude [nT]',bnorm,'viridis','log'),('Plasma beta',arrays['plasma_beta'],'magma','log')]
        fig,axes=plt.subplots(2,3,figsize=(16,9),constrained_layout=True)
        for ax,(title,values,cmap,mode) in zip(axes.flat,fields):
            if mode=='log':
                positive=values[values>0];vmin=max(float(np.quantile(positive,.005)),1e-12);vmax=max(float(np.quantile(positive,.995)),vmin*1.01);norm=LogNorm(vmin,vmax)
            else:
                bound=max(float(np.quantile(abs(values),.985)),1e-10);norm=TwoSlopeNorm(vmin=-bound,vcenter=0,vmax=bound)
            collection=PolyCollection(coords,array=values,cmap=cmap,norm=norm,edgecolors='none')
            ax.add_collection(collection);ax.add_patch(Circle((0,0),3.5,color='#30343b'))
            ax.set(xlim=(-40,20),ylim=(-25,25),xlabel='X [Re]',ylabel=('Y' if name=='xy' else 'Z')+' [Re]',title=title)
            ax.set_aspect('equal');ax.grid(alpha=.15);fig.colorbar(collection,ax=ax,shrink=.8,extend='both')
        fig.suptitle(f'Earth {name.upper()} plane | t = {time_s:g} s | cell-centered geometric cut (no smoothing)',fontsize=14)
        fig.savefig(out/(name+'.png'),dpi=170);plt.close(fig)
        summary['planes'][name]={'polygons':len(polys),'points':len(points),'discarded_zero_area_intersections':raw_cells-len(polys),'area_Re2':sum(areas),'min_polygon_area_Re2':min(areas),'file_bytes':{p.name:p.stat().st_size for p in out.glob(name+'*') if p.is_file() and p.suffix!='.zip'}}
        print('SLICE',name,summary['planes'][name],flush=True)
    (out/'slices.json').write_text(json.dumps(summary,indent=2))
    return summary


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run',type=Path,required=True);ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--output',type=Path);ap.add_argument('--topology',action='store_true')
    ap.add_argument('--slices-only',action='store_true',help='export XY/XZ from the final VTK snapshot without requiring history CSV files')
    args=ap.parse_args();run=args.run.resolve();out=(args.output or run/'postprocess').resolve();out.mkdir(parents=True,exist_ok=True)
    os.environ['MPLCONFIGDIR']=str(out/'mplconfig')
    if args.slices_only:
        status=dict(line.split('=',1) for line in (run/'solution/run_status.txt').read_text(encoding='utf-8-sig').splitlines() if '=' in line)
    else:
        status=analyze(run,args.repo.resolve(),out)['status']
    if args.topology: topology(run,args.repo.resolve(),out)
    step=int(status['steps']);time_s=float(status['time_s'])
    slices(run/'solution'/f'earth_{step:07d}.pvtu',out,time_s)
    with zipfile.ZipFile(out/'xy_xz_results.zip','w',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(out.iterdir()):
            if path.is_file() and path.suffix != '.zip': z.write(path,path.name)
    print('DOWNLOAD',out/'xy_xz_results.zip',(out/'xy_xz_results.zip').stat().st_size,flush=True)


if __name__=='__main__': main()
