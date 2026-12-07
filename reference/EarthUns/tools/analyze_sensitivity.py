"""Compare fixed physical times in a bounded one-factor study, including failures."""
import argparse
import csv
import json
from pathlib import Path
from run_paths import checked_work_directory
from analyze_convergence import analyze, axis_history, boundaries


def regional(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return [{k: (v if k == 'region' else float(v) if v else None) for k, v in row.items()}
                for row in csv.DictReader(f)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('work', type=Path)
    args = ap.parse_args()
    work = checked_work_directory(args.work, ap)
    matrix = json.loads((work/'matrix.json').read_text())
    out = {'panel': matrix['panel'], 'runs': []}
    for case in matrix['runs']:
        name = case['case']
        result = analyze(work/name)
        run = result['runs'][0]
        folder = work/name/run['name']/'solution'
        regions = regional(folder/'region_history.csv')
        groups = axis_history(folder)
        manifest = json.loads((work/name/'study.json').read_text())
        entry = {'case': name, 'status': run['status'], 'steady': run['steady'],
                 'initial': {r['region']: r for r in regions if r['time_s'] == 0},
                 'final_diagnostics': run['last_diagnostics'], 'fixed_times': {}}
        for t in (60, 120, 300, 600, 900, 1200):
            if t in groups:
                entry['fixed_times'][t] = {'boundaries': boundaries(groups[t], manifest['solar_wind']),
                    'regions': {r['region']: r for r in regions if abs(r['time_s']-t)<1e-7}}
        out['runs'].append(entry)
    (work/'sensitivity.json').write_text(json.dumps(out, indent=2, allow_nan=False), encoding='utf-8')
    for r in out['runs']:
        initial = r['initial']['inner_r_lt_7']['mass_nd']
        print(r['case'], 'stop', r['status']['stop'], 't', round(float(r['status']['time_s']), 2),
              'inner mass0', round(initial, 2), 'inner boundary exchange', round(r['final_diagnostics']['inner_mass_exchange_nd'], 3))
        for t in (120, 600, 1200):
            data = r['fixed_times'].get(t)
            if not data:
                continue
            day, inner = data['regions']['dayside'], data['regions']['inner_r_lt_7']
            b = data['boundaries']
            print(' ', t, 'day changes', [round(day[q+'_change'], 4) for q in ('rho','p','u','b')],
                  'theta', round(day['thermal_theta_mean'], 3), 'inner mass ratio', round(inner['mass_nd']/initial, 3),
                  'MP/BS', b['MP_candidate_Re'], b['BS_candidate_Re'])


if __name__ == '__main__':
    main()
