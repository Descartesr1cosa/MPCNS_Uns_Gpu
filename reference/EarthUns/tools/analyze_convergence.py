"""Assess bounded Earth runs without mistaking startup fronts for boundaries.

Standard library analysis; optional matplotlib plots. Outputs stay inside Run.
Empirical distances are computed independently, never used to select peaks.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
from pathlib import Path
from run_paths import checked_work_directory

FIELDS = ("rho", "p", "u", "b")
SOURCES = {
    "Shue1998": "https://faculty.epss.ucla.edu/~ctrussell/russell_bib.html/papers/mpause_extreme/",
    "Jelinek2012": "https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2011JA017252",
    "Mejnertsen2018": "https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2017JA024690",
}


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return [{k: float(v) if v else None for k, v in row.items()} for row in csv.DictReader(f)]


def reference(sw):
    # Proton-only rho*u^2, without a 1/2 or an unrequested helium correction.
    pressure = 1.67262192369e-27 * sw["n_cm3"] * 1e6 * sum((v*1e3)**2 for v in sw["u_km_s"]) * 1e9
    bz = sw["B_nT"][2]
    return {"Pdyn_nPa": pressure,
            "MP_Shue98_Re": (10.22 + 1.29*math.tanh(0.184*(bz+8.14)))*pressure**(-1/6.6),
            "BS_Jelinek12_Re": 15.02*pressure**(-1/6.55),
            "qualification": "empirical statistical references, not exact solutions or event-matched observations",
            "sources": SOURCES}


def interpolate(x, y, at):
    if at < x[0] or at > x[-1]:
        raise ValueError("no extrapolation outside axis sample centers")
    for i in range(len(x)-1):
        if x[i] <= at <= x[i+1]:
            f = (at-x[i])/(x[i+1]-x[i])
            return y[i]*(1-f)+y[i+1]*f
    return y[-1]


def peak(x, y, i):
    """Three-point parabola on a nonuniform grid, restricted to its bracket."""
    slope1 = (y[i]-y[i-1])/(x[i]-x[i-1])
    slope2 = (y[i+1]-y[i])/(x[i+1]-x[i])
    a = (slope2-slope1)/(x[i+1]-x[i-1])
    b = slope1-a*(x[i]+x[i-1])
    vertex = -b/(2*a) if a < 0 else x[i]
    return vertex if x[i-1] <= vertex <= x[i+1] else x[i]


def crossings(x, y, value):
    return [x[i]+(x[i+1]-x[i])*(value-y[i])/(y[i+1]-y[i])
            for i in range(len(x)-1) if y[i] < value <= y[i+1]]


def boundaries(rows, sw):
    rows = sorted(rows, key=lambda r: r["x_Re"])
    out = {"MP_candidate_Re": None, "BS_candidate_Re": None,
           "MP_identified": False, "BS_identified": False, "issues": []}
    if len(rows) < 7:
        out["issues"].append("fewer than seven axis cells")
        return out
    x = [r["x_Re"] for r in rows]
    density = [r["n_cm3"] for r in rows]
    current = [r["J_nA_m2"] for r in rows]
    mach = [r["Mfast_x"] for r in rows]
    beta = [r["beta_star"] for r in rows]
    widths = [r["x_hi_Re"]-r["x_lo_Re"] for r in rows]
    out["Mach1_crossings_Re"] = crossings(x, mach, 1)
    out["beta_star1_crossings_Re"] = crossings(x, beta, 1)
    # Two outer cells must retain the specified solar wind before a position
    # can be regarded as separated from the inflow boundary's numerical layer.
    bsw = math.sqrt(sum(b*b for b in sw["B_nT"]))
    upstream = rows[-2:]
    mismatch = {
        "density": max(abs(r["n_cm3"]/sw["n_cm3"]-1) for r in upstream),
        "velocity": max(abs(r["ux_km_s"]/sw["u_km_s"][0]-1) for r in upstream),
        "pressure": max(abs(r["p_nPa"]/sw["p_nPa"]-1) for r in upstream),
        "field_magnitude": max(abs(math.sqrt(sum(r[k]**2 for k in ("Bx_nT", "By_nT", "Bz_nT")))/max(bsw, 1e-30)-1) for r in upstream),
    }
    upstream_ok = (mismatch["density"] < .1 and mismatch["velocity"] < .1
                   and mismatch["pressure"] < .2 and mismatch["field_magnitude"] < .2
                   and min(r["Mfast_x"] for r in upstream) > 1.2)
    out.update(upstream_ok=upstream_ok, upstream_max_relative_error=mismatch,
               outermost_state={k: rows[-1][k] for k in ("x_Re", "n_cm3", "p_nPa", "ux_km_s", "Mfast_x")})
    if not upstream_ok:
        out["issues"].append("outer two cells do not recover undisturbed supersonic solar wind")
    # Density-gradient maxima at cell-center intervals, positive for inward
    # compression. Do not use the initial dense inner atmosphere as a shock.
    gx = [(x[i]+x[i+1])/2 for i in range(len(x)-1)]
    grad = [(density[i]-density[i+1])/(x[i+1]-x[i]) for i in range(len(x)-1)]
    absolute_threshold = .05*sw["n_cm3"]
    shock_candidates = []
    for i in range(1, len(grad)-1):
        if not (grad[i] > grad[i-1] and grad[i] >= grad[i+1] and grad[i] >= absolute_threshold):
            continue
        pos = peak(gx, grad, i)
        inner, outer = max(0, i-1), min(len(x)-1, i+2)
        compression = density[inner]/density[outer]
        entropy = (rows[inner]["p_nPa"]/density[inner]**(5/3))/(rows[outer]["p_nPa"]/density[outer]**(5/3))
        transition = mach[inner] < 1 < mach[outer]
        ok = transition and compression >= 1.5 and entropy >= 1.2
        shock_candidates.append({"x_Re": pos, "bracket_Re": [gx[i-1], gx[i+1]],
                                 "cell_width_Re": max(widths[i:i+2]), "gradient_cm3_per_Re": grad[i],
                                 "compression": compression, "entropy_ratio": entropy,
                                 "Mach_transition": transition, "physical_gates": ok})
    # An arbitrarily dense sub-fast inner core must not suppress a separate
    # resolved outer shock. Normalize significance ONLY among candidates that
    # already pass the Mach, compression and entropy gates, never by a density
    # front which fails them. This does not use any empirical boundary distance.
    eligible = [s for s in shock_candidates if s["physical_gates"]]
    threshold = max(absolute_threshold, .15*max((s["gradient_cm3_per_Re"] for s in eligible), default=0))
    for s in shock_candidates:
        s["significant"] = s["gradient_cm3_per_Re"] >= threshold
    out["shock_gradient_threshold_cm3_per_Re"] = threshold
    out["density_gradient_candidates"] = shock_candidates
    plausible = [s for s in eligible if s["significant"]]
    if plausible:
        chosen = max(plausible, key=lambda s: s["x_Re"])
        out.update(BS_candidate_Re=chosen["x_Re"], BS_cell_width_Re=chosen["cell_width_Re"],
                   BS_identified=upstream_ok, BS_bracket_Re=chosen["bracket_Re"])
    else:
        out["issues"].append("no density-gradient peak with compression, entropy increase and fast-Mach crossing")
    # MP current peak must lie on the sub-fast side and be supported by a
    # magnetic-to-plasma pressure transition. Keep all candidates for review.
    candidates = [i for i in range(2, len(x)-2)
                  if current[i] > max(current[i-1], current[i+1], 1e-10) and mach[i] < 1
                  and (not plausible or x[i] < out["BS_candidate_Re"])]
    peaks = []
    supported = []
    for i in candidates:
        pos = peak(x, current, i)
        support = any(abs(pos-b) <= 2*widths[i] for b in out["beta_star1_crossings_Re"])
        separated = bool(plausible) and x[i+1] < out['BS_bracket_Re'][0]
        peaks.append({"x_Re": pos, "J_nA_m2": current[i], "cell_width_Re": widths[i],
                      "bracket_Re": [x[i-1], x[i+1]], "beta_support": support,
                      "separated_from_shock_stencil": separated})
        if support and separated:
            supported.append(i)
    out["current_peaks"] = peaks
    out['MP_profile_supported_count'] = len(supported)
    # Filter each peak BEFORE ranking: a stronger bow-shock downstream current
    # must not hide a separate pressure-supported magnetopause current sheet.
    # Conversely, overlapping peak stencils are unresolved, not two boundaries.
    if supported:
        i = max(supported, key=lambda k: current[k])
        pos = peak(x, current, i)
        ambiguous = any(j != i and current[j] > .8*current[i] for j in supported)
        out.update(MP_candidate_Re=pos, MP_cell_width_Re=widths[i],
                   MP_identified=not ambiguous and upstream_ok,
                   MP_beta_support=True, MP_ambiguous=ambiguous,
                   MP_bracket_Re=[x[i-1],x[i+1]],
                   MP_qualification="profile-based candidate; field topology is an independent check")
        if ambiguous:
            out["issues"].append("multiple comparable current peaks; magnetopause unresolved")
    else:
        out["issues"].append("no pressure-supported current peak separated from the bow-shock stencil")
    return out


def steady(history, status, diagnostics, positions):
    # Fixed thresholds declared independently of the outcome. Five complete
    # 60-second intervals are mandatory; a short last step cannot pass this.
    full = [r for r in history if abs(r["interval_s"]-60) < 1e-6]
    last = full[-5:]
    contiguous = len(last) == 5 and all(abs(last[i+1]["time_s"]-last[i]["time_s"]-60) < 1e-6 for i in range(4))
    issues = []
    if not contiguous or not last or last[-1]["time_s"] < 600:
        issues.append("need five complete 60-second intervals, ending at or after 600 s")
    changes = {f"{region}_{q}": max((r[f"{region}_{q}"] for r in last), default=None)
               for region in ("global", "dayside") for q in FIELDS}
    for key, change in changes.items():
        if change is None or not math.isfinite(change) or change >= (.01 if key.startswith("dayside") else .02):
            issues.append(key+" temporal change exceeds threshold")
    if status.get("stop") == "numerical_failure":
        issues.append("solver numerical failure")
    e0 = abs(diagnostics[0]["E1_nd"])
    source_fraction = diagnostics[-1]["E1_sync_abs_nd"]/max(e0, 1e-300)
    if source_fraction > .01:
        issues.append("absolute CT energy correction exceeds 1% of initial E1")
    if max(abs(d["E1_budget_error"]) for d in diagnostics) > 1e-10 or max(d["divB_relative"] for d in diagnostics) > 1e-10:
        issues.append("energy budget or divB tolerance failed")
    drifts = {}
    if last:
        window = [p for t, p in positions.items() if last[0]["time_s"]-60-1e-6 <= t <= last[-1]["time_s"]+1e-6]
        for name in ("MP", "BS"):
            values = [p[f"{name}_candidate_Re"] for p in window if p[f"{name}_identified"]]
            drifts[name] = max(values)-min(values) if len(values) == 6 else None
            if drifts[name] is None or drifts[name] >= .2:
                issues.append(name+" location is missing/unresolved or drifts >= 0.2 Re over 300 s")
    return {"passed": not issues, "issues": issues, "max_changes_last_five_intervals": changes,
            "window_end_s": last[-1]["time_s"] if last else None, "position_range_Re": drifts,
            "absolute_energy_correction_fraction": source_fraction}


def axis_history(folder):
    groups = {}
    for path in sorted(folder.glob("axis_r*.csv")):
        for row in read_csv(path):
            groups.setdefault(round(row["time_s"], 7), []).append(row)
    for rows in groups.values():
        if len({int(r["gid"]) for r in rows}) != len(rows):
            raise ValueError("duplicate axis owner gid")
        rows.sort(key=lambda r: r["x_Re"])
    return groups


def analyze(work, plots=False):
    manifest = json.loads((work/"study.json").read_text(encoding="utf-8"))
    sw = manifest["solar_wind"]
    if sw["u_km_s"][0] >= -1 or any(abs(v) > 1e-12 for v in sw["u_km_s"][1:]):
        raise ValueError("this diagnostic currently requires solar wind along -X")
    result = {"diagnostic_version": "3: filter supported current peaks and exclude shock-stencil overlap before ranking",
              "references": reference(sw), "runs": [], "criteria": {
        "min_time_s": 600, "interval_s": 60, "interval_count": 5,
        "dayside_L1_max": .01, "global_L1_max": .02, "position_range_Re": .2,
        "note": "diagnostic acceptance thresholds; not a proof of global stationary ideal-MHD existence"}}
    profiles, histories = {}, {}
    for entry in manifest["runs"]:
        name = f"n{entry['panel']}"
        folder = work/name/"solution"
        status = dict(line.split("=", 1) for line in (folder/"run_status.txt").read_text().splitlines() if "=" in line)
        diag, hist = read_csv(folder/"diagnostics.csv"), read_csv(folder/"steady_history.csv")
        groups = axis_history(folder)
        pos = {t: boundaries(rows, sw) for t, rows in groups.items()}
        entry_result = {"name": name, "cells": entry["cells"], "status": status,
                        "final": pos[max(pos)], "steady": steady(hist, status, diag, pos),
                        "max_divB": max(r["divB_relative"] for r in diag),
                        "max_abs_E1_balance": max(abs(r["E1_balance_error"]) for r in diag),
                        "max_abs_E1_budget": max(abs(r["E1_budget_error"]) for r in diag),
                        "last_diagnostics": diag[-1],
                        "sampled_min_pressure_nd": min(r["p_min_nd"] for r in diag),
                        "sampled_min_density_nd": min(r["rho_min_nd"] for r in diag),
                        "positions": [{"time_s": t, **p} for t, p in sorted(pos.items())]}
        result["runs"].append(entry_result)
        profiles[name], histories[name] = groups, hist
    common = set.intersection(*(set(g) for g in profiles.values()))
    time = max(common)
    result["common_time_s"] = time
    result["common_time_boundaries"] = {name: boundaries(groups[time], sw) for name, groups in profiles.items()}
    # Profile differences at one time and on one common interval. Use the
    # finest axis centers, volume-free line L1 normalized by mean fine magnitude.
    names = list(profiles)
    fine = profiles[names[-1]][time]
    xmin = max(g[time][0]["x_Re"] for g in profiles.values())
    xmax = min(g[time][-1]["x_Re"] for g in profiles.values())
    sample = [r["x_Re"] for r in fine if xmin <= r["x_Re"] <= xmax]
    pair_diffs = []
    for left, right in zip(names[:-1], names[1:]):
        a, b = profiles[left][time], profiles[right][time]
        item = {"coarser": left, "finer": right, "time_s": time}
        for key in ("n_cm3", "p_nPa", "ux_km_s", "Bz_nT"):
            va = [interpolate([r["x_Re"] for r in a], [r[key] for r in a], x) for x in sample]
            vb = [interpolate([r["x_Re"] for r in b], [r[key] for r in b], x) for x in sample]
            weights = [(sample[min(i+1,len(sample)-1)]-sample[max(i-1,0)])/2 for i in range(len(sample))]
            item[key] = sum(w*abs(u-v) for w,u,v in zip(weights,va,vb))/max(sum(w*abs(v) for w,v in zip(weights,vb)),1e-30)
        pair_diffs.append(item)
    result["pairwise_axis_relative_L1"] = pair_diffs
    result["grid_convergence_established"] = False
    result["grid_convergence_note"] = ("No Richardson order/GCI: stationary, resolved boundaries and an asymptotic refinement range must be established first. Pairwise transient differences alone do not prove convergence.")
    (work/"analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    lines = ["# Earth 小规模网格与稳态检查", "", "结论：本报告只记录可复核诊断，未建立稳态网格收敛。", "",
             f"共同比较时刻：{time:.6g} s；Shue98 MP={result['references']['MP_Shue98_Re']:.3f} Re；Jelinek12 BS={result['references']['BS_Jelinek12_Re']:.3f} Re。", "",
             "| 网格 | 单元 | 终止时间/s | 停止原因 | 稳态通过 | MP剖面候选/Re | BS候选/Re |", "|---|---:|---:|---|---|---:|---:|"]
    def fmt(v): return "未识别" if v is None else f"{v:.3f}"
    for r in result["runs"]:
        lines.append(f"| {r['name']} | {r['cells']} | {float(r['status']['time_s']):.3f} | {r['status']['stop']} | {r['steady']['passed']} | {fmt(r['final']['MP_candidate_Re'])} | {fmt(r['final']['BS_candidate_Re'])} |")
    lines += ["", "候选位置不等于经验证的边界。完整识别问题、固定物理时间残差、守恒收支、峰值括区和网格宽度见 analysis.json。", ""]
    lines += [f"共同 {time:g} s 的瞬时识别（不能混用各网格的终止时刻）：", "",
              "| 网格 | BS候选/Re | 通过瞬时物理及上游检查 | BS局部格宽/Re | MP剖面筛选通过 |",
              "|---|---:|---|---:|---|"]
    for name, b in result["common_time_boundaries"].items():
        lines.append(f"| {name} | {fmt(b['BS_candidate_Re'])} | {b['BS_identified']} | {fmt(b.get('BS_cell_width_Re'))} | {b['MP_identified']} |")
    lines += ["", "诊断版本 3：磁层顶电流峰先逐个检查压力支持及与弓激波括区分离，再排序；MP_identified 只表示剖面筛选通过，不表示磁拓扑确认，仍需独立磁力线核对。弓激波沿用版本 2 的物理候选归一化。", ""]
    for name, url in SOURCES.items(): lines.append(f"- [{name}]({url})")
    (work/"analysis.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    if plots:
        plot(work, result, profiles, histories)
    return result


def plot(work, result, profiles, histories):
    os.environ["MPLCONFIGDIR"] = str(work/"tmp/matplotlib")
    os.environ["XDG_CACHE_HOME"] = str(work/"tmp/cache")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    def profiles_at(time, selected, filename):
        fig, axs = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
        for ax, (key, label) in zip(axs.flat, [("n_cm3", "n [cm^-3]"), ("p_nPa", "p [nPa]"), ("ux_km_s", "ux [km/s]"),
                                              ("Bz_nT", "Bz [nT]"), ("J_nA_m2", "|J| [nA/m^2]"), ("Mfast_x", "fast Mach number")]):
            for name, groups in selected.items():
                rows = groups[time]
                ax.plot([r["x_Re"] for r in rows], [r[key] for r in rows], ".-", label=name)
            ax.axvline(result["references"]["MP_Shue98_Re"], color="k", ls="--", lw=1, label="Shue98 MP")
            ax.axvline(result["references"]["BS_Jelinek12_Re"], color="gray", ls=":", lw=1.5, label="Jelinek12 BS")
            ax.set(xlabel="Sunward x [Re]", ylabel=label); ax.grid(alpha=.2)
        axs[0,0].legend(fontsize=8)
        fig.suptitle(f"Earth small-grid profiles at t={time:g} s ({', '.join(selected)}; steady state NOT established)")
        fig.savefig(work/filename, dpi=160); plt.close(fig)
    profiles_at(result["common_time_s"], profiles, "profiles.png")
    late = {name: groups for name, groups in profiles.items() if max(groups) >= 600}
    if len(late) >= 2:
        late_time = max(set.intersection(*(set(g) for g in late.values())))
        profiles_at(late_time, late, "late_profiles.png")
    fig, axs = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
    for ax, field in zip(axs.flat, FIELDS):
        for name, hist in histories.items():
            h = [r for r in hist if abs(r["interval_s"]-60)<1e-6]
            ax.semilogy([r["time_s"] for r in h], [r["dayside_"+field] for r in h], ".-", label=name+" dayside")
        ax.axhline(.01, color="k", ls="--", lw=1)
        ax.set(xlabel="Time [s]", ylabel=field+" relative L1 / 60 s"); ax.grid(alpha=.2)
    axs[0,0].legend(fontsize=8); fig.suptitle("Fixed physical-time changes; incomplete final intervals excluded")
    fig.savefig(work/"steady.png", dpi=160); plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for ax, name, ref in zip(axs, ("MP", "BS"), ("MP_Shue98_Re", "BS_Jelinek12_Re")):
        for r in result["runs"]:
            positions = r["positions"]
            # These are deliberately labelled PROXIES, not identified boundaries.
            key = "beta_star1_crossings_Re" if name == "MP" else "Mach1_crossings_Re"
            pp = [(p["time_s"], p[key][0]) for p in positions if p.get(key)]
            ax.plot([p[0] for p in pp], [p[1] for p in pp], ".-", label=r["name"]+" proxy")
        ax.axhline(result["references"][ref], color="k", ls="--", label=ref)
        ax.set(xlabel="Time [s]", ylabel="x [Re]", title="beta_star=1 proxy" if name=="MP" else "fast-Mach=1 proxy")
        ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.suptitle("Auxiliary crossings only: current/density-peak and upstream checks still required")
    fig.savefig(work/"position_proxies.png", dpi=160);plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path); ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    work = checked_work_directory(args.work, ap)
    result = analyze(work, args.plots)
    print((work/"analysis.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
