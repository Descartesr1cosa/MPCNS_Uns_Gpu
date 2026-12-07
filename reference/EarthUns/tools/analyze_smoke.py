"""Validate the two bounded Earth cases; optionally compare MPI partitions/plot.

The Shue 1998 prediction is a reference target, NOT a measured magnetopause.
These 60-second startups cannot establish a relaxed global magnetosphere.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
from pathlib import Path
from run_paths import checked_work_directory
import struct
import xml.etree.ElementTree as ET

MU0 = 1.25663706212e-6
MP = 1.67262192369e-27


def records(path: Path) -> list[dict[str, float]]:
    with path.open(encoding="utf-8") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    if not rows or not all(math.isfinite(v) for row in rows for v in row.values()):
        raise ValueError(f"empty or non-finite data: {path}")
    return rows


def cells(folder: Path) -> dict[int, dict[str, float]]:
    result = {}
    for file in sorted(folder.glob("cells_final_r*.csv")):
        for row in records(file):
            gid = int(row["gid"])
            if gid in result:
                raise ValueError(f"duplicate owned cell {gid}")
            if row["n_cm3"] <= 0 or row["p_nPa"] <= 0 or row["volume_Re3"] <= 0:
                raise ValueError(f"nonpositive cell state: {gid}")
            result[gid] = row
    if len(result) != 2100:
        raise ValueError(f"expected smoke grid of 2100 cells, found {len(result)}")
    return result


def shue_nose(bz_nT: float, pressure_nPa: float) -> float:
    # Shue et al. (1998), eq. 10; also NOAA MAG10 ATBD v1.0, eq. 6.
    # Pdyn = rho*v^2 (NO factor 1/2); proton-only composition in these cases.
    return (10.22+1.29*math.tanh(0.184*(bz_nT+8.14))) * pressure_nPa**(-1/6.6)


def validate_vtk(folder: Path) -> int:
    """Check PVD/PVTU references, raw blocks, tuple counts and finite fields."""
    datasets = ET.parse(folder / "solution.pvd").findall(".//DataSet")
    if len(datasets) != 2 or abs(float(datasets[-1].attrib["timestep"])-60) > 1e-10:
        raise ValueError("expected initial and 60-second VTK datasets")
    count = 0
    for dataset in datasets:
        pvtu = folder / dataset.attrib["file"]
        total_cells = 0
        for ref in ET.parse(pvtu).findall(".//Piece"):
            path = pvtu.parent / ref.attrib["Source"]
            raw = path.read_bytes()
            start = raw.index(b"<AppendedData")
            base = raw.index(b"_", raw.index(b">", start))+1
            end = raw.rindex(b"</AppendedData>")
            header = ET.fromstring(raw[:start]+b"</VTKFile>")
            if header.attrib["byte_order"] != "LittleEndian" or header.attrib["header_type"] != "UInt64":
                raise ValueError(f"unexpected VTK encoding: {path}")
            piece = header.find(".//Piece")
            nc, nn = int(piece.attrib["NumberOfCells"]), int(piece.attrib["NumberOfPoints"])
            total_cells += nc
            for array in header.findall(".//DataArray"):
                offset = base+int(array.attrib["offset"])
                size, = struct.unpack_from("<Q", raw, offset)
                if offset+8+size > end:
                    raise ValueError(f"truncated VTK block: {path}")
                if array.attrib["type"] == "Float64":
                    values = struct.iter_unpack("<d", raw[offset+8:offset+8+size])
                    if not all(math.isfinite(v) for (v,) in values):
                        raise ValueError(f"non-finite VTK field: {path}")
            for section, tuples in (("Points", nn), ("PointData", nn), ("CellData", nc)):
                for array in piece.findall(f"{section}/DataArray"):
                    size, = struct.unpack_from("<Q", raw, base+int(array.attrib["offset"]))
                    if size != tuples*int(array.attrib.get("NumberOfComponents", 1))*8:
                        raise ValueError(f"incorrect VTK tuple count: {path}")
            count += 1
        if total_cells != 2100:
            raise ValueError(f"VTK global cell count mismatch: {pvtu}")
    return count


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--compare", type=Path, help="second partitioned run, containing northward/")
    parser.add_argument("--plots", action="store_true", help="requires existing matplotlib; installs nothing")
    args = parser.parse_args()
    work = checked_work_directory(args.work, parser)
    report = {"status": "startup verification only; no steady magnetopause measurement",
              "references": {
                  "upstream": "https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JA031718",
                  "Shue1998": "https://faculty.epss.ucla.edu/~ctrussell/russell_bib.html/papers/mpause_extreme/",
                  "Shue_formula": "https://www.ngdc.noaa.gov/stp/space-weather/online-publications/stp_sii/spades/algorithm-theoretic-basis-documents/atbds_mag/atbd_mag10_magnetopause-crossing_v1-0.pdf"},
              "cases": {}}
    profiles = []
    loaded = {}
    for name, bz in (("northward", 5), ("southward", -5)):
        data = cells(work / name)
        loaded[name] = data
        diag = records(work / name / "diagnostics.csv")
        d = diag[-1]
        if abs(d["time_s"]-60) > 1e-10 or d["step"] > 300:
            raise ValueError(f"{name}: did not reach 60 seconds within the 300-step cap")
        if max(r["divB_relative"] for r in diag) > 5e-12:
            raise ValueError(f"{name}: divergence tolerance exceeded")
        if max(abs(r[k]) for r in diag for k in ("mass_balance_error", "E1_balance_error")) > 5e-11:
            raise ValueError(f"{name}: conservative balance tolerance exceeded")
        pdyn = 5e6*MP*(400e3)**2*1e9
        info = {"cells": len(data), "vtk_verified_files": validate_vtk(work / name),
                "final": d, "upstream_dynamic_pressure_nPa": pdyn,
                "Shue1998_target_Re": shue_nose(bz, pdyn), "measured_magnetopause_Re": None,
                "minimum_density_cm3": min(c["n_cm3"] for c in data.values()),
                "minimum_pressure_nPa": min(c["p_nPa"] for c in data.values())}
        report["cases"][name] = info
        axis = sorted((r for r in data.values() if r["x_Re"] > 0 and abs(r["y_Re"]) < 1e-8 and abs(r["z_Re"]) < 1e-8),
                      key=lambda r: r["x_Re"])
        if len(axis) != 14:
            raise ValueError("expected 14 subsolar-axis cells on the odd-panel smoke mesh")
        for row in axis:
            row = dict(row, case=name)
            row["magnetic_pressure_nPa"] = sum(row[k]**2 for k in ("Bx_nT", "By_nT", "Bz_nT"))*1e-9/(2*MU0)
            row["ram_pressure_x_nPa"] = row["n_cm3"]*1e6*MP*(row["ux_km_s"]*1e3)**2*1e9
            profiles.append(row)
    if args.compare:
        other = cells(args.compare.resolve() / "northward")
        a = loaded["northward"]
        if a.keys() != other.keys():
            raise ValueError("MPI runs do not contain the same global cells")
        t = records(args.compare.resolve() / "northward/diagnostics.csv")[-1]["time_s"]
        if abs(t-60) > 1e-10:
            raise ValueError("partition comparison requires the same physical time")
        error = max(abs(a[i][k]-other[i][k])/max(1, abs(a[i][k])) for i in a for k in a[i] if k != "gid")
        report["MPI_partition_max_scaled_difference"] = error
        report["MPI_partition_vtk_verified_files"] = validate_vtk(args.compare.resolve() / "northward")
        if error > 2e-11:
            raise ValueError(f"MPI partition discrepancy: {error}")
    with (work / "axis_profiles.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(profiles[0]))
        writer.writeheader()
        writer.writerows(profiles)
    (work / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    if args.plots:
        # Keep font caches and all plots inside TEMP as well.
        os.environ["MPLCONFIGDIR"] = str(work / "tmp/matplotlib")
        os.environ["XDG_CACHE_HOME"] = str(work / "tmp/cache")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, constrained_layout=True)
        for name, color in (("northward", "#1565c0"), ("southward", "#bf360c")):
            rows = [r for r in profiles if r["case"] == name]
            x = [r["x_Re"] for r in rows]
            axes[0, 0].semilogy(x, [r["n_cm3"] for r in rows], "o-", color=color, label=name, markersize=3)
            axes[0, 1].plot(x, [r["ux_km_s"] for r in rows], "o-", color=color, label=name, markersize=3)
            axes[1, 0].plot(x, [r["Bz_nT"] for r in rows], "o-", color=color, label=name, markersize=3)
            for field, style, label in (("p_nPa", "-", "thermal"), ("magnetic_pressure_nPa", "--", "magnetic"), ("ram_pressure_x_nPa", ":", "ram x")):
                axes[1, 1].semilogy(x, [max(r[field], 1e-8) for r in rows], style, color=color, label=f"{name}: {label}")
            for ax in axes.flat:
                ax.axvline(report["cases"][name]["Shue1998_target_Re"], color=color, linestyle=":", alpha=0.35)
        for ax, label in zip(axes.flat, (r"$n$ [cm$^{-3}$]", r"$u_x$ [km/s]", r"$B_z$ [nT]", "Pressure [nPa]")):
            ax.set_ylabel(label); ax.grid(alpha=0.2); ax.set_xlim(3.5, 20)
        axes[0, 0].legend(); axes[1, 1].legend(fontsize=7, ncol=2)
        axes[1, 0].set_xlabel(r"Subsolar $x$ [$R_E$]"); axes[1, 1].set_xlabel(r"Subsolar $x$ [$R_E$]")
        fig.suptitle("EarthUns: 60 s startup, 2100 cells, fixed conducting inner boundary\nDotted vertical lines: empirical Shue targets, NOT simulated magnetopause detections", fontsize=11)
        fig.savefig(work / "startup_profiles.png", dpi=160)
        fig.savefig(work / "startup_profiles.svg")
        plt.close(fig)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
