#!/usr/bin/env python3
"""Collect the RUN_TYPE DEBUG results of the forces/stress benchmark into one table (markdown + JSON).

Force: DEBUG summary of CP2K (central difference of E), atoms 1 and 2, x, y, z, in Ha/bohr, DX 0.002 and 0.001 bohr.
Stress: numerical and analytical pv_virial (Ha) of CP2K (central difference of E under cell deformation), DX 0.01
and 0.005; the stress is pv_virial / V, given in bar.
Both are Richardson-extrapolated, FD_R = (4 FD(DX/2) - FD(DX)) / 3, and compared with the analytic value.
Usage: parse_bench.py <benchmark dir>  (one subfolder <case>_<force|stress>_dx<DX>/ with <name>.out per run)
"""
import json
import os
import re
import sys

HA_PER_BOHR3_IN_BAR = 2.94210107994716e08
BOHR = 0.529177210903
DX_FORCE = ("0.002", "0.001")
DX_STRESS = ("0.01", "0.005")


def read(d, name):
    path = os.path.join(d, name, name + ".out")
    return open(path).read() if os.path.exists(path) else None


def forces(t):
    """[(atom, dir, FD, analytic)] from the DEBUG summary, or None."""
    if t is None or "BEGIN OF SUMMARY" not in t:
        return None
    summ = t.split("BEGIN OF SUMMARY")[-1].split("END OF SUMMARY")[0]
    f = re.findall(r"DEBUG\|\s+(\d+)\s+([xyz])\s+(\S+)\s+(\S+)", summ)
    return [(int(a), k, float(n), float(an)) for a, k, n, an in f] or None


def pv_virial(t):
    """(numerical 3x3, analytical 3x3, volume in bohr^3) of the last DEBUG stress block, or None."""
    if t is None:
        return None
    mats = {}
    for lab in ("Numerical", "Analytical"):
        blk = t.split(f"DEBUG| {lab} pv_virial [a.u.]")
        if len(blk) < 2:
            return None
        lines = re.findall(r"DEBUG\|\s+(\S+)\s+(\S+)\s+(\S+)", blk[-1])[:3]
        mats[lab] = [[float(x) for x in l] for l in lines]
    vol = re.findall(r"CELL\| Volume \[angstrom\^3\]:\s+(\S+)", t)
    return mats["Numerical"], mats["Analytical"], float(vol[0]) / BOHR ** 3


d = sys.argv[1]
cases = open(os.path.join(d, "cases.txt")).read().split()
rows, missing = [], []
for c in cases:
    row = {"case": c}
    f1, f2 = (forces(read(d, f"{c}_force_dx{dx}")) for dx in DX_FORCE)
    if f1 and f2:
        row["forces"] = [{"atom": a, "dir": k, "fd_dx": fa, "fd_dx_half": fb, "fd_richardson": (4 * fb - fa) / 3,
                          "analytic": an} for (a, k, fa, an), (_, _, fb, _) in zip(f1, f2)]
    else:
        missing.append(f"{c}_force")
    s1, s2 = (pv_virial(read(d, f"{c}_stress_dx{dx}")) for dx in DX_STRESS)
    if s1 and s2:
        V = s1[2]
        to_bar = HA_PER_BOHR3_IN_BAR / V
        rich = [[(4 * s2[0][i][j] - s1[0][i][j]) / 3 for j in range(3)] for i in range(3)]
        row["volume_bohr3"] = V
        row["stress_fd_dx_bar"] = [[x * to_bar for x in l] for l in s1[0]]
        row["stress_fd_dx_half_bar"] = [[x * to_bar for x in l] for l in s2[0]]
        row["stress_fd_richardson_bar"] = [[x * to_bar for x in l] for l in rich]
        row["stress_analytic_bar"] = [[x * to_bar for x in l] for l in s1[1]]
    else:
        missing.append(f"{c}_stress")
    rows.append(row)

json.dump({"rows": rows, "not_reached": missing}, open(os.path.join(d, "bench.json"), "w"), indent=1)
print("| case | max |F_FD - F| (Ha/bohr) | max |F| (Ha/bohr) | max |σ_FD - σ| (bar) | max |σ| (bar) |")
print("|---|---|---|---|---|")
for r in rows:
    fdiff = fmax = sdiff = smax = None
    if "forces" in r:
        fdiff = max(abs(x["fd_richardson"] - x["analytic"]) for x in r["forces"])
        fmax = max(abs(x["analytic"]) for x in r["forces"])
    if "stress_analytic_bar" in r:
        a, fd = r["stress_analytic_bar"], r["stress_fd_richardson_bar"]
        sdiff = max(abs(fd[i][j] - a[i][j]) for i in range(3) for j in range(3))
        smax = max(abs(v) for l in a for v in l)
    fmt = lambda v, f: "not reached" if v is None else format(v, f)
    print(f"| {r['case']} | {fmt(fdiff, '.1e')} | {fmt(fmax, '.4f')} | {fmt(sdiff, '.2f')} | {fmt(smax, '.0f')} |")
if missing:
    print("\nNot reached:", ", ".join(missing))
