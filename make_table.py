#!/usr/bin/env python3
"""Table of all test cases for the README: finite differences vs analytic forces/stress with DFT%SOC and
METHOD GAPW, and the size of the spin-orbit part (ENERGY_FORCE with minus without DFT%SOC)."""
import json
import os

here = os.path.dirname(os.path.abspath(__file__))
rows = json.load(open(os.path.join(here, "bench.json")))["rows"]
soc = {}
cur = None
for line in open(os.path.join(here, "soc_off_on", "forces_stress.txt")):
    w = line.split()
    if line.startswith("== "):
        cur = line[3:].strip()
        soc[cur] = {"f": [], "s": []}
    elif "FORCES|" in line and w[1].isdigit():
        soc[cur]["f"].append([float(x) for x in w[2:5]])
    elif "STRESS|" in line and len(w) == 5 and w[1] in "xyz" and len(soc[cur]["s"]) < 3:
        soc[cur]["s"].append([float(x) for x in w[2:5]])


def maxdiff(a, b):
    return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


print("| case | max \\|F_FD − F\\| (Ha/bohr) | max \\|F_SOC\\| (Ha/bohr) | max \\|σ_FD − σ\\| (bar) | "
      "max \\|σ_SOC\\| (bar) |")
print("|---|---|---|---|---|")
for r in rows:
    c = r["case"]
    df = max(abs(f["fd_richardson"] - f["analytic"]) for f in r["forces"])
    ds = maxdiff(r["stress_fd_richardson_bar"], r["stress_analytic_bar"])
    on, off = soc[c + "_soc_on"], soc[c + "_soc_off"]
    print(f"| {c} | {df:.1e} | {maxdiff(on['f'], off['f']):.1e} | {ds:.2f} | {maxdiff(on['s'], off['s']):.0f} |")
