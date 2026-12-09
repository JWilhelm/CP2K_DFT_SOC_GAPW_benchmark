#!/usr/bin/env python3
"""SOC part of forces and stress: ENERGY_FORCE with DFT%SOC minus without, same geometry (0222 benchmark).
Input: forces_stress.txt (grep of the FORCES|/STRESS| lines of benchmark/soc_off_on/*/*.out)."""
import re, sys, os
data = {}
cur = None
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "forces_stress.txt")):
    if line.startswith("== "):
        cur = line[3:].strip(); data[cur] = {"f": [], "s": []}
    elif "FORCES|" in line and line.split()[1].isdigit():
        data[cur]["f"].append([float(x) for x in line.split()[2:5]])
    elif "STRESS|" in line and line.split()[1] in "xyz" and len(line.split()) == 5 and len(data[cur]["s"]) < 3:
        data[cur]["s"].append([float(x) for x in line.split()[2:5]])
cases = sorted({k.rsplit("_soc_", 1)[0] for k in data})
print(f"{'case':42s} {'max|F_SOC| [Ha/bohr]':>22s} {'max|sigma_SOC| [bar]':>22s}")
for c in cases:
    on, off = data[c + "_soc_on"], data[c + "_soc_off"]
    df = max(abs(a - b) for ra, rb in zip(on["f"], off["f"]) for a, b in zip(ra, rb))
    ds = max(abs(a - b) for ra, rb in zip(on["s"], off["s"]) for a, b in zip(ra, rb))
    print(f"{c:42s} {df:22.2e} {ds:22.1f}")
