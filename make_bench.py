#!/usr/bin/env python3
"""Benchmark of the GAPW forces and stress of DFT%SOC METHOD PERTURBATIVE (k-point Z-vector solver, 9 Dec 2026).

The set is fixed here before any run; no case is removed afterwards. Every case is run with RUN_TYPE DEBUG,
in which CP2K computes the finite differences of the total energy E = E^PBE + E^SOC itself:
  <case>_force_dx<DX> : forces on atoms 1 and 2, all three components, central difference, DX = 0.002 and 0.001 bohr
  <case>_stress_dx<DX>: all nine components of the stress tensor, central difference, DX = 0.01 and 0.005
The finite differences are Richardson-extrapolated, (4 FD(DX/2) - FD(DX))/3.
The cells get a general (non-symmetric) deformation and atom 1 is displaced, so that no force or stress
component vanishes by symmetry.
Settings: PBE, METHOD GAPW, DFT%SOC (METHOD PERTURBATIVE, the default), spin-orbit coupling from the GTH
pseudopotentials of GTH_SOC_POTENTIALS; all-electron atoms (POTENTIAL ALL, basis pc-1) have no spin-orbit
term but enter the GAPW one-centre densities with their 1s core. EPS_DEFAULT 1e-12, EPS_PGF_ORB 1e-9,
SCF EPS_EIGVAL 1e-11 with CHOLESKY OFF, EPS_SCF 1e-10, ADDED_MOS -1 (all orbitals, needed by DFT%SOC).
Usage: make_bench.py <out dir>  -> writes <case>_<force|stress>_dx<DX>.inp and cases.txt
"""
import os
import sys

import numpy as np

DEFORM = np.array([[1.000, 0.020, -0.010], [0.015, 0.990, 0.012], [-0.008, 0.010, 1.010]])
SHIFT_ATOM_1 = np.array([0.05, 0.03, -0.04])  # Angstrom

GTH = {"H": "GTH-PBE-q1", "Li": "GTH-PBE-q3", "Ga": "GTH-PBE-q13", "As": "GTH-PBE-q5", "I": "GTH-PBE-q7",
       "Au": "GTH-PBE-q11"}


def fcc(a):
    return 0.5 * a * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)


def skewed_cell(cell, atoms):
    """The same crystal in the cell a1, a2, a1 + a2 + a3 (fractional coordinates transformed)."""
    m = np.array([[1, 0, 0], [0, 1, 0], [1, 1, 1]], float)
    return m @ cell, [(el, list(np.mod(np.array(f) @ np.linalg.inv(m), 1.0))) for el, f in atoms]


HI_CELL = np.diag([5.0, 4.5, 4.5])
HI_ATOMS = [("I", [0, 0, 0]), ("H", [1.61 / 5.0, 0.10 / 4.5, 0.07 / 4.5])]
AUH_CELL = np.diag([4.2, 4.0, 4.0])
AUH_ATOMS = [("Au", [0, 0, 0]), ("H", [1.55 / 4.2, 0.10 / 4.0, 0.07 / 4.0])]
GAAS = (fcc(5.65), [("Ga", [0, 0, 0]), ("As", [0.25, 0.25, 0.25])])
LII = (fcc(6.0), [("Li", [0, 0, 0]), ("I", [0.5, 0.5, 0.5])])
HI_MOLECULE = (np.diag([8.0, 8.0, 8.0]), [("I", [0.5, 0.5, 0.5]), ("H", [0.5 + 1.61 / 8.0, 0.5 + 0.10 / 8.0,
                                                                         0.5 + 0.07 / 8.0])])

# name: (cell, atoms in fractional coordinates, k mesh or None for the Gamma point, all-electron elements)
CASES = {
    "HI_k3_H_all_electron": (HI_CELL, HI_ATOMS, "3 3 3", {"H"}),
    "HI_k3_all_GTH": (HI_CELL, HI_ATOMS, "3 3 3", set()),
    "HI_k2_even_mesh_H_all_electron": (HI_CELL, HI_ATOMS, "2 2 2", {"H"}),
    "AuH_k3_H_all_electron": (AUH_CELL, AUH_ATOMS, "3 3 3", {"H"}),
    "LiI_rocksalt_k3_Li_all_electron": (*LII, "3 3 3", {"Li"}),
    "GaAs_zincblende_k3_all_GTH": (*GAAS, "3 3 3", set()),
    "GaAs_skewed_cell_35deg_k3_all_GTH": (*skewed_cell(*GAAS), "3 3 3", set()),
    "HI_molecule_gamma_point_H_all_electron": (*HI_MOLECULE, None, {"H"}),
}


def kinds(elements, all_electron):
    text = ""
    for el in elements:
        if el in all_electron:
            text += f"    &KIND {el}\n      BASIS_SET pc-1\n      POTENTIAL ALL\n    &END KIND\n"
        else:
            text += (f"    &KIND {el}\n      BASIS_SET DZVP-MOLOPT-SR-GTH\n      POTENTIAL {GTH[el]}\n"
                     f"    &END KIND\n")
    return text


def write(out, name, cell, atoms, kmesh, all_electron, what, dx):
    cell = cell @ DEFORM.T
    cart = [np.array(f) @ cell for _, f in atoms]
    cart[0] = cart[0] + SHIFT_ATOM_1
    kpoints = ("" if kmesh is None else
               f"    &KPOINTS\n      SCHEME MONKHORST-PACK {kmesh}\n      PARALLEL_GROUP_SIZE -1\n    &END KPOINTS\n")
    debug = ("  DEBUG_FORCES T\n  DEBUG_STRESS_TENSOR F\n  CHECK_ATOM_FORCE 1 XYZ\n  CHECK_ATOM_FORCE 2 XYZ\n"
             if what == "force" else "  DEBUG_FORCES F\n  DEBUG_STRESS_TENSOR T\n") + f"  DX {dx}\n"
    elements = list(dict.fromkeys(el for el, _ in atoms))
    text = f"""&GLOBAL
  PROJECT {name}_{what}_dx{dx}
  PRINT_LEVEL MEDIUM
  RUN_TYPE DEBUG
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  STRESS_TENSOR ANALYTICAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    BASIS_SET_FILE_NAME EMSL_BASIS_SETS
    POTENTIAL_FILE_NAME GTH_SOC_POTENTIALS
    POTENTIAL_FILE_NAME ALL_POTENTIALS
    SORT_BASIS EXP
{kpoints}    &MGRID
      CUTOFF 400
      REL_CUTOFF 50
    &END MGRID
    &QS
      METHOD GAPW
      EPS_DEFAULT 1.0E-12
      EPS_PGF_ORB 1.0E-9
    &END QS
    &SCF
      ADDED_MOS -1
      EPS_EIGVAL 1.0E-11
      CHOLESKY OFF
      EPS_SCF 1.0E-10
      MAX_SCF 300
      SCF_GUESS ATOMIC
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBROYDEN 8
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &SOC
    &END SOC
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
""" + "".join(f"      {lab} {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}\n" for lab, v in zip("ABC", cell)) + \
        """      PERIODIC XYZ
      CANONICALIZE F
    &END CELL
    &COORD
""" + "".join(f"      {el} {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}\n" for (el, _), r in zip(atoms, cart)) + \
        f"""    &END COORD
{kinds(elements, all_electron)}  &END SUBSYS
&END FORCE_EVAL
&DEBUG
{debug}  STOP_ON_MISMATCH F
&END DEBUG
"""
    with open(os.path.join(out, f"{name}_{what}_dx{dx}.inp"), "w") as f:
        f.write(text)


DX_FORCE = ("0.002", "0.001")
DX_STRESS = ("0.01", "0.005")
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
for name, (cell, atoms, kmesh, all_electron) in CASES.items():
    for what, dxs in (("force", DX_FORCE), ("stress", DX_STRESS)):
        for dx in dxs:
            write(out, name, cell, atoms, kmesh, all_electron, what, dx)
with open(os.path.join(out, "cases.txt"), "w") as f:
    f.write("\n".join(CASES) + "\n")
print(len(CASES), "cases")
