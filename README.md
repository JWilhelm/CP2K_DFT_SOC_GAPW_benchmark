# Forces and stress of DFT%SOC with METHOD GAPW: benchmark against finite differences

Benchmark for the CP2K pull request that adds METHOD GAPW to the k-point Z-vector solver
(`src/kpoint_z_vector_solver.F`) and to the k-point Hartree-xc kernel (`apply_hxc_kernel_kp` in
`src/qs_linres_kernel.F`), and allows DFT%SOC METHOD PERTURBATIVE with METHOD GAPW. On the current CP2K master,
DFT%SOC stops with "DFT%SOC is implemented only with METHOD GPW".

## Test set

Eight cases, fixed before the runs (`make_bench.py`); none was removed afterwards:

| case | cell | k mesh | all-electron atoms |
|---|---|---|---|
| HI_k3_H_all_electron | HI, orthorhombic 5.0 × 4.5 × 4.5 Å | 3x3x3 | H |
| HI_k3_all_GTH | same | 3x3x3 | none |
| HI_k2_even_mesh_H_all_electron | same | 2x2x2 | H |
| AuH_k3_H_all_electron | AuH, orthorhombic 4.2 × 4.0 × 4.0 Å | 3x3x3 | H |
| LiI_rocksalt_k3_Li_all_electron | LiI rock salt, a = 6.0 Å | 3x3x3 | Li |
| GaAs_zincblende_k3_all_GTH | GaAs zinc blende, a = 5.65 Å | 3x3x3 | none |
| GaAs_skewed_cell_35deg_k3_all_GTH | same crystal in the cell a₁, a₂, a₁ + a₂ + a₃ | 3x3x3 | none |
| HI_molecule_gamma_point_H_all_electron | HI molecule in an 8 Å box | Γ point | H |

Every cell gets the same general deformation and atom 1 is displaced, so no force or stress component vanishes by
symmetry. All-electron atoms: pc-1 basis, POTENTIAL ALL. Other atoms: DZVP-MOLOPT-SR-GTH with GTH-PBE potentials
from GTH_SOC_POTENTIALS. PBE, METHOD GAPW, EPS_DEFAULT 1e-12, CUTOFF 400 Ry, EPS_SCF 1e-10, Broyden mixing.

## Method

Each case runs with RUN_TYPE DEBUG, in which CP2K computes central finite differences of the total energy
E = E^PBE + E^SOC. Forces: atoms 1 and 2, x, y, z, DX = 0.002 and 0.001 bohr. Stress: all nine components,
DX = 0.01 and 0.005. Both are Richardson-extrapolated, FD = (4 FD(DX/2) − FD(DX))/3 (`parse_bench.py`,
`bench.json`). The spin-orbit part F_SOC, σ_SOC is the difference between RUN_TYPE ENERGY_FORCE with and without
DFT%SOC at the same geometry (`soc_off_on/`).

## Result: table of all test cases

| case | max \|F_FD − F\| (Ha/bohr) | max \|F_SOC\| (Ha/bohr) | max \|σ_FD − σ\| (bar) | max \|σ_SOC\| (bar) |
|---|---|---|---|---|
| HI_k3_H_all_electron | 5.0e-08 | 1.4e-03 | 0.01 | 1730 |
| HI_k3_all_GTH | 6.8e-07 | 1.1e-03 | 0.01 | 1373 |
| HI_k2_even_mesh_H_all_electron | 8.3e-07 | 1.3e-03 | 0.01 | 1614 |
| AuH_k3_H_all_electron | 1.0e-08 | 5.1e-05 | 0.02 | 2521 |
| LiI_rocksalt_k3_Li_all_electron | 2.3e-08 | 7.2e-06 | 0.16 | 438 |
| GaAs_zincblende_k3_all_GTH | 8.0e-08 | 7.8e-05 | 0.15 | 449 |
| GaAs_skewed_cell_35deg_k3_all_GTH | 4.7e-08 | 7.8e-05 | 0.13 | 449 |
| HI_molecule_gamma_point_H_all_electron | 4.7e-07 | 1.3e-03 | 0.00 | 325 |

Analytic forces and stress agree with the finite differences in all 8 of 8 cases. The largest deviation, 8.3e-7
Ha/bohr and 0.16 bar, is more than 300 times smaller than the spin-orbit part in every case (smallest ratio: LiI forces,
7.2e-6 / 2.3e-8).

## Files

- `make_bench.py`: writes the 32 inputs (`inputs/`)
- `<case>_<force|stress>_dx<DX>/`: input and output of each run
- `parse_bench.py`, `bench.json`: finite differences and analytic values of every component
- `soc_off_on/`: ENERGY_FORCE inputs and outputs with and without DFT%SOC, `soc_contribution.py`
- `make_table.py`: the table above

The runs used CP2K built from the pull request on top of the CP2K master commit 7c21cdcf8b (Otus cluster, PC2
Paderborn; 32 MPI ranks per run).
