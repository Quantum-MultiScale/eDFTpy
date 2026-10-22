---
name: edftpy
description: Set up, run, debug and post-process eDFTpy subsystem-DFT (frozen-density embedding) calculations - QE/QEpy and DFTpy subsystems, Martyna-Tuckerman (MT) isolated electrostatics, the impurity model for charged subsystems, embedding potentials exported to PySCF/QEpy (IP/EA, CCSD/MP2 in an embedding potential), relaxations with ASE, and density/orbital comparisons against full Kohn-Sham. Use when writing or checking eDFTpy input.ini files, interpreting eDFTpy logs and outputs, or building workflows on top of eDFTpy embedding potentials.
---

# eDFTpy (subsystem DFT / FDE)

eDFTpy partitions a system into subsystems I with densities rho_I (total rho = sum_I rho_I).
Each subsystem is solved by its own engine (Quantum ESPRESSO through QEpy, or orbital-free DFTpy),
in an embedding potential built on a global grid:

    v_emb^I = V_glob[rho](KE + XC + HARTREE + PSEUDO, periodic) - V_own[rho_I](same terms)

Inter-subsystem Pauli repulsion enters only through the non-additive kinetic potential
(GGA functional, typically revAPBEK). The ion-ion (Ewald) term is global.

Run: `mpirun -n N python -m edftpy input.ini | tee log`

## Input file at a glance

```ini
[JOB]
task          = Optdensity          ; SCF of all subsystems

[PATH]
pp            = /abs/path/pseudo/   ; absolute paths are safest on clusters
cell          = /abs/path/to/xyz/

[PP]
C = c_pbe_v1.2.uspp.F.UPF            ; one line per element

[OPT]
maxiter       = 300
econv         = 1e-6                ; energy criterion, Ha PER ATOM (multiplied by nat); pconv = econv/100

[MOL]
charge-NC8H20 = 1                   ; formal charge per molecule formula (ionic systems)
charge-BF4    = -1

[GSYSTEM]
cell-file     = system.xyz          ; extxyz with Lattice=
grid-nr       = 200 200 200         ; or grid-ecut (eV)
exc-x_str     = gga_x_pbe
exc-c_str     = gga_c_pbe
kedf-kedf     = GGA
kedf-k_str    = revAPBEK            ; non-additive KE functional
density-output = total_density.snpy

[SUB_X]                             ; one section per subsystem *type*
calculator    = qe                  ; qe (KS via QEpy) or dftpy (OF)
basefile      = qe_base.in          ; pw.x namelists; eDFTpy adds atoms/cell/prefix/outdir
embed         = KE XC HARTREE PSEUDO  ; terms included in the embedding
cell-index    = :783                ; python slice into cell-file atoms
decompose-method   = distance       ; split into one subsystem per molecule
decompose-radius-C = 0.9            ; bond radii (A) per element for the split
mt            = True                ; MT isolated own Hartree/PSEUDO
embedpot      = .snpy               ; write v_emb (Ha) at the end
nprocs        = 4                   ; PER (decomposed) subsystem
```

Details of every key and the naming rules: `references/input_reference.md`.

## Core rules

- `nprocs` is per subsystem. With `decompose-method = distance` every molecule becomes its own
  subsystem, so total MPI tasks must be >= sum of all nprocs (e.g. 105 Ar x 1 + 2 x 1 = 107).
- Output names starting with `.` become `<prefix><ext>` (prefix = section name lower-case, decomposed
  ones get `_0, _1, ...`). `embedpot = .snpy` and `density-output = .snpy` therefore collide - give
  densities explicit names (`density-output = sub_a_density.snpy`).
- `.snpy` potentials are in Hartree; QE `.pp` files written by dftpy are in Rydberg (multiply by 0.5).
- Charged subsystems in a periodic cell need `mt = True` (Martyna-Tuckerman); without MT the
  embedding potential misses the correct site-to-site electrostatics (NaCl Madelung test).
- Cell-split (`cell-split`) subsystems run the SCF without MT; MT and the impurity term are applied
  only when the embedding potential is written.

## Embedding potential and impurity model

- Neutral run: `v_emb = V_glob - V_own(MT) - dke`, dke = v_T[rho_I + g_I] - v_T[rho_I] when Gaussian
  core densities are used. With `mt_screening = True` a `<prefix>.screen.snpy`
  (v_H^per[rho] - v_H^MT[rho_I]) is also written.
- Charged (ionized/reduced) subsystem: `mt_neutral_potential = <neutral>.screen.snpy`. The live Hartree
  of the charged run is removed and replaced by the neutral screening, so all periodic images stay
  neutral; KE/XC/PSEUDO stay live. This matches eQE's impurity model (JPCB 2023, 127, 5470, eqs 23-25);
  no explicit G=0 shift (Delta0) is applied, the EP keeps the neutral reference.
- The EP of a charged subsystem has a large, flat value over the molecule (the environment's net charge
  seen from inside, plus a G=0 reference offset). Constant offsets cancel in IP - EA but not in absolute IP/EA.

See `references/workflows.md` for IP/EA with PySCF, QEpy in an EP, relaxations, polarization terms
and sDFT-vs-full-KS validation.

## Outputs to read

- `log`: per step `Embed: n  E  dE  dP  dC  time` (dE energy change, dP energy of residual density,
  dC norm of residual density) plus per-subsystem residual arrays.
- `sub_*.out` (QE): one QE iteration per eDFTpy step (`total energy`, `estimated scf accuracy`), and at
  the end `Total energy0` (subsystem energy without the embedding term) and `External energy0` (int rho v_emb).
- `sub_*.tmp/sub_*.save/`: QE `charge-density.dat` and `data-file-schema.xml` (eigenvalues in Ha).
- The `SUB_n energy` lines in `log` are non-additive corrections, not subsystem energies.

## Pitfalls

Collected in `references/pitfalls.md` (MPI deadlocks, Hubbard card rewriting, ecutwfc override,
SLURM memory units, dftpy io signature, QEpy/mpi4py import order, PySCF smearing spin, CCSD scratch).

## Working style that worked well

- Prepare inputs and jobfiles; let the user submit. Never launch heavy runs or touch a cluster unprompted.
- Validate inputs without running: `edftpy.config.read_conf('input.ini')`, `ase.io.read(pw.in, format='espresso-in')`.
- Keep one basis set / one set of QE settings across all states being compared (IP vs EA, sDFT vs full KS).
- Use one FFT grid everywhere (eDFTpy `grid-nr` = QE `nr1 nr2 nr3`) so potentials and densities map point to point.
