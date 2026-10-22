# eDFTpy input reference (input.ini)

Sections: `JOB, PATH, MATH, PP, OUTPUT, OPT, TD, GSYSTEM, SUB_*, MOL`.
The full list with defaults is in `edftpy/config/configentries.json`; validate a file with

```python
from edftpy.config import read_conf
conf = read_conf('input.ini')
conf['SUB_A']['cell']['index'], conf['SUB_A']['density']['output'], conf['GSYSTEM']['grid']['nr']
```

Keys are written `group-key` (e.g. `grid-nr`, `density-output`, `kedf-k_str`, `cell-split`).

## [JOB]
| key | meaning |
|---|---|
| `task` | `Optdensity` (SCF), `Calculation`, `Tddft`, `Optmix` |
| `calctype` | extra outputs, e.g. `Energy Force` |

## [OPT]
| key | meaning |
|---|---|
| `maxiter` | max eDFTpy (freeze-and-thaw) steps |
| `econv` | energy convergence, Ha per atom (eDFTpy multiplies it by the number of atoms) |
| `pconv` | residual-density energy criterion; default `econv/100`, split per subsystem by atom count |
| `ncheck` | number of consecutive steps that must satisfy econv (default 2) |

Convergence = |dE| < econv for `ncheck` steps and every subsystem residual energy < its pconv share.

## [MOL]
`charge-<Formula> = q` sets the formal charge of every molecule with that formula
(used to assign electrons per decomposed subsystem in ionic systems).

## [GSYSTEM]
| key | meaning |
|---|---|
| `cell-file` | extxyz with `Lattice=` (Angstrom); atoms indexed by SUB `cell-index` |
| `grid-nr` / `grid-ecut` | global grid (points per axis, or cutoff in eV) |
| `exc-x_str`, `exc-c_str` | libxc names (`gga_x_pbe`, `gga_c_pbe`) |
| `kedf-kedf`, `kedf-k_str` | non-additive KE (`GGA` + `revAPBEK`, `LC94`, `TF`, ...) |
| `mix-scheme`, `mix-predtype`, `mix-predcoef`, `mix-coef`, `mix-maxm`, `mix-delay` | global (total-density) mixing; defaults from dftpy [MIX]: pulay, kerker, `1 1 1`, 0.7, 7, 2. `resta`: P(G) = (q0^2 sin(G rs)/(eps G rs) + G^2)/(q0^2 + G^2) with predcoef = eps q0 rs (with the default 1 1 1 it is almost no preconditioning) |
| `density-output` | total density file (explicit name recommended) |

## [SUB_*] (one section per subsystem type)
| key | meaning |
|---|---|
| `calculator` | `qe` (KS through QEpy) or `dftpy` (orbital-free) |
| `basefile` | base pw.x input (namelists + optional cards); eDFTpy adds atoms, cell, prefix, outdir, pseudo_dir |
| `embed` | functionals in the embedding: subset of `KE XC HARTREE PSEUDO` |
| `exttype` | numeric alternative to `embed`; a set bit means the engine computes that term itself (not embedded): 1 PSEUDO, 2 HARTREE, 4 XC. `embed = KE XC` <-> `exttype = 3` |
| `cell-index` | python slice of the cell-file atoms (`:3`, `105:108`, `783:`) |
| `cell-split` | fraction of the cell kept around the subsystem (cell-cut); writes `<prefix>.cellcut.npz` sidecar |
| `decompose-method` | `distance`: one subsystem per connected molecule |
| `decompose-radius-<El>` | bond radius (A) per element used by the distance decomposition |
| `mt` | Martyna-Tuckerman isolated own Hartree/local PP |
| `mt_screening` | also write `<prefix>.screen.snpy` (neutral reference for the impurity model) |
| `mt_neutral_potential` | path of a neutral `.screen.snpy`: activates the impurity model for this subsystem |
| `embedpot` | write the embedding potential (Ha), e.g. `.snpy` |
| `density-output` | write the subsystem density |
| `density-use_gaussians` | Gaussian core densities in the KE (adds the dke term) |
| `density-ncharge`, `density-nspin` | charge / spin of a single (ionized) subsystem |
| `grid-ecut` | subsystem grid cutoff (eV); for QE it also sets `ecutwfc = grid-ecut/4` |
| `mix-coef` | subsystem density mixing |
| `nprocs` | MPI ranks per (decomposed) subsystem |
| `prefix` | file prefix (default: section name lower-case) |

## File naming
- Values starting with `.` are formats: `embedpot = .snpy` -> `<prefix>.snpy`;
  `density-output = .snpy` -> `<prefix>.snpy` too, so they overwrite each other. Use explicit names.
- Decomposed subsystems: `sub_bf4_0, sub_bf4_1, ...` (order of the distance decomposition).
- QE work dirs: `<prefix>.tmp/<prefix>.save/`.

## QE base file
Typical:
```
&CONTROL
  calculation = 'scf'
  verbosity = 'high'
/
&SYSTEM
  ecutwfc = 40
  ecutrho = 400
  nosym = .true.
  occupations = 'smearing'
  smearing = 'gaussian'
  degauss = 0.02
/
&ELECTRONS
  conv_thr = 1e-10      ! eDFTpy sets conv_thr = 0 and drives QE one iteration per step
  mixing_beta = 0.5
/
```
Add `nr1, nr2, nr3` to force QE's dense FFT grid to equal the eDFTpy grid.
Gamma point is used for the subsystems.
