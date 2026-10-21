# Workflows built on eDFTpy

## 1. Ionization potential / electron affinity with PySCF in the embedding potential

States: standard (N electrons) and perturbed (N-1 for IP, N+1 for EA), same geometry.

1. eDFTpy neutral run: `mt = True`, `mt_screening = True`, `embedpot = .snpy` for the subsystems.
2. eDFTpy impurity run with the target subsystem carved out as its own section
   (`density-ncharge`, `density-nspin = 2`, `mt_neutral_potential = ../sub_x_0.screen.snpy`).
3. PySCF (fork with embedding support) per state, two passes:
   - isolated pass: build `V_mn = <mu|v_emb|nu>` on a Becke grid, the EP is cubic-spline
     interpolated from the `.pp` file (Ry, multiply by 0.5 to get Ha);
   - embedded pass: add `V` to the Fock matrix only; `E_fde = Tr[D V] = int rho v_emb`.
   - Physical energy of a state: `E = E_embedded + E_fde`.
4. `IP = E(N-1) - E(N)`, `EA = E(N) - E(N+1)`, `ESW = IP - EA`.

## 2. QEpy in an eDFTpy embedding potential (EP transfer check)

```python
from qepy.driver import Driver          # import qepy BEFORE mpi4py (loads QE's MPI library)
from mpi4py import MPI
from dftpy.formats import io
import numpy as np

driver = Driver('qe_sub_a.in', comm=MPI.COMM_WORLD, logfile='qe_sub_a.out')
nr = driver.get_number_of_grid_points()
ions, v, _ = io.read('sub_a.snpy', kind='field')            # Ha, eDFTpy grid
pot = np.asfortranarray((2.0 * np.asarray(v)).reshape((-1, 1), order='F'))   # Ry, QE order
driver.set_external_potential(pot, exttype=0)               # QE computes its own KE/XC/H/PP
driver.scf()
rho = driver.get_density()[:, 0].reshape(nr, order='F')
eig = driver.get_eigenvalues()                              # Ry
driver.stop()
```
- The written EP excludes the subsystem's own H/PP/XC/KE, so `exttype = 0` (QE computes all own terms).
- The QE input must use the same cell, cutoffs, smearing and `nr1 nr2 nr3` equal to the EP grid.
- Expected: density and eigenvalues identical to eDFTpy's subsystem (to ~1e-4 eV).

## 3. sDFT vs full Kohn-Sham validation
- Same QE settings and FFT grid in eDFTpy subsystems, QEpy-in-EP and full KS (no Hubbard: eDFTpy rewrites the card).
- eDFTpy eigenvalues: `<prefix>.tmp/<prefix>.save/data-file-schema.xml`, `ks_energies/eigenvalues` (Ha).
- Typical findings: densities agree; occupied levels agree on average, but full-KS splittings from
  orbital mixing between subsystems are absent in sDFT (each orbital belongs to one subsystem);
  virtual levels come out too low in sDFT (no orthogonality to the other subsystems' occupied states;
  the GGA non-additive KE only acts through occupied densities).

## 4. Relaxation with ASE
```python
from edftpy.api.api4ase import eDFTpyCalculator
from edftpy.config import read_conf
from edftpy.interface import conf2init
from edftpy.mpi import pmi
from ase.optimize import BFGS
import ase.io, os

conf = read_conf('input.ini')
graphtopo = conf2init(conf, pmi.size > 0)
atoms = ase.io.read(os.path.join(conf['PATH']['cell'], conf['GSYSTEM']['cell']['file']), format='extxyz')
atoms.calc = eDFTpyCalculator(config=conf, graphtopo=graphtopo)
BFGS(atoms, trajectory='opt.traj', logfile='opt.log').run(fmax=0.05, steps=300)
```
Run with `mpirun -n N python ase_relax.py`. Restart from the last frame of `opt.traj`.
The evaluator must be refreshed when only positions change (embed_evaluator rebuilt in
`config2driver` for `cell_change == 'position'`), otherwise forces use stale own pseudopotentials.
