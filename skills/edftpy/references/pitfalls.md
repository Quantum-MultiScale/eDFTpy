# eDFTpy pitfalls and fixes

## MPI / parallel
- `nprocs` is per subsystem; decomposed sections multiply it. Total MPI tasks >= sum of nprocs.
- Never add a debugging `sprint(..., debug=True)`: it performs a collective call and deadlocks when
  only some ranks reach it.
- Global (collective) quantities must be computed outside per-driver loops; inside them only the
  ranks of that subsystem execute, so a gather/broadcast there deadlocks.
- Impurity model under MPI: the static neutral screening potential is distributed; gather it once
  and add it on the gathered grid, guarded so ranks without data skip.
- A subsystem on one process with a full-cell grid can still need a lot of memory per rank
  (large cells, 100+ subsystems): size nodes accordingly.

## Cluster / SLURM
- `#SBATCH --mem=220` means 220 MB. Use units (`220G`) or `--mem=0` (whole node).
- Use absolute paths in `[PATH]`, `basefile`, `mt_neutral_potential` and jobfiles; `cd` to the run
  directory in the jobfile.
- In a chain of runs, check for the real output files, not only for `Final energy` in the log
  (the energy is printed before the embedding potentials are written).

## QE engine
- eDFTpy rewrites the HUBBARD card of the base file (e.g. `atomic` -> `ortho-atomic`, only one U line kept).
  Check the generated `sub_*.in`; avoid Hubbard when comparing against standalone QE.
- `grid-ecut` (eV) on a QE subsystem sets `ecutwfc = grid-ecut/4`, overriding the base file.
- QE eigenvalues of subsystems are not printed in `sub_*.out`; read them from `data-file-schema.xml`.

## dftpy / QEpy / mpi4py
- `dftpy.formats.io.write(outfile, ions=None, data=None, ...)`: pass `data=` and `ions=` as keywords.
- `io.write_potential` for potentials; potential `.xsf` files are scaled like densities.
- `.snpy` potentials are Ha, QE `.pp` potentials are Ry.
- `from mpi4py import MPI` before importing qepy can fail with "cannot load MPI library";
  import `qepy` first.
- `dftpy.functional.LocalPseudo` (not `LocalPP`) in plain dftpy.
- QEpy arrays are Fortran ordered `(nnr, nspin)`: reshape with `order='F'`.

