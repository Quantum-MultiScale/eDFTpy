# eDFTpy container

Ready-to-use environment with:

| Package | Version (default build) |
|---|---|
| Ubuntu | 22.04 (GCC/GFortran 11, OpenMPI) |
| Quantum ESPRESSO | 7.2 (MPI, shared libraries) |
| QEpy | `dev` (with TDDFT) |
| DFTpy | `a8abae5` |
| eDFTpy | `dev` |
| libxc + pylibxc | 7.1.2 |
| MBX | `master` |
| FFTW | 3.3.10 |
| JupyterLab | latest |

## Get the image

**Pre-built image:** _(link to the registry image / download to be added)_

```bash
# Docker
docker load -i edftpy.tar

# Singularity/Apptainer (HPC), from the Docker archive
singularity build edftpy.sif docker-archive:edftpy.tar
```

**Build it yourself** (from the repository root):

```bash
docker build -t edftpy -f docker/Dockerfile docker/
```

To share a locally built image as a file:

```bash
docker save edftpy -o edftpy.tar
```

## Install Docker (Ubuntu)

```bash
sudo apt update
sudo apt install -y docker.io
sudo systemctl enable --now docker
```

## Run with Docker

Interactive shell:

```bash
docker run --rm -it edftpy
```

Run eDFTpy in the current folder (inputs, structures and pseudopotentials in `$PWD`):

```bash
docker run --rm \
    -v $PWD:/home/work -w /home/work \
    edftpy \
    mpirun --allow-run-as-root -n 8 python -m edftpy input.ini
```

## Run with Singularity/Apptainer (HPC)

Check the image:

```bash
singularity exec edftpy.sif python -c "import edftpy; print('eDFTpy OK')"
```

In a job script (load your cluster's singularity/apptainer module first):

```bash
singularity exec --bind "$PWD:/home/work" edftpy.sif \
    mpirun -n 8 python -m edftpy /home/work/input.ini
```

JupyterLab on a compute node, then tunnel from your machine:

```bash
singularity exec --bind "$PWD:/home/work" edftpy.sif \
    jupyter lab --ip=0.0.0.0 --no-browser --port=8282

# on your machine
ssh -L 8080:<compute-node>:8282 <cluster-login>
# open http://localhost:8080
```
