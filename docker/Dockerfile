# eDFTpy container: Quantum ESPRESSO 7.2 + QEpy + DFTpy + eDFTpy + libxc 7.1.2 + MBX
#
# Build (from the repository root):
#   docker build -t edftpy -f docker/Dockerfile docker/

FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive

# ------------------------------------------------------------
# System packages
# ------------------------------------------------------------
RUN apt-get update && apt-get install -y \
    python3 \
    python3-dev \
    python3-pip \
    python3-venv \
    git \
    wget \
    curl \
    build-essential \
    gcc-11 \
    g++-11 \
    gfortran-11 \
    cmake \
    ninja-build \
    openmpi-bin \
    openmpi-common \
    libopenmpi-dev \
    libfftw3-dev \
    libfftw3-bin \
    liblapack-dev \
    libblas-dev \
    pkg-config \
    libxc-dev \
    autoconf \
    automake \
    libtool \
    libgsl-dev\
    && rm -rf /var/lib/apt/lists/*

# ------------------------------------------------------------
# Compiler configuration
# ------------------------------------------------------------
ENV CC=gcc-11
ENV CXX=g++-11
ENV FC=gfortran-11
ENV F90=gfortran-11

ENV MPICC=mpicc
ENV MPIF90=mpif90

# ------------------------------------------------------------
# Python 3.10 virtual environment
# ------------------------------------------------------------
ENV VIRTUAL_ENV=/opt/venv

RUN python3 -m venv ${VIRTUAL_ENV}

ENV PATH="${VIRTUAL_ENV}/bin:${PATH}"

RUN python -m pip install --upgrade \
    pip \
    setuptools \
    wheel

RUN python -m pip install \
    numpy==1.24.3 \
    ninja \
    mpi4py \
    mpi4py-fft \
    pytest \
    pytest-cov \
    pytest-mpi 

RUN python -m pip install jupyterlab ipykernel

# QEpy explicitly requires this version
RUN python -m pip install --no-cache-dir f90wrap==0.2.16

# ------------------------------------------------------------
# LibXC (Source Installation)
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone https://gitlab.com/libxc/libxc.git

WORKDIR /opt/libxc

# libxc devel has a pyproject.toml without a version (breaks setup.py); use the release
RUN git checkout 7.1.2

# Build the C library
RUN cmake -B build \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_TESTING=OFF \
    -DDISABLE_KXC=OFF \
    -DCMAKE_LIBRARY_OUTPUT_DIRECTORY=$PWD/build/lib && \
    cmake --build build -j 4 && \
    cmake --install build --prefix=/opt/libxc_install

# Build and install the Python bindings (pylibxc)
RUN python setup.py build && \
    python setup.py install

# Export paths. Translated from host machine to internal container path.
ENV LD_LIBRARY_PATH="/opt/libxc_install/lib:/opt/libxc_install/lib64:/opt/libxc/build/lib.linux-x86_64-cpython-310/pylibxc:${LD_LIBRARY_PATH}"

# ------------------------------------------------------------
# FFTW 3.3.10
# ------------------------------------------------------------
WORKDIR /opt

RUN wget https://www.fftw.org/fftw-3.3.10.tar.gz && \
    tar -xzf fftw-3.3.10.tar.gz

WORKDIR /opt/fftw-3.3.10

RUN ./configure \
    --prefix=/usr/local/fftw-3.3.10 \
    --enable-shared \
    --enable-threads \
    --with-pic \
    --enable-mpi \
    CFLAGS="-fPIC" \
    FFLAGS="-fPIC" && \
    make -j"$(nproc)" && \
    make install

ENV FFTW_HOME=/usr/local/fftw-3.3.10
ENV FFTW_DIR=/usr/local/fftw-3.3.10
ENV FFTW_LIB_DIR=/usr/local/fftw-3.3.10/lib
ENV FFTW_INCLUDE_DIR=/usr/local/fftw-3.3.10/include

ENV LD_LIBRARY_PATH="/usr/local/fftw-3.3.10/lib:${LD_LIBRARY_PATH}"

# ------------------------------------------------------------
# Quantum ESPRESSO 7.2
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone \
    --depth=1 \
    --branch qe-7.2 \
    https://gitlab.com/QEF/q-e.git

WORKDIR /opt/q-e

RUN git submodule sync --recursive && \
    git submodule update --init --recursive

RUN git submodule status

ENV IFLAGS="-I/opt/q-e/include \
-I/opt/q-e/external/devxlib/src \
-I/opt/q-e/external/devxlib/include"

ENV CPPFLAGS="-I/usr/local/fftw-3.3.10/include"
ENV LIBDIRS="/usr/local/fftw-3.3.10/lib"
ENV BLAS_LIBS="-lblas"
ENV LAPACK_LIBS="-llapack -lblas"

RUN ./configure \
    MPIF90=mpif90 \
    CC=mpicc \
    FC=mpif90 \
    --enable-parallel=yes \
    --enable-openmp=no \
    --with-scalapack=no \
    --enable-shared \
    CFLAGS="-fPIC" \
    FFLAGS="-fPIC -fallow-argument-mismatch" \
    CPPFLAGS="-I/usr/local/fftw-3.3.10/include" \
    LIBDIRS="/usr/local/fftw-3.3.10/lib" \
    BLAS_LIBS="-lblas" \
    LAPACK_LIBS="-llapack -lblas"

# Build the complete QE tree.
RUN make all

ENV qedir=/opt/q-e
ENV PATH="/opt/q-e/bin:${PATH}"
ENV LD_LIBRARY_PATH="/opt/q-e/lib:/opt/q-e/external/devxlib/src:/usr/local/fftw-3.3.10/lib:${LD_LIBRARY_PATH}"

RUN ls -lh /opt/q-e/bin/

# ------------------------------------------------------------
# QEpy
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone --recurse-submodules \
    https://github.com/Quantum-MultiScale/QEpy.git

WORKDIR /opt/QEpy

RUN git checkout dev

ENV qedir=/opt/q-e

ENV IFLAGS="-I/opt/q-e/include \
-I/opt/q-e/external/devxlib/src \
-I/opt/q-e/external/devxlib/include \
-I/usr/local/fftw-3.3.10/include \
-I/usr/include"

ENV F90=gfortran-11
ENV FC=gfortran-11
ENV CC=gcc-11
ENV CXX=g++-11
ENV MPICC=mpicc
ENV MPIF90=mpif90

# Important for f90wrap/QEpy build isolation.
ENV CFLAGS="-fPIC"
ENV FFLAGS="-fPIC -fallow-argument-mismatch"

RUN python -m pip install --upgrade setuptools wheel && \
    tddft=yes python -m pip install -U .

# ------------------------------------------------------------
# DFTpy
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone --recurse-submodules \
    https://github.com/Quantum-MultiScale/DFTpy.git

WORKDIR /opt/DFTpy

RUN git checkout a8abae5156604519c78b1a0977f51d75c6419029 && \
    python -m pip install .

# ------------------------------------------------------------
# eDFTpy
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone --recurse-submodules \
    https://github.com/Quantum-MultiScale/eDFTpy.git

WORKDIR /opt/eDFTpy

RUN git checkout dev && \
    python -m pip install .

# ------------------------------------------------------------
# MBX
# ------------------------------------------------------------
WORKDIR /opt

RUN git clone https://gitlab.com/xinchen_compchem/mbx-python-old.git

WORKDIR /opt/mbx-python-old

RUN autoreconf -fi && \
    ./configure --disable-optimization --enable-shared && \
    make -j 4 && \
    make install

ENV MBX_HOME=/opt/mbx-python-old
ENV PYTHONPATH="/opt/mbx-python-old/plugins/python:${PYTHONPATH}"
ENV LD_LIBRARY_PATH="/opt/mbx-python-old/lib:${LD_LIBRARY_PATH}"

# ------------------------------------------------------------
# Final environment
# ------------------------------------------------------------
WORKDIR /opt

RUN echo "LD_LIBRARY_PATH: $LD_LIBRARY_PATH" && \
    echo "PYTHONPATH: $PYTHONPATH" && \
    python --version && \
    gcc --version && \
    gfortran --version && \
    mpif90 --version && \
    python -c "import pylibxc; print('pylibxc import: OK')" && \
    python -c "import f90wrap; print('f90wrap:', f90wrap.__version__)" && \
    python -c "import qepy; print('QEpy import: OK')" && \
    python -c "import dftpy; print('DFTpy import: OK')" && \
    python -c "import mbx; print('MBX import: OK')" && \
    python -c "import edftpy; print('eDFTpy import: OK')"
