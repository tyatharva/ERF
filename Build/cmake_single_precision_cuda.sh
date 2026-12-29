#!/bin/bash
# Single-precision CUDA build of ERF for one sm_89 GPU (RTX 4080/4090), run
# inside the erf-hindcast image. RRTMGP uses ERF's AMReX backend, which is the
# only one that works in single precision, so no submodule patch is needed.
#
# CUDA fast math (AMReX's default) is off: its less accurate pow left the base state
# 0.0087 Pa/m out of hydrostatic balance on the Channel Islands case, above ERF's limit
# of 0.0078; without it the largest imbalance is 0.0035.
#
# Set ERF_SOURCE_DIR / ERF_BUILD_DIR / ERF_BUILD_JOBS to override the defaults.
set -e
: "${ERF_SOURCE_DIR:=$(cd "$(dirname "$0")/.." && pwd)}"
: "${ERF_BUILD_DIR:=$ERF_SOURCE_DIR/build}"
: "${ERF_BUILD_JOBS:=20}"

cmake -DCMAKE_BUILD_TYPE:STRING=Release \
      -DERF_DIM:STRING=3 \
      -DERF_PRECISION:STRING=SINGLE \
      -DCMAKE_CUDA_ARCHITECTURES=89 \
      -DAMReX_CUDA_ARCH=8.9 \
      -DKokkos_ARCH_ADA89:BOOL=ON \
      -DAMReX_CUDA_FASTMATH:BOOL=OFF \
      -DERF_ENABLE_MPI:BOOL=ON \
      -DERF_ENABLE_CUDA:BOOL=ON \
      -DERF_ENABLE_RRTMGP:BOOL=ON \
      -DERF_ENABLE_NETCDF:BOOL=ON \
      -DERF_ENABLE_HDF5:BOOL=ON \
      -DERF_ENABLE_FFT:BOOL=ON \
      -DERF_ENABLE_TESTS:BOOL=OFF \
      -DERF_ENABLE_FCOMPARE:BOOL=OFF \
      "$@" \
      -B "$ERF_BUILD_DIR" -S "$ERF_SOURCE_DIR"
cmake --build "$ERF_BUILD_DIR" --parallel "$ERF_BUILD_JOBS"
