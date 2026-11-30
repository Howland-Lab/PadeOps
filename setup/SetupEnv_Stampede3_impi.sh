#!/bin/bash
module purge
module load intel/26.0
module load impi/21.18
module load fftw3/3.3.10
module load phdf5/1.14.6
module load cmake/4.1.1

export COMPILER_ID=Intel
export FC=mpiifort
export CC=mpiicc
export CXX=mpiicpc
export FFTW_PATH="${TACC_FFTW3_DIR}"
export DECOMP_PATH="/work2/10829/kali/stampede3/PadeOps/dependencies/impi/2decomp_fft"
export HDF5_PATH="${TACC_PHDF5_DIR}"
export FFTPACK_PATH="dummy"
export ARCH_OPT_FLAG="-xCORE-AVX512"
