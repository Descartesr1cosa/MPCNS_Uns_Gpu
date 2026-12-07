#!/usr/bin/env bash
# Process-local runtime settings; no changes to Conda, MPI, CUDA or shell profiles.
MERCURY_PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
MERCURY_ROOT="$(dirname "$MERCURY_PROJECT")"
MERCURY_TMP="$MERCURY_ROOT/tmp"
export CONDA_PYTHON="${CONDA_PYTHON:-/workspace/software/miniconda3/envs/Mercury/bin/python}"
export MERCURY_MPI_ROOT="${MERCURY_MPI_ROOT:-/opt/hpcx/ompi5}"
export CUDA_HOME="${CUDA_HOME:-/usr/local/cuda}"
mkdir -p "$MERCURY_TMP"/{cache,home,mpi,shm}
export TMPDIR="$MERCURY_TMP" TMP="$MERCURY_TMP" TEMP="$MERCURY_TMP" HOME="$MERCURY_TMP/home"
export XDG_CACHE_HOME="$MERCURY_TMP/cache" CUDA_CACHE_PATH="$MERCURY_TMP/cache/cuda"
export MPLCONFIGDIR="$MERCURY_TMP/cache/matplotlib" PYTHONDONTWRITEBYTECODE=1
export OPAL_PREFIX="$MERCURY_MPI_ROOT" PRTE_PREFIX="$MERCURY_MPI_ROOT" PMIX_PREFIX="$MERCURY_MPI_ROOT"
export OMPI_MCA_orte_tmpdir_base="$MERCURY_TMP/mpi" PMIX_MCA_ptl_base_tmpdir="$MERCURY_TMP/mpi"
export PRTE_MCA_prte_tmpdir_base="$MERCURY_TMP/mpi" OMPI_MCA_btl_sm_backing_directory="$MERCURY_TMP/shm"
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
export PATH="$MERCURY_MPI_ROOT/bin:$CUDA_HOME/bin:$PATH"
export LD_LIBRARY_PATH="$MERCURY_MPI_ROOT/lib:$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
