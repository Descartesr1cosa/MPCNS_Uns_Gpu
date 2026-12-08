#!/usr/bin/env bash
# Process-local configuration; never edits shell profiles or system environments.
MERCURY_PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
export MERCURY_WORK_ROOT="${MERCURY_WORK_ROOT:-$MERCURY_PROJECT/run}"
export MERCURY_BUILD_ROOT="${MERCURY_BUILD_ROOT:-$MERCURY_PROJECT/build}"
if [[ -z "${MERCURY_PYTHON:-}" ]]; then
    if [[ -n "${CONDA_PYTHON:-}" ]]; then
        MERCURY_PYTHON="$CONDA_PYTHON"
    elif [[ -n "${CONDA_PREFIX:-}" && -x "$CONDA_PREFIX/bin/python" ]]; then
        MERCURY_PYTHON="$CONDA_PREFIX/bin/python"
    else
        MERCURY_PYTHON="$(command -v python3 || command -v python || true)"
    fi
fi
export MERCURY_PYTHON
export CONDA_PYTHON="$MERCURY_PYTHON" # Backward-compatible alias.
if [[ -z "${CUDA_HOME:-}" ]]; then
    mercury_nvcc="$(command -v nvcc || true)"
    if [[ -n "$mercury_nvcc" ]]; then
        CUDA_HOME="$(dirname "$(dirname "$(readlink -f "$mercury_nvcc")")")"
    elif [[ -x /usr/local/cuda/bin/nvcc ]]; then
        CUDA_HOME=/usr/local/cuda
    fi
fi
if [[ -z "${MERCURY_MPI_ROOT:-}" ]]; then
    mercury_mpicxx="$(command -v mpicxx || command -v mpic++ || true)"
    if [[ -n "$mercury_mpicxx" ]]; then
        MERCURY_MPI_ROOT="$(dirname "$(dirname "$mercury_mpicxx")")"
    fi
fi
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[[ -z "${CUDA_HOME:-}" ]] || export CUDA_HOME
[[ -z "${MERCURY_MPI_ROOT:-}" ]] || export MERCURY_MPI_ROOT

mercury_prepare_environment() {
    mkdir -p "$MERCURY_WORK_ROOT"
    MERCURY_WORK_ROOT="$(cd "$MERCURY_WORK_ROOT" && pwd -P)"
    export MERCURY_WORK_ROOT
    local mercury_runtime="$MERCURY_WORK_ROOT/.runtime"
    mkdir -p "$mercury_runtime"/{cache,home,mpi,shm}
    export TMPDIR="$mercury_runtime" TMP="$mercury_runtime" TEMP="$mercury_runtime"
    export HOME="$mercury_runtime/home" PYTHONNOUSERSITE=1
    export XDG_CACHE_HOME="$mercury_runtime/cache" CUDA_CACHE_PATH="$mercury_runtime/cache/cuda"
    export MPLCONFIGDIR="$mercury_runtime/cache/matplotlib"
    export OMPI_MCA_orte_tmpdir_base="$mercury_runtime/mpi" PMIX_MCA_ptl_base_tmpdir="$mercury_runtime/mpi"
    export PRTE_MCA_prte_tmpdir_base="$mercury_runtime/mpi" OMPI_MCA_btl_sm_backing_directory="$mercury_runtime/shm"
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    export CUBLAS_WORKSPACE_CONFIG=:4096:8
    if [[ -n "${MERCURY_MPI_ROOT:-}" ]]; then
        export OPAL_PREFIX="$MERCURY_MPI_ROOT" PRTE_PREFIX="$MERCURY_MPI_ROOT" PMIX_PREFIX="$MERCURY_MPI_ROOT"
        export PATH="$MERCURY_MPI_ROOT/bin:$PATH"
        export LD_LIBRARY_PATH="$MERCURY_MPI_ROOT/lib:${LD_LIBRARY_PATH:-}"
    fi
    if [[ -n "${CUDA_HOME:-}" ]]; then
        export PATH="$CUDA_HOME/bin:$PATH"
        export LD_LIBRARY_PATH="$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
    fi
}
