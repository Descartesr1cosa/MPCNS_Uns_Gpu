#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
# Compilation always belongs to this source checkout.
export MERCURY_BUILD_ROOT="$MERCURY_PROJECT/build"
mercury_prepare_environment
cd "$MERCURY_WORK_ROOT"
for tool in cmake nvcc; do
    command -v "$tool" >/dev/null || { echo "Missing $tool; load your compiler/CUDA environment first." >&2; exit 1; }
done
if [[ -z "${CUDA_ARCH:-}" ]]; then
    capability="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n 1 || true)"
    [[ "$capability" =~ ^[0-9]+\.[0-9]+$ ]] || { echo "Set CUDA_ARCH (e.g. sm_89) when no GPU is visible." >&2; exit 1; }
    CUDA_ARCH="sm_${capability/./}"
fi
printf 'C++ build directory: %s\n' "$MERCURY_BUILD_ROOT"
cmake -S "$MERCURY_PROJECT/reference" -B "$MERCURY_BUILD_ROOT" \
  -DUNS_BUILD_TESTS=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build "$MERCURY_BUILD_ROOT" --target mpcns_pre mercury_export MercuryUns \
  --parallel "${JOBS:-8}"
cuda_command=(nvcc -O3 -std=c++17 -arch="$CUDA_ARCH" --fmad=false -Xcompiler=-fPIC -shared
  "$MERCURY_PROJECT/gpu/solver.cu" -o "$MERCURY_BUILD_ROOT/libmercury_gpu.so" -lcublas
  -Xlinker=-rpath -Xlinker="$CUDA_HOME/lib64")
signature="$(printf '%q ' "${cuda_command[@]}"; nvcc --version)"
stamp="$MERCURY_BUILD_ROOT/cuda-command.txt"
rebuild=0
[[ -f "$stamp" && "$(cat "$stamp")" == "$signature" ]] || rebuild=1
for source in "$MERCURY_PROJECT"/gpu/*.cu "$MERCURY_PROJECT"/gpu/*.cuh "$MERCURY_PROJECT"/gpu/*.h; do
    [[ "$MERCURY_BUILD_ROOT/libmercury_gpu.so" -nt "$source" ]] || rebuild=1
done
if ((rebuild)); then
    printf 'Compiling CUDA solver: %s\n' "$MERCURY_BUILD_ROOT/libmercury_gpu.so"
    "${cuda_command[@]}"
    printf '%s\n' "$signature" > "$stamp"
else
    echo "CUDA solver is up to date."
fi
printf '%s\n' "$CUDA_HOME" > "$MERCURY_BUILD_ROOT/cuda-home.txt"
printf '%s\n' "${MERCURY_MPI_ROOT:-}" > "$MERCURY_BUILD_ROOT/mpi-home.txt"
