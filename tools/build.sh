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
cmake --build "$MERCURY_BUILD_ROOT" --target mpcns_pre mercury_export MercuryUns lunar_export LunarUns mars_export MarsUns \
  --parallel "${JOBS:-8}"
# One shared library per model; each is rebuilt when its command line, the compiler or a GPU source changes.
build_cuda() {   # name source extra-flags...
    local name="$1" source="$2"; shift 2
    local library="$MERCURY_BUILD_ROOT/lib${name}_gpu.so"
    local cuda_command=(nvcc -O3 -std=c++17 -arch="$CUDA_ARCH" --fmad=false -diag-suppress 20012 -Xcompiler=-fPIC -shared
      "$MERCURY_PROJECT/gpu/$source" -o "$library" -lcublas
      -Xlinker=-rpath -Xlinker="$CUDA_HOME/lib64" "$@")
    local signature stamp="$MERCURY_BUILD_ROOT/cuda-command-$name.txt" rebuild=0 file
    signature="$(printf '%q ' "${cuda_command[@]}"; nvcc --version)"
    [[ -f "$stamp" && "$(cat "$stamp")" == "$signature" ]] || rebuild=1
    for file in "$MERCURY_PROJECT"/gpu/*.cu "$MERCURY_PROJECT"/gpu/*.cuh "$MERCURY_PROJECT"/gpu/*.h; do
        [[ "$library" -nt "$file" ]] || rebuild=1
    done
    if ((rebuild)); then
        printf 'Compiling CUDA solver: %s\n' "$library"
        "${cuda_command[@]}"
        printf '%s\n' "$signature" > "$stamp"
    else
        echo "CUDA solver $name is up to date."
    fi
}
build_cuda mercury solver.cu
build_cuda lunar lunar.cu
build_cuda mars mars.cu --expt-relaxed-constexpr -I"$MERCURY_PROJECT/reference/MarsUns"
printf '%s\n' "$CUDA_HOME" > "$MERCURY_BUILD_ROOT/cuda-home.txt"
printf '%s\n' "${MERCURY_MPI_ROOT:-}" > "$MERCURY_BUILD_ROOT/mpi-home.txt"
