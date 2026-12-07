#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/environment.sh"
cd "$MERCURY_TMP"
cmake -S "$MERCURY_PROJECT/reference" -B "$MERCURY_TMP/build" \
  -DUNS_BUILD_TESTS=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build "$MERCURY_TMP/build" --target mpcns_pre mercury_export MercuryUns \
  --parallel "${JOBS:-8}"
nvcc -O3 -std=c++17 -arch="${CUDA_ARCH:-sm_89}" --fmad=false -Xcompiler=-fPIC -shared \
  "$MERCURY_PROJECT/gpu/solver.cu" -o "$MERCURY_TMP/build/libmercury_gpu.so" -lcublas \
  -Xlinker=-rpath -Xlinker="$CUDA_HOME/lib64"
