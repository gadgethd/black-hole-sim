#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
if [[ -x /usr/local/cuda-13.2/bin/nvcc && -z "${CUDACXX:-}" ]]; then
  export CUDACXX=/usr/local/cuda-13.2/bin/nvcc
fi
with_cuda=OFF
if [[ -n "${CUDACXX:-}" || -x "$(command -v nvcc)" ]]; then with_cuda=ON; fi
cmake -DUMBRA_CUDA="$with_cuda" -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build build --parallel 6
ctest --test-dir build --output-on-failure
