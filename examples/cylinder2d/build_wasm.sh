#!/usr/bin/env bash
# Build the cylinder2d WASM modules (single-threaded, float, no OpenMP/MPI/CUDA).
# - build/cylinder2d.js + .wasm : ES module for the static web page
# - build/cylinder2d_node.cjs   : CommonJS module for the Node smoke/benchmark
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p build

GEN=../../generated
for h in moment equilibrium force; do
  if [ ! -f "$GEN/lbm/$h.ur.h" ]; then
    echo "[build_wasm] missing $GEN/lbm/$h.ur.h; run: make -C ../../tools/cse gen" >&2
    exit 1
  fi
done

COMMON=(-std=c++17 -O3 -DFLOAT_TYPE=float -D_UNROLLFOR -I"$GEN" -I../../src -Iwasm_compat
        -sWASM=1 -sMODULARIZE=1 -sEXPORT_NAME=createCylinder2DSim
        -sALLOW_MEMORY_GROWTH=1)

em++ "${COMMON[@]}" -sENVIRONMENT=web -sEXPORT_ES6=1 \
  wasm_api.cpp -o build/cylinder2d.js

em++ "${COMMON[@]}" -sENVIRONMENT=node \
  wasm_api.cpp -o build/cylinder2d_node.cjs

ls -l build/cylinder2d.js build/cylinder2d.wasm build/cylinder2d_node.cjs
