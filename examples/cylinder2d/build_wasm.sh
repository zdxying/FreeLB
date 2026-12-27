#!/usr/bin/env bash
# Build the cylinder2d WASM modules (single-threaded, float, no OpenMP/MPI/CUDA).
# - build/cylinder2d.js + .wasm : ES module for the static web page
# - build/cylinder2d_node.cjs   : CommonJS module for the Node smoke/benchmark
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p build

COMMON=(-std=c++17 -O3 -DFLOAT_TYPE=float -I../../src -Iwasm_compat
        -sWASM=1 -sMODULARIZE=1 -sEXPORT_NAME=createCylinder2DSim
        -sALLOW_MEMORY_GROWTH=1)

em++ "${COMMON[@]}" -sENVIRONMENT=web -sEXPORT_ES6=1 \
  wasm_api.cpp -o build/cylinder2d.js

em++ "${COMMON[@]}" -sENVIRONMENT=node \
  wasm_api.cpp -o build/cylinder2d_node.cjs

ls -l build/cylinder2d.js build/cylinder2d.wasm build/cylinder2d_node.cjs
