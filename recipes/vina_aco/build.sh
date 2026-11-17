#!/bin/bash
# Phase 0 oracle: Vina-ACO, unmodified, built out of tree into build/vina_aco/bin/vina_aco.
# NATIVE=OFF: -march=native would make oracle numerics depend on the build machine's CPU.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
src="$root/engines/vina_aco" out="$root/build/vina_aco"
BOOST_ROOT=${BOOST_ROOT:-${CONDA_PREFIX:-}}
extra=()
if [ -n "$BOOST_ROOT" ]; then extra=(-DBOOST_ROOT="$BOOST_ROOT" -DBoost_NO_SYSTEM_PATHS=ON); fi
cmake -S "$src" -B "$out" -DCMAKE_BUILD_TYPE=Release -DVINA_ACO_NATIVE=OFF -DVINA_ACO_TESTS=OFF \
      -DVINA_ACO_BIN_DIR="$out/bin" "${extra[@]}"
cmake --build "$out" -j"$(nproc)"
