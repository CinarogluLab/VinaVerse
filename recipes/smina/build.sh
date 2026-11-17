#!/bin/bash
# Phase 0 oracle: smina (git.code.sf.net/p/smina/code @ 192d6fd), unmodified source, out-of-tree CMake build.
# GPL-2.0: the binary is only ever run as a separate process (CONTRIBUTING.md §6); nothing from it goes into core/.
# Deps: conda base Boost 1.82 + Open Babel 3.1.1; Eigen 3.3.9 from vz-legacy (header-only, as the empsovina oracle).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
prefix=${CONDA_PREFIX:-$(conda info --base)}
out="$root/build/smina"
cmake -S "$root/engines/smina" -B "$out/cmake" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix" \
	-DBOOST_ROOT="$prefix" -DBoost_NO_SYSTEM_PATHS=ON -DEigen3_DIR="$(conda info --base)/envs/vz-legacy/share/eigen3/cmake" \
	-DCMAKE_BUILD_RPATH="$prefix/lib"
cmake --build "$out/cmake" --target smina -j"$(nproc)"
mkdir -p "$out/bin"
cp "$out/cmake/smina" "$out/bin/smina"
