#!/bin/bash
# Phase 0 oracle: idock (gloglita/idock @ 3e9bcb6, 2013 snapshot of HongjianLi/idock), unmodified source.
# Upstream Makefile: clang++ -O3 -DNDEBUG -std=c++11 against Boost 1.53; built here out of tree with the same flags,
# g++ (clang++ here has no libstdc++ headers) and conda's Boost (system, program_options, filesystem).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
prefix=${CONDA_PREFIX:-$(conda info --base)}
cxx=${CXX:-g++}
src="$root/engines/idock/src" out="$root/build/idock"
mkdir -p "$out/obj" "$out/bin"
for f in scoring_function thread_pool receptor ligand main; do
	"$cxx" -O3 -DNDEBUG -std=c++11 -I"$prefix/include" -c "$src/$f.cpp" -o "$out/obj/$f.o" &
done
wait
"$cxx" -o "$out/bin/idock" "$out"/obj/*.o -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -pthread \
	-lboost_system -lboost_program_options -lboost_filesystem
