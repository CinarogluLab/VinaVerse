#!/bin/bash
# Phase 0 oracle: QuickVina-W 1.2 (branch qvina-w of engines/qvina), unmodified source, legacy Boost.
# This branch builds with its top-level Makefile (in-tree, -std=c++0x; build/linux/ makefiles are stale), so the
# commit is staged with git archive and `make vina` runs there. Overrides are build-environment only (see _vina_make.sh).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
prefix=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
out="$root/build/qvina-w"
rm -rf "$out" && mkdir -p "$out/src" "$out/bin"
git -C "$root/engines/qvina" archive b6adc70b58d3b476fe654b51df7d9b3786427feb | tar -x -C "$out/src"
make -C "$out/src" -j"$(nproc)" vina GPP=g++ BASE="$prefix" BOOST_INCLUDE="$prefix/include" \
     C_PLATFORM="-pthread -D_GLIBCXX_USE_CXX11_ABI=0" LDFLAGS="-L$prefix/lib -Wl,-rpath,$prefix/lib" \
     LIBS="-lboost_system -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options"
cp "$out/src/vina" "$out/bin/qvina-w"
