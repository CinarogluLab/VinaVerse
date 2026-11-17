#!/bin/bash
# Shared recipe for Vina-layout engines (build/makefile_common + build/linux/release/Makefile, src/ beside build/).
# Upstream Makefiles build in-tree with ../../../src paths, so we stage a copy under build/<name>/
# (src/ + makefiles only — repos ship stale .o files and binaries) and run make there; engines/ is never written.
# Overrides, all build-environment only (no source or numeric-flag changes):
#   GPP=g++, BASE=$VV_BOOST     upstream hard-codes developers' compiler/Boost paths
#   C_PLATFORM=-pthread         -static can't link conda's shared Boost
#   LIBS: all five Boost libs   some forks omit ones they use (fine with -static, not with .so)
# Upstream C_OPTIONS (-O3, -Ofast, -O0, -std=…) and -ansi are kept. Vina 1.1.2 forks are built against
# VV_BOOST=<vz-legacy env> (Boost 1.67, still C++03-compatible), with source changes limited to the documented recipe patches.
# VV_CFLAGS: extra compiler flags (legacy env: -D_GLIBCXX_USE_CXX11_ABI=0 to match conda Boost 1.67; Eigen path).
# VV_SRC: build from this tree instead of engines/<name>/<subdir> (recipes that pin a non-checked-out branch).
# usage: [VV_BOOST=prefix] [VV_CFLAGS=…] [VV_SRC=dir] _vina_make.sh <name> <subdir of engines/<name>> <make target> [make VAR=value ...]
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
name=$1 sub=$2 target=$3; shift 3
src="${VV_SRC:-$root/engines/$name/$sub}" out="$root/build/$name" rel="$out/build/linux/release"  # VV_SRC: staged tree (e.g. git archive of a branch)
rm -rf "$out" && mkdir -p "$rel"
cp -r "$src/src" "$out/src"
cp "$src/build/makefile_common" "$out/build/"
cp "$src/build/linux/release/"{Makefile,dependencies} "$rel/"
for p in "$root/recipes/$name"/*.patch; do [ -e "$p" ] && patch -s -d "$out" -p1 < "$p"; done
prefix=${VV_BOOST:-${CONDA_PREFIX:-/usr}}
make -C "$rel" -j"$(nproc)" "$target" GPP=g++ BASE="$prefix" BOOST_INCLUDE="$prefix/include" \
     C_PLATFORM="-pthread ${VV_CFLAGS:-}" LDFLAGS="-L$prefix/lib -Wl,-rpath,$prefix/lib" \
     LIBS="-lboost_system -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options" "$@"
mkdir -p "$out/bin" && cp "$rel/$target" "$out/bin/"
