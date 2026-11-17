#!/bin/bash
# Phase 0 oracle: AutoDock Koto (codezhouj/Molecular_Docking @ b557711, Koto/source), source with documented recipe patches, legacy Boost.
# Upstream ships a flat source/ (plus Windows/Linux binaries) and no makefile, so every .cpp is compiled with Vina
# 1.1.2's release flags (-ansi -O3 -DNDEBUG, as makefile_common) and linked against the vz-legacy Boost.
# use-seed.patch: upstream overwrote --seed with auto_seed() inside do_search.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
prefix=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
out="$root/build/autodock_koto" src="$root/build/autodock_koto/src"
mkdir -p "$out/obj" "$out/bin" "$src"
cp "$root"/engines/autodock_koto/Koto/source/*.cpp "$root"/engines/autodock_koto/Koto/source/*.h "$src/"   # staged copy: patches apply here, engines/ is never written
for p in "$root/recipes/autodock_koto"/*.patch; do [ -e "$p" ] && patch -s -d "$src" -p1 < "$p"; done
export OBJ="$out/obj"
flags=(-pthread -D_GLIBCXX_USE_CXX11_ABI=0 -ansi -Wno-long-long -O3 -DNDEBUG -I "$prefix/include")
# xargs exits non-zero if any compile fails (a bare `wait` dropped background failures); obj/ starts empty so a
# failed compile can't leave a stale object to link
rm -rf "$out/obj" && mkdir -p "$out/obj"
printf '%s\0' "$src"/*.cpp | xargs -0 -P "$(nproc)" -I{} sh -c 'f="$1"; shift; g++ "$@" -c "$f" -o "$OBJ/$(basename "${f%.cpp}").o"' _ {} "${flags[@]}"
g++ -pthread -o "$out/bin/koto" "$out"/obj/*.o -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" \
	-lboost_system -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options
