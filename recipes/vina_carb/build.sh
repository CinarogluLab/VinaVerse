#!/bin/bash
# Phase 0 oracle: Vina-Carb (Alicecomma/VinaCarb @ baf0759), source with documented recipe patches, legacy Boost (see _vina_make.sh).
# It links GLYCAM's glylib (ring planes for the CHI terms), which the repo does not include: glylib is fetched at
# build time at a pinned commit of its "legacy" branch (for pre-2024 code; github.com/GLYCAM-Web/glylib, no
# licence file, so never vendored), built as a C library, and VinaCarb's include/link flags point at it.
# At run time Vina-Carb reads $VINA_CARB/autodock_vina_1_1_2/src/lib/canonicals.txt (its ring templates); the repo
# keeps it at src/lib/, so it is copied to build/vina_carb/home/ in that layout (run with VINA_CARB=build/vina_carb/home).
# boost-filesystem-v3.patch: build fix (Boost.Filesystem v2 calls).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0"   # conda Boost 1.67 uses the old string ABI
glylib_commit=cf483e05da5574a04f89241631d320be7f074f5a
gly="$root/build/_downloads/glylib-${glylib_commit:0:7}"
if [ ! -f "$gly/lib/libglylib.a" ]; then
	mkdir -p "$gly"
	git -C "$gly" init -q
	git -C "$gly" fetch -q --depth 1 https://github.com/GLYCAM-Web/glylib "$glylib_commit"
	git -C "$gly" checkout -q FETCH_HEAD
	make -C "$gly/lib" >/dev/null
fi
"$(dirname "$0")/../_vina_make.sh" vina_carb . vina-carb \
	INCFLAGS="-I $VV_BOOST/include -I $gly/inc" \
	LIBS="-lboost_system -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options -L$gly/lib -lglylib -lm"
home="$root/build/vina_carb/home/autodock_vina_1_1_2/src/lib"
mkdir -p "$home" && cp "$root/engines/vina_carb/src/lib/canonicals.txt" "$home/"
