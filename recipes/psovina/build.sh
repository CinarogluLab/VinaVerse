#!/bin/bash
# Phase 0 oracle: PSOVina 1.1 from SourceForge (no git repo upstream): sha256-pinned tarball, fetched at build
# time (never vendored), source with documented recipe patches, legacy Boost (see recipes/_vina_make.sh).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
name=psovina tb=psovina-1.1 sha=433f4d796f255fe9779a42089e82712acce5c84385226cb16e308058d310182c
cache="$root/build/_downloads"; mkdir -p "$cache"
[ -s "$cache/$tb.tar.gz" ] || curl -sfL -o "$cache/$tb.tar.gz" "https://sourceforge.net/projects/psovina/files/$tb.tar.gz/download"
echo "$sha  $cache/$tb.tar.gz" | sha256sum -c --quiet
tar -xzf "$cache/$tb.tar.gz" -C "$cache"   # → build/_downloads/psovina-1.1/ (overwritten on rebuild)
VV_SRC="$cache/$tb" exec "$(dirname "$0")/../_vina_make.sh" $name . psovina
