#!/bin/bash
# Phase 0 oracle: PSOVina2LS 1.1 from SourceForge (byte-identical to GiottoTai/PSOVina2LS_1.1): sha256-pinned
# tarball, fetched at build time (never vendored), source with documented recipe patches, legacy Boost (see recipes/_vina_make.sh).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
name=psovina2ls tb=psovina2ls-1.1 sha=aa2c53427f7691814aefbc349a061c8046c2b451a228f179b16975b11092baa8
cache="$root/build/_downloads"; mkdir -p "$cache"
[ -s "$cache/$tb.tar.gz" ] || curl -sfL -o "$cache/$tb.tar.gz" "https://sourceforge.net/projects/psovina/files/$tb.tar.gz/download"
echo "$sha  $cache/$tb.tar.gz" | sha256sum -c --quiet
tar -xzf "$cache/$tb.tar.gz" -C "$cache"   # → build/_downloads/psovina2ls-1.1/ (overwritten on rebuild)
VV_SRC="$cache/$tb" exec "$(dirname "$0")/../_vina_make.sh" $name . psovina2ls
