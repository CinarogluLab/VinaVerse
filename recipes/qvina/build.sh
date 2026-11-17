#!/bin/bash
# Phase 0 oracle: QuickVina 2.1 (branch qvina2) of engines/qvina, unmodified, legacy Boost (see recipes/_vina_make.sh).
# The submodule is pinned to master; this branch commit is staged with git archive (engines/ untouched).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
stage="$(mktemp -d)"; trap 'rm -rf "$stage"' EXIT
git -C "$root/engines/qvina" archive 0d064d4760f231ca8acec22e3cea63daa25879de | tar -x -C "$stage"
VV_SRC="$stage" exec "$(dirname "$0")/../_vina_make.sh" qvina . vina
