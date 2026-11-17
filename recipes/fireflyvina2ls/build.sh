#!/bin/bash
# Phase 0 oracle: FireflyVina2LS (MarcusAo/FireflyVina2LS @ 488752f), unmodified source, legacy Boost
# (see recipes/_vina_make.sh). kmeans.cpp calls rand() without srand: deterministic (glibc seed 1) at cpu = 1,
# independent of --seed; kept as upstream.
set -euo pipefail
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0"   # conda Boost 1.67 uses the old string ABI
exec "$(dirname "$0")/../_vina_make.sh" fireflyvina2ls . fireflyvina2ls
