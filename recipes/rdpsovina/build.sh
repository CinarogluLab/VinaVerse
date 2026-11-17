#!/bin/bash
# Phase 0 oracle: rdpsovina, source with documented recipe patches, legacy Boost (see recipes/_vina_make.sh).
set -euo pipefail
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
exec "$(dirname "$0")/../_vina_make.sh" rdpsovina . rdpsovina 
