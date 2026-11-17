#!/bin/bash
# Phase 0 oracle: GlycoTorch Vina (EricBoittier/GlycoTorch-Vina @ cc4f486), source with documented recipe patches, legacy Boost
# (see recipes/_vina_make.sh); upstream C_OPTIONS (-O3 -Ofast -std=c++11) kept. posix-my_pid.patch: build fix.
# Upstream links -lglylib but calls nothing from it; the shared LIBS list leaves it out.
# Upstream compiles through `nvcc --compiler-options=...` (no CUDA code: nvcc only forwards to the host g++);
# CC passes the same options to g++ directly.
set -euo pipefail
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0"   # conda Boost 1.67 uses the old string ABI
exec "$(dirname "$0")/../_vina_make.sh" GlycoTorchVina autodock_vina_1_1_2 GlycoTorchVina \
	CC='$(GPP) -g -fPIC $(C_PLATFORM) -ansi -Wno-long-long $(C_OPTIONS) $(INCFLAGS)'
