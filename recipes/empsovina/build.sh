#!/bin/bash
# Phase 0 oracle: empsovina, source with documented recipe patches, legacy Boost (see recipes/_vina_make.sh). Needs Eigen 3.3 (Eigen ≥3.4.90 requires C++14).
# C_OPTIONS: upstream's release Makefile has -O0 -DNDEBUG (the only fork that does); -O3 -DNDEBUG, as Vina 1.1.2's
# makefile_common, runs ~10x faster. Not bitwise equal to -O0: one evaluation differs in its last bit (5s8i seed 1,
# call 3081 of 15562, same pose) and the chaotic search diverges from there; -O1..-O3 agree with each other.
# Statistically equal (22 runs: top energy -0.12 +- 0.15 kcal/mol O3 - O0) and core parity passes (2026-10-27).
set -euo pipefail
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
exec "$(dirname "$0")/../_vina_make.sh" empsovina . empsovina C_OPTIONS="-O3 -DNDEBUG"
