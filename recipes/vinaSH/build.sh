#!/bin/bash
# Phase 0 oracle: vinaSH, source with documented recipe patches, legacy Boost (see recipes/_vina_make.sh).
# Upstream makefile_common omits visited.o although bfgs.h calls visited::interesting (QuickVina 2 code).
set -euo pipefail
export VV_BOOST=${VV_BOOST:-$(conda info --base)/envs/vz-legacy}
export VV_CFLAGS="-D_GLIBCXX_USE_CXX11_ABI=0 -I$VV_BOOST/include/eigen3"   # conda Boost 1.67 uses the old string ABI
exec "$(dirname "$0")/../_vina_make.sh" vinaSH source_code vinaSH LIBOBJ='cache.o coords.o current_weights.o everything.o grid.o szv_grid.o manifold.o model.o monte_carlo.o mutate.o my_pid.o naive_non_cache.o non_cache.o parallel_mc.o parse_pdbqt.o pdb.o quasi_newton.o quaternion.o random.o ssd.o terms.o weighted_terms.o visited.o'
