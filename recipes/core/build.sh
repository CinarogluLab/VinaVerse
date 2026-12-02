#!/bin/bash
# vinaverse unified CPU engine (core/, Vina 1.2.7 + Vina-ACO base) → build/core/bin/vv_core.
# NATIVE=OFF for the same reason as the oracles: results must not depend on the build machine's CPU.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
extra=()
if [ -n "${BOOST_ROOT:-}" ]; then
    extra=(-DBOOST_ROOT="$BOOST_ROOT" -DBoost_NO_SYSTEM_PATHS=ON)
elif [ -n "${CONDA_PREFIX:-}" ] && [ -f "$CONDA_PREFIX/include/boost/version.hpp" ]; then
    extra=(-DBOOST_ROOT="$CONDA_PREFIX" -DBoost_NO_SYSTEM_PATHS=ON)
fi
if [ -n "${VV_EIGEN_DIR:-}" ]; then
    eigen=$VV_EIGEN_DIR
else
    eigen=""
    if command -v conda >/dev/null 2>&1; then
        if conda_base=$(conda info --base); then
            candidate="$conda_base/envs/vz-legacy/include/eigen3"
            if [ -f "$candidate/Eigen/Dense" ]; then eigen=$candidate; fi
        fi
    fi
    if [ -z "$eigen" ] && [ -f /usr/include/eigen3/Eigen/Dense ]; then
        eigen=/usr/include/eigen3
        echo "Warning: using system Eigen; empso parity expects Eigen 3.3.9." >&2
    fi
fi
if [ -z "$eigen" ] || [ ! -f "$eigen/Eigen/Dense" ]; then
    echo "Error: Eigen headers not found; set VV_EIGEN_DIR to an include directory containing Eigen/Dense (3.3.9 for empso parity)." >&2
    exit 1
fi
cmake -S "$root/core" -B "$root/build/core" -DCMAKE_BUILD_TYPE=Release -DVINA_ACO_NATIVE=OFF -DVV_EIGEN_DIR="$eigen" "${extra[@]}"
cmake --build "$root/build/core" -j"$(nproc)"
