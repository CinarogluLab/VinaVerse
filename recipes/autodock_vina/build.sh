#!/bin/bash
# Phase 0 oracle: AutoDock Vina 1.2 (upstream Makefile). -static dropped (C_PLATFORM) so it links conda Boost;
# GIT_VERSION pinned because `git describe` would otherwise read the vinaverse repo.
set -euo pipefail
v=$(git -C "$(dirname "$0")/../../engines/autodock_vina" describe --abbrev=7 --always --tags)
exec "$(dirname "$0")/../_vina_make.sh" autodock_vina . vina GIT_VERSION="$v"
