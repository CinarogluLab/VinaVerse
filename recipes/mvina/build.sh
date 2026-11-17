#!/bin/bash
# Phase 0 oracle: mvina. Upstream ships only a prebuilt static Linux binary (no source), so the oracle is that
# binary, copied unmodified (sha256 recorded in engines.yaml).
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
mkdir -p "$root/build/mvina/bin"
install -m 0755 "$root/engines/mvina/mvina" "$root/build/mvina/bin/mvina"
sha256sum "$root/build/mvina/bin/mvina"
