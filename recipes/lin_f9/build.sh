#!/bin/bash
# Phase 0 oracle: Lin_F9 (Yang & Zhang, JCIM 61:4630 (2021), doi:10.1021/acs.jcim.1c00737).
#
# Upstream github.com/cyangNYU/Lin_F9_test ships NO SOURCE — only a prebuilt, stripped, statically linked
# `smina.static` (a fork of smina, itself a fork of Vina 1.1.2). So unlike every other oracle here, this one
# cannot be built; it is fetched at build time and never vendored or redistributed (CONTRIBUTING.md §7).
# GPL-3.0: the binary is only ever run as a separate process; nothing from it goes into core/, and it is never
# disassembled — the port is re-implemented from the paper and checked against this binary's behaviour.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
out="$root/build/lin_f9/bin"
url="https://raw.githubusercontent.com/cyangNYU/Lin_F9_test/master/smina.static"
sha="01aa01529b1bef4141eac8420762d556f669fe635b59db23c2a2143b59dd0420"

mkdir -p "$out"
# `curl` is aliased to `curl -LO` in the maintainer's profile; aliases do not apply in scripts, but be explicit.
curl -fsSL -o "$out/smina.static" "$url"
echo "$sha  $out/smina.static" | sha256sum -c -
chmod +x "$out/smina.static"
"$out/smina.static" --version | head -1
