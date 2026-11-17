# CPU oracles (reference binaries built from the pinned upstream sources) and the unified CPU engine vv_core.
oracle:
	@test -n "$(ENGINE)" || (echo "usage: make oracle ENGINE=<name>"; exit 2)
	recipes/$(ENGINE)/build.sh

core:
	recipes/core/build.sh

.PHONY: oracle core
