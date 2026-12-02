"""vinaverse unified CPU engine (build/core/bin/vv_core): one binary, `--search` x `--scoring`."""
import functools
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

from vinaverse import ROOT, ad4
from vinaverse.oracles import _vina_cli
from vinaverse.provenance import sha256


@functools.lru_cache(maxsize=1)
def _git_head() -> str:
    return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--verify", "-q", "HEAD"],
                          capture_output=True, text=True).stdout.strip() or "uncommitted"


def _ad4_cached_maps(receptor, ligand, center, size) -> Path:
    """Reuse AutoGrid4 maps across runs with identical receptor, ligand, and box."""
    key_data = json.dumps({
        "rec": sha256(receptor),
        "lig": sha256(ligand),
        "center": [round(float(x), 6) for x in center],
        "size": [round(float(x), 6) for x in size],
    }, sort_keys=True).encode()
    key = hashlib.sha256(key_data).hexdigest()[:24]
    cache_root = Path(os.environ.get("VV_AD4_CACHE", Path(tempfile.gettempdir()) / "vinaverse_ad4_cache"))
    target = cache_root / key
    marker = target / ".ready"
    prefix = target / Path(receptor).stem
    if marker.is_file():
        return prefix
    cache_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache_root) as tmp:
        built = ad4.maps(receptor, ligand, center, size, tmp)
        (Path(tmp) / ".ready").write_text(key + "\n")
        try:
            Path(tmp).rename(target)
        except OSError:
            if not marker.is_file():
                raise
    return prefix


def dock(receptor, ligand, center, size, *, seed, search="mc", scoring="vina", exhaustiveness=8, args=()):
    """scoring ad4: AutoGrid4 maps are built (and cached by content/box) then passed as --maps."""
    commit = _git_head()
    search_meta = {"search": search, "exhaustiveness": exhaustiveness}
    if args:
        search_meta["args"] = [str(a) for a in args]
    run = lambda maps=None: _vina_cli.dock(
        "core", "vv_core", receptor, ligand, center, size, seed=seed, scoring=scoring, commit=commit, device="cpu",
        search=search_meta, maps=maps,
        env={"VINA_EVAL_AUDIT": "1"},  # energy+gradient evaluations of the search -> provenance
        args=["--search", search, "--scoring", scoring, "--exhaustiveness", exhaustiveness, *args])
    if scoring != "ad4":
        return run()
    return run(_ad4_cached_maps(receptor, ligand, center, size))
