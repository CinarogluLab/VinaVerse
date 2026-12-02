"""vinaverse unified CPU engine (build/core/bin/vv_core): one binary, `--search` x `--scoring`."""
import functools
import subprocess
import tempfile

from vinaverse import ROOT, ad4
from vinaverse.oracles import _vina_cli


@functools.lru_cache(maxsize=1)
def _git_head() -> str:
    return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--verify", "-q", "HEAD"],
                          capture_output=True, text=True).stdout.strip() or "uncommitted"


def dock(receptor, ligand, center, size, *, seed, search="mc", scoring="vina", exhaustiveness=8, args=()):
    """scoring ad4: AutoGrid4 maps are built for this receptor, ligand types and box, then passed as --maps."""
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
    with tempfile.TemporaryDirectory() as tmp:
        return run(ad4.maps(receptor, ligand, center, size, tmp))
