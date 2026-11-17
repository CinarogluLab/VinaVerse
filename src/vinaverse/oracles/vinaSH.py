"""Phase 0 CPU oracle: vinaSH (sulfur σ-hole term; this source tree is QuickVina 2.1-based) (upstream defaults for all method parameters)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("vinaSH", "vinaSH", receptor, ligand, center, size, seed=seed, scoring="sulfur",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
