"""Phase 0 CPU oracle: smina (Vina 1.1.2 fork with selectable/custom scoring; GPL-2.0, run as a separate process).

Builtin scoring functions at the pinned commit: ad4_scoring, default, dkoes_fast, dkoes_scoring,
dkoes_scoring_old, vina, vinardo."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, scoring="vina", exhaustiveness=8):
    return _vina_cli.dock("smina", "smina", receptor, ligand, center, size, seed=seed, scoring=scoring,
                          search={"exhaustiveness": exhaustiveness},
                          args=["--scoring", scoring, "--exhaustiveness", exhaustiveness])
