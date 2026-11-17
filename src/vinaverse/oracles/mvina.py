"""Phase 0 CPU oracle: mvina (prebuilt upstream binary; Vina 1.1.2 with re-fitted weights)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("mvina", "mvina", receptor, ligand, center, size, seed=seed, scoring="mvina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
