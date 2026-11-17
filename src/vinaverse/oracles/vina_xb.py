"""Phase 0 CPU oracle: VinaXB (Vina 1.1.2 + XBSF halogen-bond term) (upstream defaults for all method parameters)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("vina_xb", "vinaXB", receptor, ligand, center, size, seed=seed, scoring="xbsf",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
