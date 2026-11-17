"""Phase 0 CPU oracle: QuickVina-W 1.2 (engines/qvina @ branch qvina-w, b6adc70)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("qvina-w", "qvina-w", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
