"""Phase 0 CPU oracle: GlycoTorch Vina (Vina-Carb 1.0 + GAG torsion energies; EricBoittier/GlycoTorch-Vina)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("GlycoTorchVina", "GlycoTorchVina", receptor, ligand, center, size, seed=seed, scoring="gtv",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
