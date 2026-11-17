"""Phase 0 CPU oracle: AutoDock Koto (L-SHADE differential evolution + gradient step; codezhouj/Molecular_Docking)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("autodock_koto", "koto", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
