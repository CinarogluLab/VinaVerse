"""Phase 0 CPU oracle: EMPSOVina (multi-species PSO; binary reports 'PSOVina version 2.0') (upstream defaults for all method parameters)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("empsovina", "empsovina", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
