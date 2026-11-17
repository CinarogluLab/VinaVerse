"""Phase 0 CPU oracle: RDPSOVina (random-drift PSO, --num_particles default 12) (upstream defaults for all method parameters)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("rdpsovina", "rdpsovina", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
