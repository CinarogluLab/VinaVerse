"""Phase 0 CPU oracle: MPSOVina (multi-swarm PSO, --num_particles default 8, --opt default 1) (upstream defaults for all method parameters)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("mpsovina", "mpsovina", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
