"""Phase 0 CPU oracle: PSOVina2LS 1.1 (two-stage local search; --num_particles 8, w 0.36, c1 = c2 = 0.99)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("psovina2ls", "psovina2ls", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
