"""Phase 0 CPU oracle: PSOVina 1.1 (SourceForge tarball; --num_particles 8, w 0.72984, c1 = c2 = 1.4962)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("psovina", "psovina", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
