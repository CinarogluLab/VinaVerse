"""Phase 0 CPU oracle: FWAVina 1.0 (fireworks algorithm; --num_firework default 9)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("fwavina", "fwavina", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness])
