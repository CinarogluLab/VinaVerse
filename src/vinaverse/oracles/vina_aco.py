"""Phase 0 CPU oracle: Vina-ACO (validation only — never a vinaverse result, CONTRIBUTING.md §12)."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, variant="acor", preset="balanced", exhaustiveness=1):
    """ACO docking. exhaustiveness = number of independent colonies."""
    search = {"variant": variant, "preset": preset, "exhaustiveness": exhaustiveness}
    return _vina_cli.dock("vina_aco", "vina_aco", receptor, ligand, center, size, seed=seed,
                          scoring="vina", search=search,
                          args=["--search", "aco", "--aco_variant", variant, "--aco_preset", preset,
                                "--exhaustiveness", exhaustiveness])
