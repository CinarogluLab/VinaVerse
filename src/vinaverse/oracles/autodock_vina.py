"""Phase 0 CPU oracle: AutoDock Vina 1.2 (Monte Carlo + BFGS)."""
import tempfile

from vinaverse import ad4
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, scoring="vina", exhaustiveness=8):
    """scoring: vina | vinardo | ad4 (AutoGrid4 maps built for this receptor, ligand and box; see vinaverse.ad4)."""
    run = lambda maps=None: _vina_cli.dock("autodock_vina", "vina", receptor, ligand, center, size, seed=seed,
                                           scoring=scoring, search={"exhaustiveness": exhaustiveness}, maps=maps,
                                           args=["--scoring", scoring, "--exhaustiveness", exhaustiveness])
    if scoring != "ad4":
        return run()
    with tempfile.TemporaryDirectory() as tmp:
        return run(ad4.maps(receptor, ligand, center, size, tmp))
