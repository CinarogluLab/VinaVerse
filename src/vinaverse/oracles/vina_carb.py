"""Phase 0 CPU oracle: Vina-Carb (Vina 1.1.2 + CHI glycosidic torsion energies; Alicecomma/VinaCarb)."""
from vinaverse import ROOT
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("vina_carb", "vina-carb", receptor, ligand, center, size, seed=seed, scoring="vina_carb",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness],
                          env={"VINA_CARB": str(ROOT / "build/vina_carb/home")})
