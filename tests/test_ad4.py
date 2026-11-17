"""AD4 map preparation (vinaverse.ad4). No AutoGrid run."""
import pytest

from vinaverse import ROOT, ad4


def test_uncharged_receptor_is_refused_before_autogrid(tmp_path):
    fixture = ROOT / "tests/fixtures/5s8i"  # Vina-ACO example receptor: no partial charges
    with pytest.raises(ValueError, match="no partial charges"):
        ad4.maps(fixture / "receptor.pdbqt", fixture / "ligand.pdbqt", [0, 0, 0], [20, 20, 20], tmp_path)


def test_ad_types_unique_in_first_appearance_order():
    types = ad4.ad_types(ROOT / "tests/fixtures/1iep/ligand.pdbqt")
    assert types[:4] == ["N", "C", "OA", "HD"] and len(types) == len(set(types))


# Review 2026-10-27: Meeko macrocycle types (CG0-CG3 carbons, G0-G3 dummies) must map as core's ad4cache does.
def test_macrocycle_types_use_the_carbon_map(tmp_path):
    atom = "ATOM      1  C   UNL     1       0.000   0.000   0.000  0.00  0.00    +0.000 {}\n"
    lig = tmp_path / "lig.pdbqt"
    lig.write_text("".join(atom.format(t) for t in ["CG0", "G0", "OA", "CG1", "G1", "C", "A"]))
    assert ad4.ad_types(lig) == ["C", "OA", "A"]
