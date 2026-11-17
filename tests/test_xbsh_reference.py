"""NumPy reference for the XBSF halogen-bond and sulfur σ-hole terms (src/vinaverse/reference/xbsh.py)."""
import json

import pytest

from vinaverse import ROOT
from vinaverse.reference import xbsh

SCORING = ROOT / "tests/fixtures/scoring"


def test_paper_worked_example_factors():
    # XBSF paper (doi:10.1186/s13321-016-0139-1), 3DY7: C–I···O 177.8° → Φ = 0.998; overlap 0.546 Å → D = 0.992
    (a, b, v), _, goods = xbsh.HALOGEN["I"]
    import numpy as np
    phi = (a * np.cos(np.radians((180 - 177.8) * v)) + b) / (a + b)
    assert round(phi, 3) == 0.998
    # the paper rounds δ to 0.546 Å (±0.0005 Å → ±0.0009 in D); its product 0.99014 implies D = 0.99237
    assert xbsh.slope_step(0.0, goods[0], -0.546) == pytest.approx(0.992, abs=1e-3)


def test_3dy7_iodine_term_matches_paper():
    d = SCORING / "3dy7"
    terms = xbsh.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt")
    assert terms["I"] == pytest.approx(0.99014, abs=5e-4)  # paper: 0.99014 from 3-digit factors
    assert terms["Cl"] == terms["Br"] == terms["S"] == 0


def test_1j91_has_no_halogen_bond():
    d = SCORING / "1j91"
    assert all(v == 0 for v in xbsh.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt").values())


def test_slope_step_both_directions():
    assert xbsh.slope_step(0.0, -0.5, -0.25) == pytest.approx(0.5)
    assert xbsh.slope_step(140, 165, 152.5) == pytest.approx(0.5)
    assert xbsh.slope_step(140, 165, 100) == 0 and xbsh.slope_step(140, 165, 170) == 1


def _pdbqt(path, records):
    lines = []
    for r in records:
        if isinstance(r, str):
            lines.append(r)
        else:
            serial, ad, (x, y, z) = r
            lines.append(f"ATOM  {serial:5d}  {ad:<3s} LIG     1    {x:8.3f}{y:8.3f}{z:8.3f}  0.00  0.00     0.000 {ad:<2s}")
    path.write_text("\n".join(lines) + "\n")


def test_bond_across_branch_axis(tmp_path):
    # Vina fixes the parent axis atom relative to the child fragment, so S (child) bonds to the root's
    # aromatic atom: two aromatic neighbours, θ = 180° to the receptor O → raw S = 1
    lig, rec = tmp_path / "lig.pdbqt", tmp_path / "rec.pdbqt"
    _pdbqt(lig, ["ROOT", (1, "A", (0, 0, 0)), "ENDROOT", "BRANCH   1   2",
                 (2, "C", (1.5, 0, 0)), (3, "S", (0, 1.7, 0)), (4, "A", (0, 3.4, 0)), "ENDBRANCH   1   2", "TORSDOF 1"])
    _pdbqt(rec, [(1, "OA", (0, 5.0, 0))])
    xyz, ad, frag, axes = xbsh.read_pdbqt(lig, topology=True)
    assert sorted(xbsh.bonds(xyz, ad, frag, axes)[2]) == [0, 3]
    assert xbsh.intermolecular(rec, lig)["S"] == pytest.approx(1.0)


# Review round 3 cases; tests/test_core.py checks core (Vina's own bonds) gives the same values.
SIBLING_BRANCHES = ["ROOT", (1, "A", (0, 0, 0)), "ENDROOT",
                    "BRANCH   1   2", (2, "S", (0, 1.7, 0)), "ENDBRANCH   1   2",
                    "BRANCH   1   3", (3, "A", (0, 3.4, 0)), "ENDBRANCH   1   3", "TORSDOF 2"]
METAL_RECEPTOR = [(1, "S", (0, 0, 0)), (2, "A", (0, -1.7, 0)), (3, "A", (-1.7, 0, 0)), (4, "Zn", (2, 0, 0))]


def test_sibling_branch_axis_atoms_are_fixed(tmp_path):
    lig, rec = tmp_path / "lig.pdbqt", tmp_path / "rec.pdbqt"
    _pdbqt(lig, SIBLING_BRANCHES)
    _pdbqt(rec, [(1, "OA", (0, 5.0, 0))])
    assert xbsh.intermolecular(rec, lig)["S"] == pytest.approx(1.0)  # S bonds to both aromatic atoms


def test_metal_bond_counts_for_sulfur(tmp_path):
    lig, rec = tmp_path / "lig.pdbqt", tmp_path / "rec.pdbqt"
    _pdbqt(rec, METAL_RECEPTOR)
    _pdbqt(lig, ["ROOT", (1, "OA", (0, 3.3, 0)), "ENDROOT", "TORSDOF 0"])
    assert xbsh.intermolecular(rec, lig)["S"] == 0  # receptor S has 3 bonds (2 A + Zn): not a σ-hole donor


def test_unknown_ad_type_raises(tmp_path):
    p = tmp_path / "x.pdbqt"
    _pdbqt(p, [(1, "Xx", (0, 0, 0))])
    with pytest.raises(ValueError):
        xbsh.read_pdbqt(p)
