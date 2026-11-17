"""Vinardo, two upstream variants (src/vinaverse/reference/vinardo.py): NumPy reference vs smina / Vina 1.2.7 oracles
and vs core (`--scoring vinardo` = Vina 1.2.7, `--scoring vinardo_smina` = smina's)."""
import json
import re
import subprocess

import pytest

from vinaverse import ROOT
from vinaverse.reference import vinardo

# score-only fixtures: ligand pose inside the box (5s8i's ligand is a docking start pose, outside it)
FIXTURES = [ROOT / "tests/fixtures" / f for f in
            ("1iep", "scoring/3dy7", "scoring/1zoe", "scoring/2xu1", "scoring/1j91", "scoring/5s8i_s", "carb/2axm")]


def _box(d):
    b = json.loads((d / "box.json").read_text())
    return [f"--{k}_{a}={v}" for k in ("center", "size") for a, v in zip("xyz", b[k])]


def _smina(d):
    out = subprocess.run([str(ROOT / "build/smina/bin/smina"), "-r", str(d / "receptor.pdbqt"), "-l",
                          str(d / "ligand.pdbqt"), "--scoring", "vinardo", "--score_only"],
                         check=True, capture_output=True, text=True).stdout
    raw = [float(x) for x in re.search(r"^##\s+(.*)$", out.split("before weighting:")[1], re.M).group(1).split()]
    return float(re.search(r"Affinity:\s+(\S+)", out).group(1)), dict(zip(vinardo.WEIGHTS, raw[:4]))


def _core(d, scoring):
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(d / "receptor.pdbqt"), "--ligand",
                          str(d / "ligand.pdbqt"), *_box(d), "--scoring", scoring, "--score_only"],
                         check=True, capture_output=True, text=True).stdout
    get = lambda label: float(re.search(label + r"\s*:\s*(\S+)", out).group(1))
    return get("Estimated Free Energy of Binding"), get(r"\(1\) Final Intermolecular Energy")


@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
def test_reference_smina_variant_equals_smina_terms(d):
    _, raw = _smina(d)
    ref = vinardo.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt", "smina")
    assert ref == pytest.approx(raw, abs=1e-3)


# Core vs the exact reference: |ΔE_inter| <= 0.01 (CONTRIBUTING.md §5). Both core variants, both upstream definitions.
# Core keeps Vina 1.2.7's tabulated pair potentials (32 samples/Å), up to ~0.007 off exact on these fixtures.
@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
@pytest.mark.parametrize("scoring,variant", [("vinardo", "vina127"), ("vinardo_smina", "smina")])
def test_core_vinardo_intermolecular_equals_reference(d, scoring, variant):
    ref = vinardo.weighted(vinardo.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt", variant))
    assert _core(d, scoring)[1] == pytest.approx(ref, abs=0.01)


# The whole affinity, N_rot division included (smina counts torsions with rotatable hydrogens fixed: 3dy7 has 5,
# Vina 1.1.2's count 5.5). Tolerance 0.015: the 0.01 above plus the N_rot division of that tabulation error
# (worst fixture 2xu1, 0.0115; 2026-10-27).
@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
def test_core_vinardo_smina_affinity_equals_smina(d):
    assert _core(d, "vinardo_smina")[0] == pytest.approx(_smina(d)[0], abs=0.015)


def _atoms(path, rows, branch=None):
    """rows: (AD type, x); a BRANCH from atom 1 to atom 2 around rows[1:] when branch is set."""
    line = "ATOM  {:5d}  C   UNL     1    {:8.3f}   0.000   0.000  0.00  0.00    +0.000 {}\n"
    atoms = [line.format(i + 1, x, t) for i, (t, x) in enumerate(rows)]
    text = "ROOT\n" + atoms[0] + "ENDROOT\nBRANCH   1   2\n" + "".join(atoms[1:]) + "ENDBRANCH   1   2\n" \
        if branch else "".join(atoms)
    path.write_text(text + ("TORSDOF 1\n" if branch else ""))
    return path


# Review 2026-10-27: no receptor atom within reach gives zero terms, not a crash
def test_far_receptor_gives_zero_terms(tmp_path):
    rec = _atoms(tmp_path / "r.pdbqt", [("C", 100.0)])
    lig = _atoms(tmp_path / "l.pdbqt", [("C", 0.0)])
    assert vinardo.intermolecular(rec, lig) == {"gauss": 0.0, "repulsion": 0.0, "hydrophobic": 0.0, "hbond": 0.0}


# ... and the torsion tree is honoured: root C1 (off the 2-3 rotation axis) and the branch's OA 1.4 Å away move
# relative to each other, so they are not bonded and C1 stays hydrophobic (a rigid reading bonds them, C_P)
def test_ligand_bonds_follow_the_torsion_tree(tmp_path):
    line = "ATOM  {:5d}  C   UNL     1    {:8.3f}{:8.3f}   0.000  0.00  0.00    +0.000 {}\n"
    atom = lambda n, x, y, t: line.format(n, x, y, t)
    lig = tmp_path / "l.pdbqt"
    lig.write_text("ROOT\n" + atom(1, 0, 0, "C") + atom(2, 1.5, 0, "C") + "ENDROOT\nBRANCH   2   3\n"
                   + atom(3, 1.5, 1.5, "C") + atom(4, 0.3, 1.2, "OA") + "ENDBRANCH   2   3\nTORSDOF 1\n")
    xyz, ad, frag, axes = vinardo.read_pdbqt(lig, topology=True)
    assert vinardo.xs_types(xyz, ad, frag, axes)[0][1] is True
    assert vinardo.xs_types(xyz, ad)[0][1] is False


def test_si_and_dummy_types(tmp_path):
    rec = _atoms(tmp_path / "r.pdbqt", [("C", 4.0)])
    lig = _atoms(tmp_path / "l.pdbqt", [("Si", 0.0), ("G0", 1.0), ("W", 2.0)])
    terms = vinardo.intermolecular(rec, lig)  # only Si scores: d = 4 - 2.2 - 2.0
    assert terms["gauss"] == pytest.approx(__import__("math").exp(-((4 - 4.2) / 0.8) ** 2))
