"""GlycoTorch-Vina CHI energy: NumPy reference (src/vinaverse/reference/glycotorch.py) and core (--scoring glycotorch)
vs the oracle's eval_chi on 2axm (crystal pose + 7 docked poses, tests/fixtures/carb/2axm/glycotorch/chi_oracle.json) and on
synthetic variants covering the other six linkage types (tests/fixtures/carb/glycotorch_types/)."""
import json
import re
import subprocess

import pytest

from vinaverse import ROOT
from vinaverse.reference import glycotorch

FIX = ROOT / "tests/fixtures/carb/2axm"
ORACLE = json.loads((FIX / "glycotorch/chi_oracle.json").read_text())["chi"]
POSES = {name: (FIX / name if name == "ligand.pdbqt" else FIX / "glycotorch" / name) for name in ORACLE}
# synthetic 2axm variants for the six linkage types the crystal ligand lacks (glycotorch_types/make.py)
TYPES_DIR = ROOT / "tests/fixtures/carb/glycotorch_types"
TYPES_ORACLE = json.loads((TYPES_DIR / "chi_oracle.json").read_text())


def test_reference_perceives_the_2axm_linkages():
    got = glycotorch.perceive(FIX / "ligand.pdbqt")
    assert [t for t, _ in got] == ["L_a1_e4_D", "4c1_a1_a4_4c1"] * 2 + ["L_a1_e4_D"]
    assert got[0][1] == (5, 0, 18, 22, 21)  # O5, C1 of IDS 1; O4, C4, C3 of SGN 2 (file order)


def _rewrite(tmp_path, order=None, scale=1.0):
    """2axm ligand with ATOM lines reordered (BRANCH serials remapped; serial = file position) and/or scaled about
    its centroid (so the coordinates still fit PDBQT's 8.3 columns)."""
    lines = (FIX / "ligand.pdbqt").read_text().splitlines()
    atoms = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    centre = [sum(float(a[c:c + 8]) for a in atoms) / len(atoms) for c in (30, 38, 46)]
    order = order or list(range(len(atoms)))
    new_pos = {old: new for new, old in enumerate(order)}
    out, it = [], iter(order)
    for l in lines:
        if l.startswith(("ATOM  ", "HETATM")):
            a = atoms[next(it)]
            xyz = "".join(f"{m + (float(a[c:c + 8]) - m) * scale:8.3f}" for c, m in zip((30, 38, 46), centre))
            l = a[:30] + xyz + a[54:]
        elif l.startswith("BRANCH"):
            b1, b2 = (new_pos[int(x) - 1] + 1 for x in l.split()[1:3])
            l = f"BRANCH {b1:3d} {b2:3d}"
        out.append(l)
    path = tmp_path / "ligand.pdbqt"
    path.write_text("\n".join(out) + "\n")
    return path


def test_reference_keeps_an_acceptor_carbon_at_file_index_zero(tmp_path):
    # upstream sets the linkage position whenever it finds Cx, also at index 0
    n = sum(l.startswith(("ATOM  ", "HETATM")) for l in (FIX / "ligand.pdbqt").read_text().splitlines())
    got = glycotorch.perceive(_rewrite(tmp_path, order=[22] + [i for i in range(n) if i != 22]))
    assert [t for t, _ in got] == ["L_a1_e4_D", "4c1_a1_a4_4c1"] * 2 + ["L_a1_e4_D"]
    assert got[0][1] == (6, 1, 19, 0, 22)


def test_reference_cx_minus_1_needs_a_carbon_within_100_angstrom(tmp_path):
    # upstream starts the nearest-carbon search at distance 100 and keeps Cx-1 = 0 when nothing is closer
    got = glycotorch.perceive(_rewrite(tmp_path, scale=70.0))  # nearest candidate 1.51 Å -> 106 Å
    assert [t for t, _ in got] == ["L_a1_e4_D", "4c1_a1_a4_4c1"] * 2 + ["L_a1_e4_D"]
    assert got[0][1] == (5, 0, 18, 22, 0)


@pytest.mark.parametrize("name", sorted(ORACLE))
def test_reference_chi_equals_oracle(name):
    assert glycotorch.chi(POSES[name])[0] == pytest.approx(ORACLE[name], abs=1e-6)


def test_fixtures_cover_every_linkage_type():
    first = {glycotorch.perceive(TYPES_DIR / n)[0][0] for n in TYPES_ORACLE["chi"]}
    assert first | {t for t, _ in glycotorch.perceive(FIX / "ligand.pdbqt")} == set(glycotorch.TYPES)


@pytest.mark.parametrize("name", sorted(TYPES_ORACLE["chi"]))
def test_reference_equals_oracle_on_every_linkage_type(name):
    applied = [l for l in TYPES_ORACLE["linkages"][name] if l.startswith("applied")]
    assert len(glycotorch.perceive(TYPES_DIR / name)) == len(applied)
    for key, (coeff, cutoff) in TYPES_ORACLE["options"].items():
        assert glycotorch.chi(TYPES_DIR / name, coeff, cutoff)[0] == pytest.approx(TYPES_ORACLE["chi"][name][key], abs=1e-6)


def test_core_parameter_table_equals_upstream():
    header = (ROOT / "core/src/lib/glycotorch_params.h").read_text()
    rows = [[float(x) for x in r.split(",")] for r in re.findall(r"\{(-?\d[^{}]*)\}", header)]
    want = [p for name in glycotorch.TYPES for p in glycotorch.params()[name]]
    assert rows == want


def _core_chi(ligand, coeff=1.0, cutoff=0.0):
    box = json.loads((FIX / "box.json").read_text())
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(FIX / "receptor.pdbqt"), "--ligand",
                          str(ligand), *[f"--{k}_{a}={v}" for k in ("center", "size") for a, v in zip("xyz", box[k])],
                          "--scoring", "glycotorch", "--score_only", f"--chi_coeff={coeff}", f"--chi_cutoff={cutoff}"], check=True, capture_output=True, text=True).stdout
    return float(re.search(r"CHI energy \(not in the affinity\): (\S+)", out).group(1))


@pytest.mark.oracle
@pytest.mark.parametrize("name", sorted(ORACLE))
def test_core_chi_equals_oracle(name):
    assert _core_chi(POSES[name]) == pytest.approx(ORACLE[name], abs=1e-5)


@pytest.mark.oracle
@pytest.mark.parametrize("name", sorted(TYPES_ORACLE["chi"]))
def test_core_chi_equals_oracle_on_every_linkage_type(name):
    for key, (coeff, cutoff) in TYPES_ORACLE["options"].items():
        assert _core_chi(TYPES_DIR / name, coeff, cutoff) == pytest.approx(TYPES_ORACLE["chi"][name][key], abs=1e-5)
