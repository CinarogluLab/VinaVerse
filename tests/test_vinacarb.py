"""Vina-Carb CHI energy: NumPy reference (src/vinaverse/reference/vinacarb.py) vs the instrumented oracle on 2axm and
synthetic variants covering every eval_chi branch (tests/fixtures/carb/vinacarb_types/chi_oracle.json), and the
reference's BFMP ring classifier vs the oracle's on 402 ring geometries (bfmp_oracle.json); the core
(--scoring vina_carb) vs the same. docs/engines/vina_carb.md."""
import json
import re
import subprocess

import numpy as np
import pytest

from vinaverse import ROOT
from vinaverse.reference import vinacarb

T = ROOT / "tests/fixtures/carb/vinacarb_types"
ORACLE = json.loads((T / "chi_oracle.json").read_text())
FIELDS = ("anomer", "ae", "link", "6ae", "ring1", "ring2")  # oracle glyco_info indices 5, 6, 7, 8, 10, 11


def _path(name):
    return ROOT / "tests/fixtures/carb/2axm/ligand.pdbqt" if name == "2axm_ligand.pdbqt" else T / name


@pytest.mark.parametrize("name", sorted(ORACLE["chi"]))
def test_reference_perception_equals_oracle(name):
    got = [[L[k] for k in FIELDS] for L in vinacarb.perceive(_path(name))]
    assert got == [[l[5], l[6], l[7], l[8], l[10], l[11]] for l in ORACLE["linkages"][name]]


@pytest.mark.parametrize("name", sorted(ORACLE["chi"]))
def test_reference_chi_equals_oracle(name):
    for key, (coeff, cutoff) in ORACLE["options"].items():
        assert vinacarb.chi(_path(name), coeff, cutoff) == pytest.approx(ORACLE["chi"][name][key], abs=1e-6)


def test_fixtures_cover_every_eval_chi_branch():
    seen = set()
    for name, links in ORACLE["linkages"].items():
        for l in links:
            anomer, ae, link, six, r1, r2 = l[5], l[6], l[7], l[8], l[10], l[11]
            if r1:
                seen.add(("phi", "alpha" if anomer == 0 else "beta", r1))
            if r2 and link in (2, 3, 4):
                seen.add(("psi", link, ae, r2))
            if r2 and link == 6:
                seen.add(("psi6", six))
    want = {("phi", a, r) for a in ("alpha", "beta") for r in (1, 2)} \
        | {("psi", k, ae, r) for k in (2, 3, 4) for ae in (0, 1) for r in (1, 2)} | {("psi6", s) for s in (0, 1, -1)}
    assert want <= seen


def test_phi_beta_offset_is_the_live_one():
    # upstream's phi_beta declares a commented-out Off before the live one (-2.1283)
    assert vinacarb.params()["phi_beta"]["Off"] == -2.1283


def test_reference_bfmp_equals_oracle():
    cases = json.loads((T / "bfmp_oracle.json").read_text())["cases"]
    got = [vinacarb.bfmp([np.array(x) for x in c["ring"]]) for c in cases]
    assert got == [c["oracle"] for c in cases]
    assert {0, 1, 2} <= set(got)


def test_core_parameter_table_equals_upstream():
    header = (ROOT / "core/src/lib/vinacarb_params.h").read_text()
    for name, p in vinacarb.params().items():
        row = re.search(r'\{"%s", (\d+), \{(.*)\}, (\S+)\},' % name, header)
        terms = sorted({k[:-1] for k in p if k.endswith("H")})
        assert int(row.group(1)) == len(terms) and float(row.group(3)) == p.get("Off", 0.0)
        got = [float(x) for x in re.findall(r"-?\d[\d.e+-]*", row.group(2))]
        assert got == [p[t + k] for t in terms for k in "HcW"]


# --autobox: some synthetic ligands reach outside the 2axm box (Vina 1.2.7 refuses to score those); CHI ignores the box
@pytest.mark.parametrize("name", sorted(ORACLE["chi"]))
def test_core_chi_equals_oracle(name):
    for key, (coeff, cutoff) in ORACLE["options"].items():
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(ROOT / "tests/fixtures/carb/2axm/receptor.pdbqt"),
                              "--ligand", str(_path(name)), "--autobox", "--scoring", "vina_carb", "--score_only",
                              f"--chi_coeff={coeff}", f"--chi_cutoff={cutoff}"], check=True, capture_output=True, text=True).stdout
        got = float(re.search(r"CHI energy \(not in the affinity\): (\S+)", out).group(1))
        assert got == pytest.approx(ORACLE["chi"][name][key], abs=1e-5)


def test_core_bfmp_equals_oracle():
    cases = json.loads((T / "bfmp_oracle.json").read_text())["cases"]
    rings = "\n".join(" ".join(str(v) for xyz in c["ring"] for v in xyz) for c in cases)
    out = subprocess.run([str(ROOT / "build/core/bin/test_vinacarb")], input=rings, check=True, capture_output=True, text=True).stdout
    assert [int(x) for x in out.split()] == [c["oracle"] for c in cases]


@pytest.mark.parametrize("scoring", ["vina_carb", "glycotorch"])
def test_core_warns_when_branch_serials_are_not_file_positions(scoring):
    # upstream reads BRANCH serials as file positions; kept, but warned about. 2axm's
    # serials skip 9 numbers (its affected branches are intra-residue, which perception ignores); 1iep's don't.
    def warned(d):
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(d / "receptor.pdbqt"), "--ligand",
                              str(d / "ligand.pdbqt"), "--autobox", "--scoring", scoring, "--score_only"],
                             check=True, capture_output=True, text=True)
        return "atom serials differ from their file positions" in out.stderr
    assert warned(ROOT / "tests/fixtures/carb/2axm") and not warned(ROOT / "tests/fixtures/1iep")
