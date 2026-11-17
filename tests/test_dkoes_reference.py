"""smina dkoes_scoring / dkoes_fast: the NumPy reference (src/vinaverse/reference/dkoes.py) equals the smina oracle's raw
terms and affinity; the core (--scoring dkoes_scoring / dkoes_fast, docs/engines/dkoes.md) equals both."""
import json
import re
import subprocess

import pytest

from vinaverse import ROOT
from vinaverse.reference import dkoes

FIXTURES = [ROOT / "tests/fixtures" / f for f in
            ("1iep", "scoring/3dy7", "scoring/1zoe", "scoring/2xu1", "scoring/1j91", "scoring/5s8i_s", "carb/2axm")]


def _box(d):
    b = json.loads((d / "box.json").read_text())
    return [f"--{k}_{a}={v}" for k in ("center", "size") for a, v in zip("xyz", b[k])]


def _smina_intra(d, function):
    out = subprocess.run([str(ROOT / "build/smina/bin/smina"), "-r", str(d / "receptor.pdbqt"), "-l",
                          str(d / "ligand.pdbqt"), "--scoring", function, "--score_only"],
                         check=True, capture_output=True, text=True).stdout
    return float(re.search(r"Intramolecular energy:\s+(\S+)", out).group(1))


def _core(d, function, *extra):
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(d / "receptor.pdbqt"), "--ligand",
                          str(d / "ligand.pdbqt"), *_box(d), "--scoring", function, "--score_only", *extra],
                         check=True, capture_output=True, text=True).stdout
    get = lambda label: float(re.search(label + r"\s*:\s*(\S+)", out).group(1))
    return {"affinity": get("Estimated Free Energy of Binding"), "inter": get(r"\(1\) Final Intermolecular Energy"),
            "intra": get(r"\(2\) Final Total Internal Energy")}


def _smina(d, function):
    out = subprocess.run([str(ROOT / "build/smina/bin/smina"), "-r", str(d / "receptor.pdbqt"), "-l",
                          str(d / "ligand.pdbqt"), "--scoring", function, "--score_only"],
                         check=True, capture_output=True, text=True).stdout
    raw = [float(x) for x in re.search(r"^##\s+(.*)$", out.split("before weighting:")[1], re.M).group(1).split()]
    return float(re.search(r"Affinity:\s+(\S+)", out).group(1)), raw


@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
def test_reference_equals_smina_dkoes_scoring(d):
    affinity, (vdw, hbond, desolvation, tors_sqr, constant) = _smina(d, "dkoes_scoring")
    ref = dkoes.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt")
    assert ref == pytest.approx({"vdw": vdw, "hbond": hbond, "desolvation": desolvation}, abs=1e-3)
    num_tors = (tors_sqr * 50) ** 0.5  # smina's raw num_tors_sqr is N² / 50 (N: its torsion count, rotatable H fixed)
    assert dkoes.affinity(ref, num_tors) == pytest.approx(affinity, abs=1e-3) and constant == 1


@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
def test_reference_equals_smina_dkoes_fast(d):
    affinity, (vdw, hbond, tors_sqr, _) = _smina(d, "dkoes_fast")
    ref = dkoes.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt")
    assert (ref["vdw"], ref["hbond"]) == pytest.approx((vdw, hbond), abs=1e-3)
    # 0.005: 2axm's terms nearly cancel (-7.46 + 6.82), and smina's affinity is 0.0018 off the weighted sum of its
    # own printed terms (likely its float accumulation; unconfirmed); the raw terms above match to 1e-3
    assert dkoes.affinity(ref, (tors_sqr * 50) ** 0.5, "dkoes_fast") == pytest.approx(affinity, abs=0.005)


# Core vs the exact reference and smina, |ΔE| <= 0.01 (CONTRIBUTING.md §5); worst 2026-11-01: inter 0.0037 (1iep),
# affinity 0.0038 (1iep), both dkoes_scoring. The core's intramolecular energy (ligand pairs, desolvation included,
# precalculate_byatom) against smina's.
@pytest.mark.oracle
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
@pytest.mark.parametrize("function", ["dkoes_scoring", "dkoes_fast"])
def test_core_equals_reference_and_smina(d, function):
    core = _core(d, function)
    ref = dkoes.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt")
    w = dkoes.WEIGHTS[function]
    assert core["inter"] == pytest.approx(sum(w[k] * ref[k] for k in ref if k in w), abs=0.01)
    assert core["affinity"] == pytest.approx(_smina(d, function)[0], abs=0.01)
    assert core["intra"] == pytest.approx(_smina_intra(d, function), abs=0.01)


# Desolvation gradient (maps for search, explicit atoms for refinement/scoring) vs central differences; coordinates
# whose ±1e-5 Å step crosses the 8 Å cutoff or a map cell face are skipped and counted (2026-11-01: at most 3, i.e.
# one atom). Map energy vs explicit atoms: ≤ 0.02 kcal/mol after weighting (worst 2axm, 0.37 raw x 0.0489).
@pytest.mark.parametrize("d", FIXTURES, ids=lambda p: p.name)
def test_core_desolvation_gradient_and_maps(d):
    b = json.loads((d / "box.json").read_text())
    out = subprocess.run([str(ROOT / "build/core/bin/test_dkoes"), str(d / "receptor.pdbqt"), str(d / "ligand.pdbqt"),
                          *map(str, b["center"] + b["size"])], check=True, capture_output=True, text=True).stdout.split()
    err_maps, err_exact, skip_maps, skip_exact, e_maps, e_exact, rejected = map(float, out)
    assert rejected == 1
    assert err_maps < 1e-6 and err_exact < 1e-6 and skip_maps <= 3 and skip_exact <= 3
    assert dkoes.WEIGHTS["dkoes_scoring"]["desolvation"] * abs(e_maps - e_exact) <= 0.02
    assert e_exact == pytest.approx(dkoes.intermolecular(d / "receptor.pdbqt", d / "ligand.pdbqt")["desolvation"], abs=1e-3)


def test_core_dkoes_scoring_refuses_to_write_incomplete_maps(tmp_path):
    # the desolvation maps are not in Vina's .map files
    d = FIXTURES[0]
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(d / "receptor.pdbqt"), "--ligand",
                          str(d / "ligand.pdbqt"), *_box(d), "--scoring", "dkoes_scoring", "--score_only",
                          "--force_even_voxels", "--write_maps", str(tmp_path / "m")], capture_output=True, text=True)
    assert out.returncode != 0 and "desolvation" in out.stderr and not list(tmp_path.iterdir())
