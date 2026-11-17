"""Phase 0 gate: each oracle reproduces its own output across two runs (seed 42, cpu=1)."""
import importlib
import json

import pytest

from vinaverse import ROOT

FIXTURES = sorted(p for p in (ROOT / "tests/fixtures").iterdir() if (p / "ligand.pdbqt").is_file())

# (oracle module, kwargs). Budgets are small: reproducibility doesn't depend on them.
CASES = [
    ("vina_aco", {"variant": "acor"}),
    ("vina_aco", {"variant": "mmas"}),
    ("autodock_vina", {"scoring": "vina", "exhaustiveness": 2}),
    ("autodock_vina", {"scoring": "vinardo", "exhaustiveness": 2}),
    ("idock", {"tasks": 64}),
    *[("smina", {"scoring": sf, "exhaustiveness": 2}) for sf in ("vina", "vinardo", "dkoes_scoring", "dkoes_fast")],
    *[(name, {"exhaustiveness": 2}) for name in
      ("vina_xb", "vinaSH", "gwovina", "rdpsovina", "mpsovina", "empsovina", "mvina", "qvina", "qvina_w", "psovina", "psovina2ls", "fwavina", "autodock_koto", "GlycoTorchVina", "vina_carb")],
    # FireflyVina2LS aborts (model.cpp:804, NaN RMSD of never-evaluated cluster poses) at exhaustiveness 2 on 1iep
    ("fireflyvina2ls", {"exhaustiveness": 8}),
]


@pytest.mark.oracle
@pytest.mark.parametrize("oracle,kwargs", CASES, ids=lambda c: c if isinstance(c, str) else "-".join(map(str, c.values())))
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
def test_reproducible(fixture, oracle, kwargs, monkeypatch):
    dock = importlib.import_module(f"vinaverse.oracles.{oracle}").dock
    box = json.loads((fixture / "box.json").read_text())
    args = (fixture / "receptor.pdbqt", fixture / "ligand.pdbqt", box["center"], box["size"])
    a = dock(*args, seed=42, **kwargs)
    # second run with glibc filling new heap memory: catches reads of uninitialised memory (PSO family, 2026-10-26)
    monkeypatch.setenv("MALLOC_PERTURB_", "170")
    b = dock(*args, seed=42, **kwargs)
    assert [p.pdbqt for p in a] == [p.pdbqt for p in b]


# Vina-Carb's CHI terms only act on carbohydrate linkages, absent from the fixtures above: also on 2axm (heparin)
@pytest.mark.oracle
def test_vina_carb_reproducible_on_a_carbohydrate(monkeypatch):
    test_reproducible(ROOT / "tests/fixtures/carb/2axm", "vina_carb", {"exhaustiveness": 2}, monkeypatch)


# Score-only per-term parity: XB/SH oracles vs the NumPy reference (CONTRIBUTING.md §5: |Δ| ≤ 0.01 per term).
# vinaSH is built with recipes/vinaSH/fix-xbsh-angle.patch; upstream rounds θ to 0.1° (≤ 0.002 on these fixtures).
XBSH_LABELS = {"Halogen (Cl)": "Cl", "Halogen (Br)": "Br", "Halogen (I)": "I", "Sulfur": "S"}
SCORING = sorted((ROOT / "tests/fixtures/scoring").iterdir())


@pytest.mark.oracle
@pytest.mark.parametrize("oracle,exe", [("vina_xb", "vinaXB"), ("vinaSH", "vinaSH")])
@pytest.mark.parametrize("fixture", SCORING, ids=lambda p: p.name)
def test_xbsh_terms_match_reference(fixture, oracle, exe):
    from vinaverse.oracles._vina_cli import score_only_terms
    from vinaverse.reference import xbsh
    box = json.loads((fixture / "box.json").read_text())
    got = score_only_terms(oracle, exe, fixture / "receptor.pdbqt", fixture / "ligand.pdbqt", box["center"], box["size"])
    ref = xbsh.intermolecular(fixture / "receptor.pdbqt", fixture / "ligand.pdbqt")
    for label, key in XBSH_LABELS.items():
        if label in got:  # vinaXB has no sulfur term
            assert got[label] == pytest.approx(ref[key], abs=0.01), f"{label}: oracle {got[label]} vs reference {ref[key]}"
