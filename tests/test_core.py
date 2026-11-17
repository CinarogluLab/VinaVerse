"""Parity: the unified engine reproduces the oracles it was built from (same seed, cpu=1)."""
import json
import os

import pytest

from vinaverse import ROOT, core
from vinaverse.oracles import autodock_vina, vina_aco

FIXTURES = sorted(p for p in (ROOT / "tests/fixtures").iterdir() if (p / "ligand.pdbqt").is_file())


def _args(fixture):
    box = json.loads((fixture / "box.json").read_text())
    return fixture / "receptor.pdbqt", fixture / "ligand.pdbqt", box["center"], box["size"]


@pytest.mark.parity
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
@pytest.mark.parametrize("variant", ["acor", "mmas"])
def test_aco_equals_vina_aco_oracle(fixture, variant):
    ref = vina_aco.dock(*_args(fixture), seed=42, variant=variant)
    got = core.dock(*_args(fixture), seed=42, search="aco", exhaustiveness=1,
                    args=["--aco_variant", variant, "--aco_preset", "balanced"])
    assert [p.pdbqt for p in got] == [p.pdbqt for p in ref]


@pytest.mark.parity
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
@pytest.mark.parametrize("scoring", ["vina", "vinardo"])
def test_mc_equals_autodock_vina_oracle(fixture, scoring):
    ref = autodock_vina.dock(*_args(fixture), seed=42, scoring=scoring, exhaustiveness=2)
    got = core.dock(*_args(fixture), seed=42, search="mc", scoring=scoring, exhaustiveness=2)
    assert [p.pdbqt for p in got] == [p.pdbqt for p in ref]


# Provisional search parity on fixtures (the real gate is benchmark success rate, CONTRIBUTING.md §5).
# Ported 1.1.2-based searches can't match their oracle bitwise: the 1.2.7 post-search refinement differs
# (gwo on 5s8i: same basin, top poses 0.13 Å apart, ΔE ≈ 0.06 kcal/mol). The median best energy over 5 seeds
# must agree within 0.15 kcal/mol (statistic per fixture below); the median on 1iep, because some oracles have heavy tails (PSOVina2LS reads an
# uninitialised personal-best position: 1iep seed 2 gives -12.28 against ~-13.25 otherwise; 2026-10-26).
SEARCH_PORTS = [("gwo", "gwovina"), ("qvina2", "qvina"), ("qvinaw", "qvina_w"), ("pso", "psovina"), ("pso2ls", "psovina2ls"),
                ("rdpso", "rdpsovina"), ("mpso", "mpsovina"), ("fwa", "fwavina"), ("koto", "autodock_koto"),
                ("empso", "empsovina")]
# empso on 1iep stops early (struggle 30) and is bimodal: 10-seed means -11.37 (oracle) / -11.77 (core), "good" runs
# 2/10 vs 3/10 — indistinguishable, but beyond a 0.15 tolerance at affordable seed counts (2026-10-26).
SKIP = {("empso", "1iep")}


@pytest.mark.parity
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
@pytest.mark.parametrize("search,oracle", SEARCH_PORTS)
def test_search_port_matches_oracle(fixture, search, oracle):
    import importlib, statistics
    if (search, fixture.name) in SKIP:
        pytest.skip("too noisy at affordable seed counts, see SKIP")
    ref_dock = importlib.import_module(f"vinaverse.oracles.{oracle}").dock
    # 5s8i splits ~50/50 between two basins (-6.0 / -6.27) and docks in ~1 s: 15 seeds and the MEAN (a median
    # flips between basins: mpso 5-seed medians differed by 0.2, fwa 15-seed by 0.29, while the deep-basin rates
    # matched, 12/20 vs 15/20 and 17/30 vs 17/30). 1iep is slow and has heavy tails: 5 seeds and the MEDIAN.
    if fixture.name == "1iep":
        seeds, stat = range(1, 6), statistics.median
    else:
        seeds, stat = range(1, 16), statistics.mean
    ref = stat([ref_dock(*_args(fixture), seed=s, exhaustiveness=8)[0].energy for s in seeds])
    got = stat([core.dock(*_args(fixture), seed=s, search=search, exhaustiveness=8)[0].energy for s in seeds])
    assert abs(got - ref) <= 0.15, f"{search}: core {got:.3f} vs {oracle} oracle {ref:.3f} ({stat.__name__})"


def _idock_active_torsions(pdbqt):
    """idock ligand.cpp: a BRANCH frame is inactive if it is a leaf holding exactly one heavy atom (rotor Y)."""
    frames, stack, heavy, active = [], [], 0, 0  # heavy: heavy atoms read so far
    for line in pdbqt.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            heavy += line[77:79].strip() not in ("H", "HD")
        elif line.startswith("BRANCH"):
            frames.append(heavy)
            stack.append(len(frames) - 1)
        elif line.startswith("ENDBRANCH"):
            f = stack.pop()
            active += not (f == len(frames) - 1 and frames[f] + 1 == heavy)
    return active, len(frames)


IDOCK_LIGANDS = sorted(p.parent for p in (ROOT / "tests/fixtures").rglob("ligand.pdbqt") if (p.parent / "box.json").is_file())


@pytest.mark.parity
@pytest.mark.parametrize("fixture", IDOCK_LIGANDS, ids=lambda p: p.name)
def test_idock_active_torsions_match_idock_rule(fixture, tmp_path, monkeypatch):
    import subprocess
    monkeypatch.setenv("VINA_IDOCK_DEBUG", "1")
    err = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                          "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture), "--search", "idock",
                          "--exhaustiveness", "1", "--cpu", "1", "--seed", "1", "--out", str(tmp_path / "out.pdbqt")],
                         capture_output=True, text=True).stderr
    want = _idock_active_torsions((fixture / "ligand.pdbqt").read_text())
    assert f"idock: {want[0]} of {want[1]} torsions active" in err, err[-500:]


# Koto searches on explicit receptor atoms; with --no_refine the core used to leave that evaluator unbuilt
# (Astra review, 2026-10-26).
@pytest.mark.parity
def test_koto_runs_with_no_refine():
    poses = core.dock(*_args(ROOT / "tests/fixtures/5s8i"), seed=1, search="koto", exhaustiveness=1, args=["--no_refine"])
    assert poses and poses[0].energy < 0


# Koto (as upstream lshade.cpp) sizes its torsion vectors by TORSDOF; a TORSDOF above the real torsion count
# would index past them, so the core rejects the mismatch (Astra review, 2026-10-27).
@pytest.mark.parity
def test_koto_rejects_torsdof_mismatch(tmp_path):
    import subprocess
    fixture = ROOT / "tests/fixtures/5s8i"
    ligand = tmp_path / "ligand.pdbqt"
    ligand.write_text((fixture / "ligand.pdbqt").read_text().replace("TORSDOF 1", "TORSDOF 3"))
    r = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                        "--ligand", str(ligand), *_box_args(fixture), "--search", "koto", "--exhaustiveness", "1",
                        "--cpu", "1", "--seed", "1", "--out", str(tmp_path / "out.pdbqt")],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "TORSDOF" in r.stderr, r.stderr[-500:]


# QV2 / QVina-W keep 20 minima during the search whatever --num_modes asks (main.cpp: num_saved_mins = 20);
# a smaller output count must not change the search (Astra review, 2026-10-26).
@pytest.mark.parity
@pytest.mark.parametrize("search", ["qvina2", "qvinaw"])
def test_qvina_search_ignores_num_modes(search):
    fixture = ROOT / "tests/fixtures/5s8i"
    few = core.dock(*_args(fixture), seed=3, search=search, exhaustiveness=2, args=["--num_modes", "3"])
    many = core.dock(*_args(fixture), seed=3, search=search, exhaustiveness=2, args=["--num_modes", "20"])
    assert [p.pdbqt for p in few] == [p.pdbqt for p in many[:len(few)]]


# idock searches its own float re-implementation of Vina scoring (nearest grid corner at 0.15625 Å, +10 kcal/mol per
# atom outside the box), the core port searches the core's Vina scoring, so energies aren't comparable (idock prints
# inter + intra, unnormalised). Gate on the binding mode instead: with idock's default budget (2048 tasks) the two
# top poses agree within 2 Å heavy-atom RMSD on every seed. Plain RMSD in input atom order (stricter than
# symmetry-corrected). 1iep 5 seeds, 2026-10-26: both tops 0.3-1.2 Å from the crystal ligand.
def _heavy_xyz(pdbqt):
    import numpy as np
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in pdbqt.splitlines()
                     if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD")])


@pytest.mark.parity
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
def test_idock_search_matches_oracle_binding_mode(fixture):
    import numpy as np
    from vinaverse.oracles import idock
    for s in range(1, 6):
        ref = _heavy_xyz(idock.dock(*_args(fixture), seed=s)[0].pdbqt)
        got = _heavy_xyz(core.dock(*_args(fixture), seed=s, search="idock", exhaustiveness=2048)[0].pdbqt)
        rmsd = float(np.sqrt(((got - ref) ** 2).sum(1).mean()))
        assert rmsd <= 2.0, f"seed {s}: core and idock top poses {rmsd:.2f} Å apart"


# FireflyVina2LS: best energies spread widely on 1iep (20 seeds, 2026-10-26: sd 1.22 oracle / 1.30 core, so the
# standard error of a 20-seed mean difference is ~0.4); the tolerance there is 1.0 (~2.5 SE). 5s8i is tight
# (sd 0.06 / 0.08): 0.15 as the other ports; core sits ~0.07 higher (1.1.2 vs 1.2.7 refinement, as gwo).
# The oracle's known cluster-output abort is accepted by its adapter (src/vinaverse/oracles/fireflyvina2ls.py).
@pytest.mark.parity
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.name)
def test_firefly_matches_oracle(fixture):
    import statistics
    from vinaverse.oracles import fireflyvina2ls
    seeds = range(1, 21)
    ref = statistics.mean(fireflyvina2ls.dock(*_args(fixture), seed=s)[0].energy for s in seeds)
    got = statistics.mean(core.dock(*_args(fixture), seed=s, search="firefly", exhaustiveness=8)[0].energy for s in seeds)
    tol = 1.0 if fixture.name == "1iep" else 0.15
    assert abs(got - ref) <= tol, f"firefly: core {got:.3f} vs oracle {ref:.3f} (20-seed mean, tol {tol})"


# --scoring vina_xbsh (docs/engines/vina_xbsh.md)
SCORING = sorted((ROOT / "tests/fixtures/scoring").iterdir())


def _box_args(fixture):
    box = json.loads((fixture / "box.json").read_text())
    return [f"--{k}_{a}={v}" for k in ("center", "size") for a, v in zip("xyz", box[k])]


@pytest.mark.parity
@pytest.mark.parametrize("fixture", SCORING, ids=lambda p: p.name)
def test_xbsh_terms_match_reference(fixture):
    import re, subprocess
    from vinaverse.reference import xbsh
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                          "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture),
                          "--scoring", "vina_xbsh", "--score_only"], check=True, capture_output=True, text=True).stdout
    got = dict(re.findall(r"(Cl|Br|I|S) (-?[\d.]+)", out.split("XB/SH terms (before weighting):")[1]))
    ref = xbsh.intermolecular(fixture / "receptor.pdbqt", fixture / "ligand.pdbqt")
    for k in ("Cl", "Br", "I", "S"):
        assert float(got[k]) == pytest.approx(ref[k], abs=1e-3), f"{k}: core {got[k]} vs reference {ref[k]}"


# vinaverse: vina_xb (vinaXB's halogen terms alone) and vinaSH (the sulfur sigma-hole term alone) are the two
# halves of vina_xbsh. Splitting must not perturb the kept terms: each raw term is identical to vina_xbsh's, and
# the dropped kind contributes nothing.
@pytest.mark.parity
@pytest.mark.parametrize("fixture", SCORING, ids=lambda p: p.name)
def test_xb_and_sh_split_vina_xbsh(fixture):
    import re, subprocess

    def terms(scoring):
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                              "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture),
                              "--scoring", scoring, "--score_only"], check=True, capture_output=True, text=True).stdout
        raw = dict(re.findall(r"(Cl|Br|I|S) (-?[\d.]+)", out.split("XB/SH terms (before weighting):")[1]))
        energy = float(re.search(r"^Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", out, re.M).group(1))
        return raw, energy

    both, _ = terms("vina_xbsh")
    xb, e_xb = terms("vina_xb")
    sh, e_sh = terms("vinaSH")
    assert set(xb) == {"Cl", "Br", "I"} and set(sh) == {"S"}   # the dropped kind is not reported at all
    for k in ("Cl", "Br", "I"):
        assert float(xb[k]) == float(both[k]), f"{k}: vina_xb {xb[k]} vs vina_xbsh {both[k]}"
    assert float(sh["S"]) == float(both["S"])

    # with no donor of its kind, each variant is exactly plain Vina
    e_vina = float(re.search(r"^Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", subprocess.run(
        [str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
         "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture), "--scoring", "vina", "--score_only"],
        check=True, capture_output=True, text=True).stdout, re.M).group(1))
    if all(float(both[k]) == 0 for k in ("Cl", "Br", "I")):
        assert e_xb == e_vina
    if float(both["S"]) == 0:
        assert e_sh == e_vina


@pytest.mark.parity
@pytest.mark.parametrize("fixture", SCORING, ids=lambda p: p.name)
def test_xbsh_gradient(fixture):
    import subprocess
    box = json.loads((fixture / "box.json").read_text())
    out = subprocess.run([str(ROOT / "build/core/bin/test_xbsh"), str(fixture / "receptor.pdbqt"),
                          str(fixture / "ligand.pdbqt"), *map(str, box["center"] + box["size"])],
                         check=True, capture_output=True, text=True).stdout
    assert float(out.split()[-1]) < 1e-6  # kcal/mol/Å, analytic vs central difference (h = 1e-5 Å)


@pytest.mark.parity
def test_xbsh_is_vina_without_donors():
    fixture = ROOT / "tests/fixtures/1iep"  # imatinib: no halogen, no sulfur
    a = core.dock(*_args(fixture), seed=42, scoring="vina", exhaustiveness=2)
    b = core.dock(*_args(fixture), seed=42, scoring="vina_xbsh", exhaustiveness=2)
    assert [p.pdbqt for p in a] == [p.pdbqt for p in b]


@pytest.mark.parity
def test_xbsh_bond_across_branch_axis(tmp_path):
    # same molecule as tests/test_xbsh_reference.py::test_bond_across_branch_axis, scored with Vina's own bonds
    import subprocess
    from test_xbsh_reference import _pdbqt
    lig, rec = tmp_path / "lig.pdbqt", tmp_path / "rec.pdbqt"
    _pdbqt(lig, ["ROOT", (1, "A", (0, 0, 0)), "ENDROOT", "BRANCH   1   2",
                 (2, "C", (1.5, 0, 0)), (3, "S", (0, 1.7, 0)), (4, "A", (0, 3.4, 0)), "ENDBRANCH   1   2", "TORSDOF 1"])
    _pdbqt(rec, [(1, "OA", (0, 5.0, 0))])
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(rec), "--ligand", str(lig),
                          "--center_x=0", "--center_y=2", "--center_z=0", "--size_x=12", "--size_y=12", "--size_z=12",
                          "--scoring", "vina_xbsh", "--score_only"], check=True, capture_output=True, text=True).stdout
    assert "S 1.00000" in out


@pytest.mark.parity
@pytest.mark.parametrize("case", ["sibling", "metal"])
def test_xbsh_topology_cases_match_reference(tmp_path, case):
    import subprocess
    from test_xbsh_reference import METAL_RECEPTOR, SIBLING_BRANCHES, _pdbqt
    from vinaverse.reference import xbsh
    lig, rec = tmp_path / "lig.pdbqt", tmp_path / "rec.pdbqt"
    if case == "sibling":
        _pdbqt(lig, SIBLING_BRANCHES); _pdbqt(rec, [(1, "OA", (0, 5.0, 0))])
    else:
        _pdbqt(rec, METAL_RECEPTOR); _pdbqt(lig, ["ROOT", (1, "OA", (0, 3.3, 0)), "ENDROOT", "TORSDOF 0"])
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(rec), "--ligand", str(lig),
                          "--center_x=0", "--center_y=2", "--center_z=0", "--size_x=12", "--size_y=12", "--size_z=12",
                          "--scoring", "vina_xbsh", "--score_only"], check=True, capture_output=True, text=True).stdout
    core_s = float(out.split("XB/SH terms (before weighting):")[1].split(" S ")[1].split()[0])
    assert core_s == pytest.approx(xbsh.intermolecular(rec, lig)["S"], abs=1e-6)


def _score_only(exe, fixture, *extra):
    import re, subprocess
    out = subprocess.run([str(exe), "--receptor", str(fixture / "receptor.pdbqt"), "--ligand", str(fixture / "ligand.pdbqt"),
                          *_box_args(fixture), "--score_only", *extra], check=True, capture_output=True, text=True).stdout
    m = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", out) or re.search(r"Affinity:\s*(-?[\d.]+)", out)
    return float(m.group(1))


# 5s8i is excluded: its ligand is a randomised docking start partly outside the box (1.2.7 refuses to score it)
ALL_SCORED = [ROOT / "tests/fixtures/1iep"] + SCORING


@pytest.mark.parity
@pytest.mark.parametrize("fixture", ALL_SCORED, ids=lambda p: p.name)
def test_mvina_matches_oracle(fixture):
    # Vina 1.1.2 (mvina) vs 1.2.7 (core) differ by ~0.05% of the total even with plain Vina weights
    # (1iep: 0.006 kcal/mol); with mvina's larger weights that reaches 0.0105 on 1iep, hence max(0.01, 0.1%).
    ref = _score_only(ROOT / "build/mvina/bin/mvina", fixture)
    got = _score_only(ROOT / "build/core/bin/vv_core", fixture, "--scoring", "mvina")
    assert got == pytest.approx(ref, abs=max(0.01, 1e-3 * abs(ref)))


@pytest.mark.parity
def test_weight_rot_is_honoured():
    # upstream Vina 1.2.7 bound --weight_rot and --weight_vinardo_rot to one variable, so --weight_rot was ignored
    fixture = ROOT / "tests/fixtures/1iep"
    vv = ROOT / "build/core/bin/vv_core"
    assert _score_only(vz, fixture, "--weight_rot", "0.5") != _score_only(vz, fixture)


@pytest.mark.parity
def test_qvina2_prunes_local_searches():
    # QuickVina 2's point: same MC chain, fewer energy evaluations (1iep, exhaustiveness 8: 43 s → 26 s, as the oracle)
    import os, re, subprocess
    fixture = ROOT / "tests/fixtures/1iep"
    def evals(search):
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                              "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture), "--search", search,
                              "--exhaustiveness", "2", "--cpu", "1", "--seed", "42", "--out", os.devnull],
                             env={**os.environ, "VINA_EVAL_AUDIT": "1"}, check=True, capture_output=True, text=True)
        return int(re.search(r"EVAL AUDIT: eval_deriv calls during the search (\d+)", out.stderr).group(1))
    assert evals("qvina2") < 0.8 * evals("mc")


# firefly_fixed (experimental): FireflyVina2LS with its torsion branch reachable. Torsion picks (7 of 9 on 1iep)
# now evaluate the swarm (1iep seed 1, exhaustiveness 2: 1.41 M vs 0.55 M evaluations, 2026-10-26).
@pytest.mark.parity
def test_firefly_fixed_runs_torsion_moves():
    import os, re, subprocess
    fixture = ROOT / "tests/fixtures/1iep"
    def evals(search):
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(fixture / "receptor.pdbqt"),
                              "--ligand", str(fixture / "ligand.pdbqt"), *_box_args(fixture), "--search", search,
                              "--exhaustiveness", "2", "--cpu", "1", "--seed", "1", "--out", os.devnull],
                             env={**os.environ, "VINA_EVAL_AUDIT": "1"}, check=True, capture_output=True, text=True)
        return int(re.search(r"EVAL AUDIT: eval_deriv calls during the search (\d+)", out.stderr).group(1))
    assert evals("firefly_fixed") > 2 * evals("firefly")


# AD4 scoring: AutoGrid4 maps (vinaverse.ad4) for the charged 1iep receptor; core mc must equal Vina 1.2.7 bitwise,
# as for vina/vinardo (2026-10-27: equal on seeds 1, 2).
@pytest.mark.parity
def test_mc_ad4_equals_autodock_vina_oracle():
    fixture = ROOT / "tests/fixtures/1iep"
    ref = autodock_vina.dock(*_args(fixture), seed=42, scoring="ad4", exhaustiveness=2)
    got = core.dock(*_args(fixture), seed=42, search="mc", scoring="ad4", exhaustiveness=2)
    assert [p.pdbqt for p in got] == [p.pdbqt for p in ref]


# Every --search runs with every --scoring (searching on that scoring function, not rescoring). Mixed pairs other
# than search x vina are experimental (CONTRIBUTING.md Phase 3): this checks they run and give a finite top energy, not
# that they dock well. ad4 needs a charged receptor: 1iep; the others use the faster 5s8i.
# vinaverse: Lin_F9 (docs/engines/lin_f9.md). Oracle comparisons below validate the supported cases;
# published-parameter checks cover the two linear torsion terms and the metal-bond guard.
def _lin_f9_score(receptor, ligand, box_args):
    import re, subprocess
    out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--receptor", str(receptor), "--ligand", str(ligand),
                          *box_args, "--scoring", "lin_f9", "--score_only"], capture_output=True, text=True)
    return out


@pytest.mark.parity
def test_lin_f9_torsion_terms_match_the_published_form():
    """(3) Torsional Free Energy == 0.240385*N_tor + 0.02*N_tor*ln(N_tor+1), the two linear terms (Figure 3B)."""
    import math, re
    for fixture, n_tor in ((ROOT / "tests/fixtures/1iep", 7), (ROOT / "tests/fixtures/scoring/1j91", 0)):
        out = _lin_f9_score(fixture / "receptor.pdbqt", fixture / "ligand.pdbqt", _box_args(fixture))
        assert out.returncode == 0, out.stderr
        got = float(re.search(r"Torsional Free Energy\s*:\s*(-?[\d.]+)", out.stdout).group(1))
        want = 0.240385 * n_tor + 0.02 * n_tor * math.log(n_tor + 1)
        assert got == pytest.approx(want, abs=5e-4), f"{fixture.name}: {got} vs {want} for N_tor={n_tor}"


# Lin_F9 against its own oracle: the upstream prebuilt binary (recipes/lin_f9 fetches it; it ships no source).
# Discrepancies this caught, each a port fix rather than a tolerance change:
#   - cutoffs are per term (only the two new gauss terms use 12 A; the rest keep 8) — SI Figure S3 misread;
#   - the torsion count is Vina's num_tors (fractional), not smina's num_tors_fixed_h — 3dy7: 5.5 vs 5.0;
#   - AD "SA" counts as a hydrogen-bond acceptor, which stock Vina/smina does not — 1iep: 5.60301 vs 4.90047.
# Tolerance 0.015 is the dkoes port's established vv_core-vs-smina figure (Vina 1.2.7 tabulation); worst 0.003.
LIN_F9_ORACLE = ROOT / "build/lin_f9/bin/smina.static"


@pytest.mark.parity
@pytest.mark.parametrize("fixture", [ROOT / "tests/fixtures/1iep", ROOT / "tests/fixtures/5s8i",
                                     ROOT / "tests/fixtures/carb/2axm",
                                     *(f for f in SCORING if f.name != "3hs4")], ids=lambda p: p.name)
def test_lin_f9_matches_the_lin_f9_oracle(fixture):
    """Metal-free complexes only: 3hs4 has a Zn, and Lin_F9's global metal-radius change is not ported yet, so its
    total legitimately differs (its Mbond is pinned separately below)."""
    import re, subprocess
    if not LIN_F9_ORACLE.is_file():
        pytest.skip(f"{LIN_F9_ORACLE} missing: run `make oracle ENGINE=lin_f9`")
    out = subprocess.run([str(LIN_F9_ORACLE), "--score_only", "--scoring", "Lin_F9",
                          "-r", str(fixture / "receptor.pdbqt"), "-l", str(fixture / "ligand.pdbqt")],
                         check=True, capture_output=True, text=True).stdout
    oracle = float(re.search(r"Affinity:\s*(-?[\d.]+)", out).group(1))
    got = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--score_only", "--autobox", "--scoring", "lin_f9",
                          "--receptor", str(fixture / "receptor.pdbqt"), "--ligand", str(fixture / "ligand.pdbqt")],
                         check=True, capture_output=True, text=True).stdout
    core = float(re.search(r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", got).group(1))
    assert core == pytest.approx(oracle, abs=0.015), f"core {core} vs Lin_F9 oracle {oracle}"


@pytest.mark.parity
def test_lin_f9_sa_is_a_hydrogen_bond_acceptor(tmp_path):
    """1iep is the only fixture with receptor AD-SA atoms, and the only one where the fork's h-bond differs.
    Retyping its SA atoms to plain S must remove exactly that difference, in the oracle and in the port."""
    import re, subprocess
    if not LIN_F9_ORACLE.is_file():
        pytest.skip("Lin_F9 oracle missing: run `make oracle ENGINE=lin_f9`")
    fixture = ROOT / "tests/fixtures/1iep"
    retyped = tmp_path / "receptor_SA_to_S.pdbqt"
    retyped.write_text("\n".join(
        (l[:77] + "S " if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() == "SA" else l)
        for l in (fixture / "receptor.pdbqt").read_text().splitlines()) + "\n")

    def score(binary_args, receptor):
        out = subprocess.run(binary_args + ["-r" if "smina" in binary_args[0] else "--receptor", str(receptor),
                                            "-l" if "smina" in binary_args[0] else "--ligand",
                                            str(fixture / "ligand.pdbqt")],
                             check=True, capture_output=True, text=True).stdout
        m = re.search(r"Affinity:\s*(-?[\d.]+)|Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", out)
        return float(m.group(1) or m.group(2))

    oracle_args = [str(LIN_F9_ORACLE), "--score_only", "--scoring", "Lin_F9"]
    core_args = [str(ROOT / "build/core/bin/vv_core"), "--score_only", "--autobox", "--scoring", "lin_f9"]
    for args in (oracle_args, core_args):
        with_sa = score(args, fixture / "receptor.pdbqt")
        without = score(args, retyped)
        # the 13 SA atoms contribute 0.70254 raw * -0.170027 = -0.1195 kcal/mol
        assert with_sa - without == pytest.approx(-0.1195, abs=0.005), f"{args[0]}: {with_sa} vs {without}"


# Lin_F9's metal bond term (Mbond): E = -3.356 * step(d), d = r - (R_metal + R_polar), step 1 below g = -2.7,
# linear to 0 at b = -1.3. Radii are Lin_F9's own (SI Table S7), not Vina's 1.2 for every metal.
LIN_F9_METAL_RADIUS = {"ZN": ("Zn", 3.2), "CA": ("Ca", 3.3), "FE": ("Fe", 2.8), "MN": ("Mn", 3.4)}


def _linf9_step(d):
    if d <= -2.7:
        return 1.0
    return 0.0 if d >= -1.3 else (d + 1.3) / -1.4


def _receptor_with_metal(tmp_path, fixture, name, ad_type, distance):
    """1iep's receptor plus one metal at `distance` from the first ligand N/O. Returns (path, polar radius)."""
    lig = [l for l in (fixture / "ligand.pdbqt").read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    atom = next(l for l in lig if l[77:79].strip() in ("N", "NA", "OA", "O"))
    x, y, z = float(atom[30:38]), float(atom[38:46]), float(atom[46:54])
    radius = 1.8 if atom[77:79].strip().startswith("N") else 1.7   # Vina xs_radius
    line = ("HETATM 9999 " + f"{name:<4}" + " " + f"{name:<3}" + " Z 999    "
            + f"{x + distance:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +2.000 {ad_type}\n")
    path = tmp_path / f"receptor_{name}_{distance}.pdbqt"
    path.write_text((fixture / "receptor.pdbqt").read_text().rstrip("\n") + "\n" + line)
    return path, radius


@pytest.mark.parity
@pytest.mark.parametrize("metal", sorted(LIN_F9_METAL_RADIUS))
def test_lin_f9_metal_bond_matches_the_published_step_function(metal, tmp_path):
    import re, subprocess
    fixture = ROOT / "tests/fixtures/1iep"
    ad_type, r_metal = LIN_F9_METAL_RADIUS[metal]
    for distance in (2.0, 2.6, 3.0, 3.4, 4.5):
        rec, r_polar = _receptor_with_metal(tmp_path, fixture, metal, ad_type, distance)
        out = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--score_only", "--autobox", "--scoring",
                              "lin_f9", "--receptor", str(rec), "--ligand", str(fixture / "ligand.pdbqt")],
                             check=True, capture_output=True, text=True,
                             env={**os.environ, "VV_LINF9_METAL_UNVALIDATED": "1"}).stdout
        got = float(re.search(r"Mbond term \(before weighting\):\s*(-?[\d.]+)", out).group(1))
        want = _linf9_step(distance - (r_metal + r_polar))
        assert got == pytest.approx(want, abs=1e-5), f"{metal} at {distance} A: {got} vs {want}"


@pytest.mark.parity
def test_lin_f9_metal_bond_gradient(tmp_path):
    """Analytic vs central difference, away from the step function's two corners (where it is not differentiable)."""
    import json, subprocess
    fixture = ROOT / "tests/fixtures/1iep"
    box = json.loads((fixture / "box.json").read_text())
    for metal, (ad_type, r_metal) in sorted(LIN_F9_METAL_RADIUS.items()):
        _, r_polar = _receptor_with_metal(tmp_path, fixture, metal, ad_type, 3.0)
        # strictly inside the ramp, d in (-2.7, -1.3), away from both corners
        for offset in (-2.4, -2.0, -1.6):
            distance = round(r_metal + r_polar + offset, 3)
            rec, _ = _receptor_with_metal(tmp_path, fixture, metal, ad_type, distance)
            out = subprocess.run([str(ROOT / "build/core/bin/test_linf9"), str(rec), str(fixture / "ligand.pdbqt"),
                                  *map(str, box["center"] + box["size"])],
                                 check=True, capture_output=True, text=True,
                                 env={**os.environ, "VV_LINF9_METAL_UNVALIDATED": "1"}).stdout.split()
            raw, err = float(out[0]), float(out[1])
            assert raw > 0, f"{metal} at {distance} A should be inside the term's range"
            assert err < 1e-6, f"{metal} at {distance} A: gradient error {err}"


@pytest.mark.parity
def test_lin_f9_refuses_a_metalloprotein(tmp_path):
    """Lin_F9 rescales metal radii in every term and drops metals as h-bond donors; this port does neither yet, so
    a metal in range must be refused rather than scored with eight of nine terms wrong."""
    import subprocess
    fixture = ROOT / "tests/fixtures/1iep"
    rec, _ = _receptor_with_metal(tmp_path, fixture, "ZN", "Zn", 2.5)
    cmd = [str(ROOT / "build/core/bin/vv_core"), "--score_only", "--autobox", "--scoring", "lin_f9",
           "--receptor", str(rec), "--ligand", str(fixture / "ligand.pdbqt")]
    out = subprocess.run(cmd, capture_output=True, text=True)
    assert out.returncode != 0 and "metal" in out.stdout + out.stderr
    # the override exists so Mbond itself stays testable
    ok = subprocess.run(cmd, capture_output=True, text=True,
                        env={**os.environ, "VV_LINF9_METAL_UNVALIDATED": "1"})
    assert ok.returncode == 0


# 3hs4 (carbonic anhydrase II + acetazolamide + Zn) is the real metalloprotein fixture. The whole score does NOT
# match the oracle yet (metal radii), but Mbond does, and that is what this pins.
@pytest.mark.parity
def test_lin_f9_mbond_matches_the_oracle_on_a_real_metalloprotein():
    import re, subprocess
    fixture = ROOT / "tests/fixtures/scoring/3hs4"
    if not LIN_F9_ORACLE.is_file():
        pytest.skip("Lin_F9 oracle missing: run `make oracle ENGINE=lin_f9`")
    out = subprocess.run([str(LIN_F9_ORACLE), "--score_only", "--scoring", "Lin_F9",
                          "-r", str(fixture / "receptor.pdbqt"), "-l", str(fixture / "ligand.pdbqt")],
                         check=True, capture_output=True, text=True).stdout
    oracle_mbond = float(out.split("Term values, before weighting:")[1].split("\n")[1].split()[7])  # [0] is "##"
    got = subprocess.run([str(ROOT / "build/core/bin/vv_core"), "--score_only", "--autobox", "--scoring", "lin_f9",
                          "--receptor", str(fixture / "receptor.pdbqt"), "--ligand", str(fixture / "ligand.pdbqt")],
                         check=True, capture_output=True, text=True,
                         env={**os.environ, "VV_LINF9_METAL_UNVALIDATED": "1"}).stdout
    core_mbond = float(re.search(r"Mbond term \(before weighting\):\s*(-?[\d.]+)", got).group(1))
    # includes the thiadiazole S the paper's "N and O" wording omits
    assert core_mbond == pytest.approx(oracle_mbond, abs=1e-4), f"{core_mbond} vs oracle {oracle_mbond}"


SEARCHES = ["mc", "aco", "qvina2", "qvinaw", "gwo", "pso", "pso2ls", "rdpso", "mpso", "fwa", "koto", "empso",
            "idock", "firefly", "firefly_fixed"]


@pytest.mark.parity
@pytest.mark.parametrize("scoring", ["vina", "vinardo", "vinardo_smina", "mvina", "vina_xbsh", "vina_xb", "vinaSH",
                                     "glycotorch", "ad4", "dkoes_scoring", "dkoes_fast", "vina_carb", "lin_f9"])
@pytest.mark.parametrize("search", SEARCHES)
def test_every_search_runs_with_every_scoring(search, scoring):
    import math
    if (search, scoring) == ("idock", "ad4"):
        # Runs, but docks poorly: 64 tasks give +335 kcal/mol, idock's default 2048 give -9.06 against mc's -14.71
        # (1iep, 2026-10-27). Likely cause, unproven: idock's 5-trial x0.1 line search can't follow AD4's steep
        # map gradients (AutoGrid caps at ~1e5). Open item; kept visible as xfail rather than passing silently.
        pytest.xfail("idock x ad4 docks poorly (open item)")
    fixture = ROOT / "tests/fixtures" / ("1iep" if scoring == "ad4" else "5s8i")
    poses = core.dock(*_args(fixture), seed=1, search=search, scoring=scoring,
                      exhaustiveness=64 if search == "idock" else 2)
    assert poses and math.isfinite(poses[0].energy) and poses[0].energy < 0
