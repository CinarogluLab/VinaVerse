"""Benchmark harness (vinaverse.bench): RMSD mapping and bootstrap CI. No docking."""
import json

import numpy as np
import pytest

from vinaverse import bench

PB = bench.DATASET / "5S8I_2LY"


def test_bootstrap_ci_brackets_the_mean_and_is_deterministic():
    v = [1, 0, 1, 1, 0, 0.5, 1, 0, 1, 1]
    lo, hi = bench.bootstrap_ci(v)
    assert lo < np.mean(v) < hi and (lo, hi) == bench.bootstrap_ci(v)
    assert bench.bootstrap_ci([1.0] * 5) == (1.0, 1.0)


# The crystal pose written into the prepared ligand's PDBQT atom order must come back at 0 Å: checks the
# serial -> atom map of prepare.py and the symmetry-corrected RMSD together.
@pytest.mark.skipif(not (PB / "atoms.json").is_file(), reason="run benchmarks/posebusters/{fetch.sh,prepare.py}")
def test_crystal_pose_has_zero_rmsd():
    from rdkit import Chem
    start, crystal = Chem.MolFromMolFile(str(PB / "start.sdf")), Chem.MolFromMolFile(str(PB / "crystal.sdf"))
    xyz = crystal.GetConformer().GetPositions()[list(crystal.GetSubstructMatch(start))]
    atoms = {int(k): v for k, v in json.loads((PB / "atoms.json").read_text()).items()}
    lines = []
    for line in (PB / "ligand.pdbqt").read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and int(line[6:11]) in atoms:
            line = line[:30] + "%8.3f%8.3f%8.3f" % tuple(xyz[atoms[int(line[6:11])]]) + line[54:]
        lines.append(line)
    assert bench.pose_rmsd("\n".join(lines), PB) == pytest.approx(0, abs=1e-6)
    assert bench.pose_rmsd((PB / "ligand.pdbqt").read_text(), PB) > 2  # the start conformer is elsewhere


def _row(method, side, cx, seed, rmsd=None):
    r = {"complex": cx, "method": method, "side": side, "seed": seed}
    r.update({"rmsd": rmsd, "wall_s": 1.0} if rmsd is not None else {"error": "CalledProcessError"})
    return json.dumps(r)


# Review 2026-10-27: an all-failed method must still be listed, and a run key written twice counts once.
def test_report_lists_failed_methods_and_dedups_run_keys(tmp_path, capsys):
    out = tmp_path / "runs.jsonl"
    out.write_text("\n".join([
        _row("mc", "core", "A", 1, 1.0), _row("mc", "core", "A", 1, 1.0), _row("mc", "oracle", "A", 1, 3.0),
        _row("mc", "core", "B", 1, 3.0), _row("mc", "oracle", "B", 1, 1.0),
        _row("gwo", "core", "A", 1), _row("gwo", "oracle", "A", 1, 1.0)]) + "\n")
    bench.report(out)
    lines = {l.split("|")[1].strip(): l for l in capsys.readouterr().out.splitlines()[2:]}
    assert "| 2 × 1 seeds | 0.500 |" in lines["mc"] and lines["mc"].endswith("| 0 |")
    assert "| 0 × 1 seeds |" in lines["gwo"] and lines["gwo"].endswith("| 1 |")


# Review 2026-10-27: a run killed mid-write leaves a truncated last line; resume drops and cuts it,
# corruption anywhere else still raises.
def test_read_rows_repairs_only_a_truncated_last_line(tmp_path):
    out = tmp_path / "runs.jsonl"
    out.write_text(_row("mc", "core", "A", 1, 1.0) + "\n" + _row("mc", "oracle", "A", 1, 1.0)[:20])
    assert len(bench.read_rows(out, repair=True)) == 1
    assert out.read_text() == _row("mc", "core", "A", 1, 1.0) + "\n"
    out.write_text("{bad\n" + _row("mc", "core", "A", 1, 1.0) + "\n")
    with pytest.raises(json.JSONDecodeError):
        bench.read_rows(out)


def test_read_rows_repairs_missing_trailing_newline(tmp_path):
    out = tmp_path / "runs.jsonl"
    row = _row("mc", "core", "A", 1, 1.0)
    out.write_text(row)  # valid JSON but missing trailing newline
    assert len(bench.read_rows(out, repair=True)) == 1
    assert out.read_text() == row + "\n"


def test_core_runs_record_their_energy_evaluations():
    # CONTRIBUTING.md §5: report energy evaluations for every run (core's VINA_EVAL_AUDIT count, in the provenance)
    import json
    from vinaverse import ROOT, core
    d = ROOT / "tests/fixtures/5s8i"
    box = json.loads((d / "box.json").read_text())
    poses = core.dock(d / "receptor.pdbqt", d / "ligand.pdbqt", box["center"], box["size"], seed=1, exhaustiveness=1)
    assert poses[0].provenance["energy_evaluations"] > 1000
