"""Regression tests for CLI hardening, relative VV_CORE lookup, --max_evals, fwa_fixed, and --cpu determinism."""
import json
import os
import shutil
import subprocess

import pytest

from vinaverse import ROOT, core
from vinaverse.oracles import _vina_cli

FIX = ROOT / "tests/fixtures/5s8i"
BOX = json.loads((FIX / "box.json").read_text())


def _vv_core() -> str:
    return str(_vina_cli.binary("core", "vv_core"))


def _box_flags():
    c, s = BOX["center"], BOX["size"]
    return [f"--center_x={c[0]}", f"--center_y={c[1]}", f"--center_z={c[2]}",
            f"--size_x={s[0]}", f"--size_y={s[1]}", f"--size_z={s[2]}"]


def test_relative_vv_core_resolves_to_absolute(monkeypatch):
    rel = os.path.relpath(_vv_core(), os.getcwd())
    monkeypatch.setenv("VV_CORE", rel)
    resolved = _vina_cli.binary("core", "vv_core")
    assert resolved.is_absolute() and resolved.is_file()


def test_cli_rejects_invalid_spacing_and_missing_box(tmp_path):
    r = subprocess.run([_vv_core(), "--receptor", str(FIX / "receptor.pdbqt"),
                        "--ligand", str(FIX / "ligand.pdbqt"), *_box_flags(),
                        "--spacing", "0", "--score_only"], capture_output=True, text=True)
    assert r.returncode != 0
    r2 = subprocess.run([_vv_core(), "--receptor", str(FIX / "receptor.pdbqt"),
                         "--ligand", str(FIX / "ligand.pdbqt"), "--center_x", "0",
                         "--out", str(tmp_path / "o.pdbqt")], capture_output=True, text=True)
    assert r2.returncode != 0


def test_max_evals_and_fwa_fixed_run():
    for search in ("pso", "gwo", "fwa_fixed"):
        poses = core.dock(FIX / "receptor.pdbqt", FIX / "ligand.pdbqt", BOX["center"], BOX["size"],
                          seed=1, search=search, exhaustiveness=1, args=["--max_evals", "200"])
        assert poses and poses[0].energy < 0


def test_ensemble_batch_directory(tmp_path):
    lig_dir = tmp_path / "ligs"
    out_dir = tmp_path / "out"
    lig_dir.mkdir()
    out_dir.mkdir()
    shutil.copy(FIX / "ligand.pdbqt", lig_dir / "lig1.pdbqt")
    r = subprocess.run([_vv_core(), "--receptor", str(FIX / "receptor.pdbqt"),
                        "--batch", str(lig_dir), "--dir", str(out_dir), "--ensemble",
                        *_box_flags(), "--exhaustiveness", "1", "--max_evals", "100",
                        "--seed", "1", "--cpu", "1"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert any(out_dir.glob("*.pdbqt"))


def test_cpu_parallel_deterministic_for_mc(tmp_path):
    e = []
    for cpu in (1, 2):
        out = tmp_path / f"mc_cpu{cpu}.pdbqt"
        subprocess.run([_vv_core(), "--receptor", str(FIX / "receptor.pdbqt"),
                        "--ligand", str(FIX / "ligand.pdbqt"), *_box_flags(),
                        "--exhaustiveness", "2", "--max_evals", "300",
                        "--seed", "7", "--cpu", str(cpu), "--out", str(out)], check=True, capture_output=True)
        e.append(out.read_text())
    assert e[0] == e[1]
