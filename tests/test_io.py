import pytest

from vinaverse import ROOT
from vinaverse.io.pdbqt import read_poses


def test_read_poses_upstream_vina_output():
    out = ROOT / "engines/vina_aco/example/basic_docking/solution/1iep_ligand_vina_out.pdbqt"
    poses = read_poses(out.read_text())
    assert poses[0].energy == -13.234
    assert all(p.pdbqt.startswith("MODEL") and "ENDMDL" in p.pdbqt for p in poses)


def test_read_poses_empty():
    with pytest.raises(ValueError):
        read_poses("")


def test_read_poses_rejects_truncated_and_nonfinite():
    with pytest.raises(ValueError, match="ENDMDL"):
        read_poses("MODEL 1\nREMARK VINA RESULT: -7.5 0.0 0.0\nATOM 1 C LIG 1 0 0 0 1 0 C\n")
    with pytest.raises(ValueError, match="non-finite"):
        read_poses("MODEL 1\nREMARK VINA RESULT: nan 0.0 0.0\nENDMDL\n")
    with pytest.raises(ValueError, match="non-finite"):
        read_poses("MODEL 1\nREMARK VINA RESULT: -inf 0.0 0.0\nENDMDL\n")
