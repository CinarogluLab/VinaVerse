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
