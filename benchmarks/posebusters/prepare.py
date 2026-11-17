"""Prepare the PoseBusters benchmark set for docking: benchmarks/data/posebusters/prepared/<ID>/.

usage: python benchmarks/posebusters/prepare.py [--jobs N] [ID ...]

Per complex (same tools as tests/fixtures/prepare_rcsb.py):
- receptor.pdbqt: <ID>_protein.pdb (PoseBusters' protein, no HETATM), H at pH 7.4 and rigid PDBQT by Open Babel.
- ligand.pdbqt: <ID>_ligand_start_conf.sdf (PoseBusters' RDKit conformer, not the crystal pose) by Meeko, macrocycles
  kept rigid (the Vina 1.1.2-era oracles can't read Meeko's CG/G ring-opening atom types).
- start.sdf: the start conformer (all Hs removed), atom order of atoms.json.
- crystal.sdf: <ID>_ligand.sdf, the crystal pose the docked top pose is compared with.
- box.json: cube centred on the crystal ligand's heavy atoms; edge 22.5 Å (as the fixtures), or the ligand's
  largest extent + 10 Å when that is larger. Å.
- atoms.json: PDBQT atom serial -> heavy-atom index of the RDKit molecule (start conformer, all Hs removed),
  matched by coordinates (Meeko keeps the input coordinates). Docked poses are mapped back through it.
Complexes Meeko or Open Babel can't prepare are listed in prepared/failed.json with the reason.
"""
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem

DATA = Path(__file__).resolve().parents[1] / "data" / "posebusters"
SRC, OUT = DATA / "posebusters_benchmark_set", DATA / "prepared"
BOX, PAD = 22.5, 10.0


def heavy_serials(pdbqt: str) -> list[tuple[int, np.ndarray]]:
    """(serial, xyz) of every non-hydrogen ATOM/HETATM line; AutoDock type in columns 78-79."""
    out = []
    for line in pdbqt.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[77:79].strip() not in ("H", "HD", "HS"):
            out.append((int(line[6:11]), np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return out


def prepare(pdb_id: str) -> str | None:
    """Returns None on success, else the reason the complex is excluded."""
    src, out = SRC / pdb_id, OUT / pdb_id
    out.mkdir(parents=True, exist_ok=True)
    (out / "box.json").unlink(missing_ok=True)  # box.json marks a complete complex; written last
    try:
        start = Chem.MolFromMolFile(str(src / f"{pdb_id}_ligand_start_conf.sdf"), removeHs=False)
        crystal = Chem.MolFromMolFile(str(src / f"{pdb_id}_ligand.sdf"))
        if start is None or crystal is None:
            return "RDKit could not read the ligand"
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(MoleculePreparation(rigid_macrocycles=True).prepare(start)[0])
        if not ok:
            return f"Meeko: {err}"
        heavy = Chem.RemoveAllHs(start).GetConformer().GetPositions()
        atoms = {}
        for serial, xyz in heavy_serials(pdbqt):
            d = np.linalg.norm(heavy - xyz, axis=1)
            if d.min() > 1e-3:
                return f"PDBQT atom {serial} matches no start-conformer atom"
            atoms[serial] = int(d.argmin())
        if sorted(atoms.values()) != list(range(len(heavy))):
            return "PDBQT heavy atoms do not cover the molecule one-to-one"
        subprocess.run(["obabel", str(src / f"{pdb_id}_protein.pdb"), "-xr", "-p", "7.4",
                        "-O", str(out / "receptor.pdbqt")], check=True, capture_output=True)
    except Exception as e:  # one bad complex must not stop the set; the reason is recorded
        return f"{type(e).__name__}: {e}"
    (out / "ligand.pdbqt").write_text(pdbqt)
    (out / "start.sdf").write_text(Chem.MolToMolBlock(Chem.RemoveAllHs(start)) + "$$$$\n")
    (out / "crystal.sdf").write_text(Chem.MolToMolBlock(crystal) + "$$$$\n")
    (out / "atoms.json").write_text(json.dumps(atoms) + "\n")
    xyz = crystal.GetConformer().GetPositions()
    edge = round(max(BOX, float((xyz.max(0) - xyz.min(0)).max()) + PAD), 3)
    center = [round(float(c), 3) for c in (xyz.min(0) + xyz.max(0)) / 2]
    (out / "box.json").write_text(json.dumps({"center": center, "size": [edge] * 3}) + "\n")
    return None


def main(argv):
    jobs = 1
    if argv[:1] == ["--jobs"]:
        jobs, argv = int(argv[1]), argv[2:]
    ids = argv or (DATA / "posebusters_benchmark_set_ids.txt").read_text().split()
    with ProcessPoolExecutor(jobs) as pool:
        failed = {i: r for i, r in zip(ids, pool.map(prepare, ids)) if r}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "failed.json").write_text(json.dumps(failed, indent=1) + "\n")
    print(f"prepared {len(ids) - len(failed)}/{len(ids)}; failures in {OUT / 'failed.json'}")


if __name__ == "__main__":
    main(sys.argv[1:])
