"""Prepare a score-only fixture (tests/fixtures/scoring/<id>/) from an RCSB entry: receptor.pdbqt, ligand.pdbqt, reference.sdf, box.json.

usage: python tests/fixtures/prepare_rcsb.py <PDB id> <ligand comp id> <chain> [cofactor comp ids ...]

Receptor: chain atoms + listed cofactors, waters/ligand removed; H at pH 7.4 and rigid PDBQT by Open Babel.
Ligand: crystal pose with bond orders from models.rcsb.org; H added by RDKit (addCoords), PDBQT by Meeko.
Box: 22.5 Å cube centred on the crystal ligand's heavy atoms (same size as the 5s8i fixture).
"""
import json
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem

BOX = 22.5


def fetch(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.read().decode()


def main(pdb_id, comp, chain, *cofactors):
    out = Path(__file__).parent / "scoring" / pdb_id.lower()
    out.mkdir(parents=True, exist_ok=True)
    pdb = fetch(f"https://files.rcsb.org/download/{pdb_id}.pdb").splitlines()
    keep = [l for l in pdb if l.startswith("ATOM") and l[21] == chain
            or l.startswith("HETATM") and l[17:20].strip() in cofactors and l[21] == chain]
    if not keep:
        raise SystemExit(f"no atoms for chain {chain}")

    sdf = fetch(f"https://models.rcsb.org/v1/{pdb_id}/ligand?label_comp_id={comp}&auth_asym_id={chain}&encoding=sdf")
    mol = Chem.MolFromMolBlock(sdf.split("$$$$")[0], removeHs=False)
    if mol is None:
        raise SystemExit(f"RDKit could not read {comp} from {pdb_id}")
    (out / "reference.sdf").write_text(Chem.MolToMolBlock(mol) + "$$$$\n")
    molh = Chem.AddHs(mol, addCoords=True)
    setups = MoleculePreparation().prepare(molh)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise SystemExit(err)
    (out / "ligand.pdbqt").write_text(pdbqt)

    with tempfile.TemporaryDirectory() as tmp:
        rec = Path(tmp) / "rec.pdb"
        rec.write_text("\n".join(keep) + "\nEND\n")
        subprocess.run(["obabel", str(rec), "-xr", "-p", "7.4", "-O", str(out / "receptor.pdbqt")],
                       check=True, capture_output=True)

    xyz = mol.GetConformer().GetPositions()
    center = [round(float(c), 3) for c in (xyz.min(0) + xyz.max(0)) / 2]
    (out / "box.json").write_text(json.dumps({"center": center, "size": [BOX] * 3}) + "\n")
    print(out, "ligand heavy atoms:", mol.GetNumHeavyAtoms(), "center:", center)


if __name__ == "__main__":
    main(*sys.argv[1:])
