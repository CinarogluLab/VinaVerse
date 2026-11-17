"""Phase 0 CPU oracle: idock (Monte Carlo + BFGS, its own implementation of Vina scoring; gloglita/idock 2013 snapshot).

idock's CLI differs from Vina's: ligands come from a folder, output goes to a folder, Monte Carlo tasks
(`--tasks`, default 2048) are its exhaustiveness and `--threads` its cpu."""
import shutil
import subprocess
import tempfile
from pathlib import Path

from vinaverse import registry
from vinaverse.io.pdbqt import Pose, read_poses
from vinaverse.oracles._vina_cli import binary
from vinaverse.provenance import record, sha256


def dock(receptor, ligand, center, size, *, seed, tasks=2048) -> list[Pose]:
    exe = binary("idock", "idock")
    for p in (receptor, ligand):
        if not Path(p).is_file():
            raise FileNotFoundError(p)
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "in").mkdir()
        shutil.copy(ligand, Path(tmp) / "in" / "ligand.pdbqt")
        cmd = [str(exe), "--receptor", str(Path(receptor).resolve()), "--input_folder", "in", "--output_folder", "out",
               *[f"--{k}_{a}={v}" for k, xyz in (("center", center), ("size", size)) for a, v in zip("xyz", xyz)],
               "--tasks", str(tasks), "--threads", "1", "--seed", str(seed)]
        subprocess.run(cmd, check=True, capture_output=True, text=True, cwd=tmp)
        poses = read_poses((Path(tmp) / "out" / "ligand.pdbqt").read_text())
    prov = record("idock", registry()["methods"]["idock"]["commit"], inputs={"receptor": receptor, "ligand": ligand},
                  binary_sha256=sha256(exe), scoring="vina", seed=seed, cpu=1, search={"tasks": tasks},
                  box={"center": list(center), "size": list(size)}, device="cpu-oracle")
    for p in poses:
        p.provenance = prov
    return poses
