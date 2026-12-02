"""Shared runner for oracles that keep Vina's command line (--receptor/--ligand/--center_x/…/--out)."""
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from vinaverse import ROOT, registry
from vinaverse.io.pdbqt import Pose, read_poses
from vinaverse.provenance import record, sha256


def binary(name: str, exe: str) -> Path:
    if name == "core" and os.environ.get("VV_CORE"):
        p = Path(os.environ["VV_CORE"]).resolve()
        if p.is_file():
            return p
    path = (ROOT / "build" / name / "bin" / exe).resolve()
    if path.is_file():
        return path
    found = shutil.which(exe)
    if found:
        return Path(found).resolve()
    hint = "`make core`" if name == "core" else f"`make oracle ENGINE={name}`"
    raise FileNotFoundError(f"{path} missing: run {hint} or place {exe} on PATH")


def dock(name, exe, receptor, ligand, center, size, *, seed, scoring, args=(), search=None,
         commit=None, device="cpu-oracle", out_suffix="", known_abort=None, maps=None, env=None) -> list[Pose]:
    """Run with cpu=1 and a fixed seed. center/size in Å. `args` are engine-specific flags.
    `out_suffix`: the engine writes <--out><suffix> instead of --out (FireflyVina2LS: "_1.pdbqt").
    `known_abort(proc) -> bool`: a non-zero exit it accepts (a documented upstream bug that strikes after the
    result file is written); recorded in the provenance. Any other failure raises.
    `maps`: --maps prefix passed instead of --receptor (AD4 scoring); the receptor is still hashed in the provenance.
    `env`: extra environment variables for the engine (Vina-Carb: VINA_CARB, its data directory)."""
    exe_path = binary(name, exe)
    receptor, ligand = Path(receptor).resolve(), Path(ligand).resolve()  # the engine runs in a temporary cwd
    maps = maps and Path(maps).resolve()  # a prefix, not a file
    for p in (receptor, ligand):
        if not Path(p).is_file():
            raise FileNotFoundError(p)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out.pdbqt"
        cmd = [str(exe_path), *(["--maps", str(maps)] if maps else ["--receptor", str(receptor)]), "--ligand", str(ligand),
               *[f"--{k}_{a}={v}" for k, xyz in (("center", center), ("size", size))
                 for a, v in zip("xyz", xyz)],
               *map(str, args), "--cpu", "1", "--seed", str(seed), "--out", str(out)]
        proc = subprocess.run(cmd, capture_output=True, text=True, cwd=tmp, env=env and {**os.environ, **env})
        aborted = proc.returncode != 0
        if aborted and not (known_abort and known_abort(proc)):
            proc.check_returncode()
        text = Path(str(out) + out_suffix).read_text()
        if aborted and not text.rstrip().endswith("ENDMDL"):
            raise RuntimeError(f"{name} aborted before its result file was complete")
        poses = read_poses(text)
        audit = re.search(r"EVAL AUDIT: eval_deriv calls during the search (\d+)", proc.stderr)  # vv_core, VINA_EVAL_AUDIT=1
        seed_m = re.search(r"random seed:\s*(-?\d+)", proc.stdout)
        actual_seed = int(seed_m.group(1)) if (seed == 0 and seed_m) else seed
    prov = record(name, commit or registry()["methods"][name]["commit"],
                  inputs={"receptor": receptor, "ligand": ligand},
                  binary_sha256=sha256(exe_path), scoring=scoring, seed=actual_seed, cpu=1, search=search,
                  box={"center": list(center), "size": list(size)}, device=device,
                  **({"upstream_abort": "known abort after the result was written"} if aborted else {}),
                  **({"energy_evaluations": int(audit.group(1))} if audit else {}))
    for p in poses:
        p.provenance = prov
    return poses


def score_only_terms(name, exe, receptor, ligand, center, size) -> dict:
    """Vina 1.1.2-style --score_only: {term label: raw value} from "contributions to the terms, before weighting"."""
    import re
    out = subprocess.run([str(binary(name, exe)), "--receptor", str(receptor), "--ligand", str(ligand),
                          *[f"--{k}_{a}={v}" for k, xyz in (("center", center), ("size", size)) for a, v in zip("xyz", xyz)],
                          "--score_only"], check=True, capture_output=True, text=True).stdout
    block = out.split("before weighting:")[1]
    return {m.group(1).strip(): float(m.group(2)) for m in re.finditer(r"^ {4}(\S[^:]*?)\s*:\s*(-?[\d.]+)\s*$", block, re.M)}
