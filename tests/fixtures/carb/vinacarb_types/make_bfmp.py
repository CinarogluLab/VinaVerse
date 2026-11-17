"""BFMP fuzz set: random six-ring geometries (Cremer-Pople θ, φ, Q with noise, plus mirror-symmetric rings that can
tie in plane flatness), each scored by the instrumented Vina-Carb oracle as ring 1 (IDS 1) of the 2axm ligand.
Writes bfmp_oracle.json: ring coordinates (order C1 C2 C3 C4 C5 O5, rounded to PDBQT's 3 decimals) and the oracle's
ring class (0, 1 = 4C1, 2 = 1C4).

usage: PYTHONPATH=src python tests/fixtures/carb/vinacarb_types/make_bfmp.py <instrumented vina-carb> [n]
(the instrumented binary: see chi_oracle.json's "source"; run from a scratch directory, it writes VC_log.txt)
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from vinaverse import ROOT

HERE = Path(__file__).parent
FIX = ROOT / "tests/fixtures/carb/2axm"
NAMES = (" C1 ", " C2 ", " C3 ", " C4 ", " C5 ", " O5 ")


def ring(rng, theta, phi, q, noise):
    """Regular hexagon (r 1.45 Å) in a random orientation with Cremer-Pople displacements, plus Gaussian noise."""
    j = np.arange(6)
    t, p = math.radians(theta), math.radians(phi)
    q2, q3 = q * math.sin(t), q * math.cos(t)
    z = q2 * math.cos(p) / math.sqrt(3) * np.cos(4 * np.pi * j / 6) - q2 * math.sin(p) / math.sqrt(3) * np.sin(4 * np.pi * j / 6) \
        + q3 / math.sqrt(6) * (-1.0) ** j
    pts = np.stack([1.45 * np.cos(2 * np.pi * j / 6), 1.45 * np.sin(2 * np.pi * j / 6), z], 1)
    rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return pts @ rot.T + rng.normal(scale=noise, size=(6, 3))


def symmetric(face):
    """Ideal chair with a mirror plane, axis-aligned, so several plane flatness values can tie exactly."""
    z = 0.25 * (-1.0) ** np.arange(6) * (1 if face == 1 else -1)
    a = 2 * np.pi * np.arange(6) / 6
    return np.stack([1.45 * np.cos(a), 1.45 * np.sin(a), z], 1)


def variant(coords):
    """2axm ligand with IDS 1's ring atoms moved to coords (rounded as PDBQT stores them)."""
    out = []
    for l in (FIX / "ligand.pdbqt").read_text().splitlines():
        if l.startswith(("ATOM  ", "HETATM")) and l[23:27].strip() == "1" and l[12:16] in NAMES:
            l = l[:30] + "".join(f"{v:8.3f}" for v in coords[NAMES.index(l[12:16])]) + l[54:]
        out.append(l)
    return "\n".join(out) + "\n"


def oracle(exe, text, workdir):
    box = json.loads((FIX / "box.json").read_text())
    lig = Path(workdir) / "lig.pdbqt"
    lig.write_text(text)
    s = subprocess.run([exe, "--receptor", str(FIX / "receptor.pdbqt"), "--ligand", str(lig), "--score_only",
                        *[f"--{k}_{a}={v}" for k in ("center", "size") for a, v in zip("xyz", box[k])]],
                       capture_output=True, text=True, cwd=workdir,
                       env={**os.environ, "VINA_CARB": str(ROOT / "build/vina_carb/home")}).stdout
    return int(re.search(r"^VV_LINK(?: \S+){10} (\S+)", s, re.M).group(1))


if __name__ == "__main__":
    exe, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 400
    rng = np.random.default_rng(7)
    rings = [symmetric(1), symmetric(2)]
    for k in range(n):
        if k % 4 == 0:  # near the chairs, where the 10° flatness cut and the chair test matter
            rings.append(ring(rng, rng.choice([0, 180]) + rng.normal(scale=15), rng.uniform(0, 360), rng.uniform(0.3, 0.8), 0.03))
        else:
            rings.append(ring(rng, rng.uniform(0, 180), rng.uniform(0, 360), rng.uniform(0.2, 0.8), rng.uniform(0, 0.08)))
    centre = np.array([float(x) for x in "-22.0 54.0 13.0".split()])
    cases = []
    with tempfile.TemporaryDirectory() as tmp:
        for r in rings:
            coords = np.round(r + centre, 3)
            cases.append({"ring": coords.tolist(), "oracle": oracle(exe, variant(coords), tmp)})
    (HERE / "bfmp_oracle.json").write_text(json.dumps({
        "source": "make_bfmp.py (seed 7) with the instrumented Vina-Carb oracle, 2026-11-01; ring order C1 C2 C3 C4 C5 O5",
        "cases": cases}))
    print(len(cases), {c: sum(x["oracle"] == c for x in cases) for c in (0, 1, 2)})
