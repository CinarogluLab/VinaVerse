"""Synthetic 2axm variants whose first linkage (IDS 1 C1 - O4 SGN 2) falls in each GlycoTorch linkage type that the
crystal ligand lacks, so tests/test_glycotorch.py covers all eight of eval_chi's dispatch branches.

Geometry is not chemistry: ring atoms of IDS 1 / SGN 2 are moved to a target Cremer-Pople conformation (in-plane
positions kept, z offsets replaced), O4 of SGN 2 is moved to 1.2-3 Å from its carbon until the anomer torsion and
axial/equatorial angle fall in the wanted windows, and for the 1-3 type the SGN 2 names O3/O4 and C3/C4 are swapped.
The classifier used here only picks inputs; the expected labels and energies come from the oracle (chi_oracle.json).

usage: PYTHONPATH=src python tests/fixtures/carb/glycotorch_types/make.py
"""
import math
from pathlib import Path

import numpy as np

from vinaverse.reference import glycotorch as g

HERE = Path(__file__).parent
SRC = HERE.parent / "2axm/ligand.pdbqt"
# (ring1, ring2, anomer, axial/equatorial, position) as glycotorch.TYPES; only types the crystal pose lacks
WANT = {t: c for t, c in g.TYPES.items() if t not in ("L_a1_e4_D", "4c1_a1_a4_4c1")}
CONF = {1: (0.0, 0.0), 2: (180.0, 0.0), 3: (90.0, 150.0)}  # 4C1, 1C4, 2SO as (θ, φ) in degrees
Q = 0.6  # Å, typical pyranose puckering amplitude
OX, CX = 18, 22  # file positions of O4 and C4 of SGN 2 (first linkage)
RING = ("O5", "C1", "C2", "C3", "C4", "C5")


def pucker(xyz, idx, conf):
    """Move ring atoms idx (order O5 C1..C5) to conformation conf, keeping their mean-plane projections."""
    r = xyz[idx]
    j = np.arange(6)
    n = np.cross((r * np.sin(2 * np.pi * j / 6)[:, None]).sum(0), (r * np.cos(2 * np.pi * j / 6)[:, None]).sum(0))
    n /= np.linalg.norm(n)
    c = r.mean(0)
    flat = r - np.outer((r - c) @ n, n)
    theta, phi = map(math.radians, CONF[conf])
    q2, q3 = Q * math.sin(theta), Q * math.cos(theta)
    z = (q2 * math.cos(phi) / math.sqrt(3) * np.cos(4 * np.pi * j / 6)
         - q2 * math.sin(phi) / math.sqrt(3) * np.sin(4 * np.pi * j / 6) + q3 / math.sqrt(6) * (-1.0) ** j)
    xyz[idx] = flat + np.outer(z, n)


def write(lines, names, xyz, path):
    out, k = [], 0
    for l in lines:
        if l.startswith(("ATOM  ", "HETATM")):
            l = l[:12] + names[k] + l[16:30] + "".join(f"{v:8.3f}" for v in xyz[k]) + l[54:]
            k += 1
        out.append(l)
    path.write_text("\n".join(out) + "\n")


def make(name, cond, rng):
    r1, r2, ab, ae, link = cond
    lines = SRC.read_text().splitlines()
    atoms = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    names = [l[12:16] for l in atoms]
    res = [l[23:27] for l in atoms]
    xyz = np.array([[float(l[c:c + 8]) for c in (30, 38, 46)] for l in atoms])
    if link == 3:  # SGN 2: O4 <-> O3, C4 <-> C3, so the branch oxygen is O3 on C3
        swap = {" O4 ": " O3 ", " O3 ": " O4 ", " C4 ": " C3 ", " C3 ": " C4 "}
        names = [swap.get(nm, nm) if res[i] == res[OX] else nm for i, nm in enumerate(names)]
    ring = lambda r: [next(i for i in range(len(names)) if res[i] == r and names[i].strip() == a) for a in RING]
    pucker(xyz, ring(res[0]), r1)
    pucker(xyz, ring(res[OX]), r2)
    s1, s2 = dict(zip(RING, ring(res[0]))), dict(zip(RING, ring(res[OX])))
    for _ in range(100000):
        u = rng.normal(size=3)
        xyz[OX] = xyz[CX] + rng.uniform(1.2, 3.0) * u / np.linalg.norm(u)
        t = abs(g.torsion(xyz[s1["C5"]], xyz[s1["O5"]], xyz[s1["C1"]], xyz[OX]))
        v1, v2 = xyz[CX] - xyz[OX], xyz[CX] - xyz[s2["O5"]]
        a = math.degrees(math.acos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
        got_ab = 0 if 40 < t < 80 else 1 if 160 < t < 200 else -1
        got_ae = 1 if 130 < a < 170 else 0
        if (ab is None or got_ab == ab) and (ae is None or got_ae == ae):
            path = HERE / f"{name}.pdbqt"
            write(lines, names, xyz, path)
            got = g.perceive(path)
            if got and got[0][0] == name:
                return path
    raise RuntimeError(f"no geometry found for {name}")


if __name__ == "__main__":
    rng = np.random.default_rng(42)
    for name, cond in WANT.items():
        print(make(name, cond, rng).name, [t for t, _ in g.perceive(HERE / f"{name}.pdbqt")])
