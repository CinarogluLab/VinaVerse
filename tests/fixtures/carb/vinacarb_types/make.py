"""Synthetic 2axm variants whose first linkage (IDS 1 C1 - O SGN 2) takes each branch of Vina-Carb's eval_chi that
the crystal ligand lacks (docs/engines/vina_carb.md): φ for β / unset anomers on D and L rings; ψ for link 2, 3, 4
x axial / equatorial x D / L; link 6 with 6AE 0, 1 and unset; a ring atom missing by name (atom-0 fallback).

Geometry is not chemistry: SGN 2 names are swapped so the branch oxygen is O2 / O3 / O6 on C2 / C3 / C6, both rings
are rebuilt as ideal chairs (regular hexagon in name order, in the ring's mean plane), the branch oxygen is moved (within 15 Å of the C1-Cx midpoint) until the anomer torsion and
axial/equatorial angle fall in the wanted windows, and SGN 2's O4 is moved to set the sign of the O4-C4-C3-C5 torsion
(onto C4 for exactly 0). The classifier here only picks inputs; expected values come from the oracle (chi_oracle.json).

usage: PYTHONPATH=src python tests/fixtures/carb/vinacarb_types/make.py
"""
import importlib.util
import math
from pathlib import Path

import numpy as np

from vinaverse.reference import vinacarb as vc

HERE = Path(__file__).parent
SRC = HERE.parent / "2axm/ligand.pdbqt"
_spec = importlib.util.spec_from_file_location("gt_make", HERE.parent / "glycotorch_types/make.py")
gt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gt)  # write()
OX, CX = 18, 22  # file positions of the first linkage's O4 and C4 (SGN 2)
RING = ("O5", "C1", "C2", "C3", "C4", "C5")
U = vc.UNSET
# name: (anomer, ring1, link, ae, ring2, 6ae); None = not controlled
CASES = {
    "beta_D_l2_ax_D": (1, 1, 2, 0, 1, None), "beta_L_l2_eq_L": (1, 2, 2, 1, 2, None),
    "unset_D_l2_eq_D": (U, 1, 2, 1, 1, None), "alpha_D_l2_ax_L": (0, 1, 2, 0, 2, None),
    "beta_D_l3_ax_D": (1, 1, 3, 0, 1, None), "beta_L_l3_ax_L": (1, 2, 3, 0, 2, None),
    "alpha_D_l3_eq_D": (0, 1, 3, 1, 1, None), "alpha_L_l3_eq_L": (0, 2, 3, 1, 2, None),
    "beta_D_l4_ax_D": (1, 1, 4, 0, 1, None), "beta_L_l4_eq_L": (1, 2, 4, 1, 2, None),
    "alpha_D_l6_6ae0": (0, 1, 6, None, 1, 0), "beta_D_l6_6ae1": (1, 1, 6, None, 1, 1),
    "alpha_D_l6_6aeU": (0, 1, 6, None, 1, U),
}
SWAP = {2: {" O4 ": " O2 ", " O2 ": " O4 ", " C4 ": " C2 ", " C2 ": " C4 "},
        3: {" O4 ": " O3 ", " O3 ": " O4 ", " C4 ": " C3 ", " C3 ": " C4 "},
        6: {" O4 ": " O6 ", " C4 ": " C6 ", "  C ": " C4 "}}  # 2axm's SGN has no C6/O6 names: generic C becomes C4


def chair(xyz, idx, face):
    """Ideal chair on the ring atoms idx (name order), in their mean plane: regular hexagon (r 1.45 Å) plus
    alternating z ±0.6/√6 (Cremer-Pople θ = 0 or 180°, Q = 0.6 Å); face 1 / 2 picks the side."""
    r = xyz[idx]
    j = np.arange(6)
    n = np.cross((r * np.sin(2 * np.pi * j / 6)[:, None]).sum(0), (r * np.cos(2 * np.pi * j / 6)[:, None]).sum(0))
    n /= np.linalg.norm(n)
    u = r[0] - r.mean(0)
    u -= (u @ n) * n
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    z = (0.6 if face == 1 else -0.6) / math.sqrt(6) * (-1.0) ** j
    xyz[idx] = r.mean(0) + 1.45 * (np.outer(np.cos(2 * np.pi * j / 6), u) + np.outer(np.sin(2 * np.pi * j / 6), v)) + np.outer(z, n)


def load():
    lines = SRC.read_text().splitlines()
    atoms = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    xyz = np.array([[float(l[c:c + 8]) for c in (30, 38, 46)] for l in atoms])
    return lines, [l[12:16] for l in atoms], [l[23:27] for l in atoms], xyz


def make(name, cond, rng):
    anomer, r1, link, ae, r2, six = cond
    lines, names, res, xyz = load()
    if link in SWAP:
        names = [SWAP[link].get(nm, nm) if res[i] == res[OX] else nm for i, nm in enumerate(names)]
    if link == 6:  # an O4 for the 6AE torsion: SGN 2's first generic O
        names[next(i for i in range(len(names)) if res[i] == res[OX] and names[i] == "  O ")] = " O4 "
    idx = lambda r, a: next(i for i in range(len(names)) if res[i] == r and names[i].strip() == a)
    for r, want in ((res[0], r1), (res[OX], r2)):
        ring = [idx(r, a) for a in RING]
        for conf in (1, 2):  # ideal chair, either face; keep the one BFMP calls `want`
            trial = xyz.copy()
            chair(trial, ring, conf)
            if vc.bfmp([trial[i] for i in (ring[1], ring[2], ring[3], ring[4], ring[5], ring[0])]) == want:
                xyz = trial
                break
        else:
            raise RuntimeError(f"{name}: no chair gives ring {want}")
    if six is not None:
        o4, c4, c3, c5 = (idx(res[OX], a) for a in ("O4", "C4", "C3", "C5"))
        if six == U:
            xyz[o4] = xyz[c4]
        else:
            for _ in range(1000):
                xyz[o4] = xyz[c4] + 1.43 * (u := rng.normal(size=3)) / np.linalg.norm(u)
                if (vc.torsion(xyz[o4], xyz[c4], xyz[c3], xyz[c5]) > 0) == (six == 1):
                    break
    c5, o5, c1, o5b = idx(res[0], "C5"), idx(res[0], "O5"), idx(res[0], "C1"), idx(res[OX], "O5")
    mid = (xyz[c1] + xyz[CX]) / 2
    for _ in range(100000):
        xyz[OX] = mid + rng.uniform(-15, 15, size=3)  # wide: β and equatorial cones meet only a few Å out
        t = abs(vc.torsion(xyz[c5], xyz[o5], xyz[c1], xyz[OX]))
        v1, v2 = xyz[OX] - xyz[CX], xyz[o5b] - xyz[CX]
        a = math.degrees(math.acos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))
        fast = (0 if 40 < t < 80 else 1 if 160 < t < 200 else U, 1 if 130 < a < 170 else 0)
        if not all(w is None or g == w for w, g in zip((anomer, ae), fast)):
            continue
        path = HERE / f"{name}.pdbqt"
        gt.write(lines, names, xyz, path)
        L = vc.perceive(path)[0]  # confirm on the written (3-decimal) coordinates
        got = (L["anomer"], L["ring1"], L["link"], L["ae"], L["ring2"], L["6ae"])
        if all(w is None or g == w for w, g in zip(cond, got)):
            return path
    raise RuntimeError(f"no geometry found for {name}")


def make_missing_atom():
    """IDS 1's C3 renamed: ring 1 then uses file atom 0 in its place (upstream's calloc fallback)."""
    lines, names, res, xyz = load()
    c3 = next(i for i in range(len(names)) if res[i] == res[0] and names[i] == " C3 ")
    names[c3] = " CX "
    path = HERE / "missing_S1_C3.pdbqt"
    gt.write(lines, names, xyz, path)
    return path


if __name__ == "__main__":
    rng = np.random.default_rng(42)
    for name, cond in CASES.items():
        print(make(name, cond, rng).name, vc.perceive(HERE / f"{name}.pdbqt")[0])
    print(make_missing_atom().name, vc.perceive(HERE / "missing_S1_C3.pdbqt")[0])
