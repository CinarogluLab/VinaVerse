"""NumPy reference for the Vina-Carb CHI energy (Nivedha et al., J Chem Theory Comput 12:892 (2016),
doi:10.1021/acs.jctc.5b00834), written from docs/engines/vina_carb.md (upstream: github.com/Alicecomma/VinaCarb
@ baf0759, Apache-2.0) independently of the core port. Ring shapes: BFMP (Makeneni et al., J Chem Inf Model 54:2744
(2014)); its geometry helpers (Cremer-Pople mean plane, signed distance, dihedral) from their definitions.

Fitted parameters are read from upstream's model.cpp (engines/vina_carb). Upstream quirks are kept (see the note):
atoms not found by name fall back to file index 0, an anomer outside both windows counts as β, tied plane
flatness duplicates planes, a zero signed distance reuses the previous descriptor. Port policies for upstream's
undefined cases: 0 < best planes < 3 → no chair match; a zero distance on the first plane → no descriptor.
"""
import math
import re

import numpy as np

from vinaverse import ROOT
from vinaverse.reference.glycotorch import read

UPSTREAM = ROOT / "engines/vina_carb/src/lib/model.cpp"
DEG = 57.2957795  # upstream's torsion constant
UNSET = -1        # upstream's (size_t)-1

# BFMP tables (ring order C1 C2 C3 C4 C5 O5 = 0..5)
PLANES = [(0, 1, 2, 3), (0, 1, 2, 4), (0, 1, 2, 5), (0, 1, 3, 4), (0, 1, 3, 5), (0, 1, 4, 5), (0, 2, 3, 4), (0, 2, 3, 5),
          (0, 2, 4, 5), (0, 3, 4, 5), (1, 2, 3, 4), (1, 2, 3, 5), (1, 2, 4, 5), (1, 3, 4, 5), (2, 3, 4, 5)]
OTHERS = [tuple(sorted(set(range(6)) - set(p), reverse=True)) for p in PLANES]  # upstream's secondlist order
KIND = "qtqdtqtdtqqtdtq"
CHAIR = {(1, 2, 4, 5), (0, 2, 3, 5), (0, 1, 3, 4)}
ENVELOPE = [((0, 3), (1, 2), (4, 5)), ((1, 4), (2, 3), (5, 0)), ((2, 5), (3, 4), (0, 1)),
            ((0, 3), (4, 5), (1, 2)), ((1, 4), (5, 0), (2, 3)), ((2, 5), (0, 1), (3, 4))]  # limits 6, 5, 9
D_4C1, D_1C4 = ("2d5", "4d1", "6d3"), ("5d2", "1d4", "3d6")


def dihedral(a, b, c, d):
    b1, b2, b3 = b - a, c - b, d - c
    return math.atan2((b1 * np.linalg.norm(b2)) @ np.cross(b2, b3), np.cross(b1, b2) @ np.cross(b2, b3))


def plane(points):
    """Cremer-Pople mean plane: unit normal (R1 x R2) and offset D, so that the signed distance is n.x + D."""
    p = np.asarray(points, float)
    j = np.arange(len(p))
    n = np.cross((p * np.sin(2 * np.pi * j / len(p))[:, None]).sum(0), (p * np.cos(2 * np.pi * j / len(p))[:, None]).sum(0))
    n /= np.linalg.norm(n)
    return n, -(n @ p.mean(0))


def bfmp(ring):
    """1 (4C1), 2 (1C4) or 0 for six points in order C1 C2 C3 C4 C5 O5."""
    r = [np.asarray(x, float) for x in ring]
    flat = []
    for p in PLANES:
        q = [r[i] for i in p]
        flat.append(sum(abs(dihedral(*(q[k:] + q[:k]))) for k in range(4)) / 4 * (180 / math.pi))
    best = [i for i in range(15) if -10 <= flat[i] <= 10]
    planes = [best[j] for v in sorted(flat[i] for i in best) for j in range(len(best)) if flat[best[j]] == v]
    six = [math.degrees(dihedral(*(r[(s + k) % 6] for k in range(4)))) for s in range(6)]
    envelope = any(all(abs(abs(six[a]) - abs(six[b])) <= lim for (a, b), lim in zip(rot, (6, 5, 9))) for rot in ENVELOPE)
    if envelope and any(abs(six[i]) <= 12 and abs(six[(i + 1) % 6]) <= 12 for i in range(6)):
        return 0
    if not best:
        return 0
    dist = lambda k, atom: (lambda n, d: n @ r[atom] + d)(*plane([r[i] for i in PLANES[k]]))
    ring_conf = 0
    if len(planes) >= 3 and all(PLANES[k] in CHAIR for k in planes[:3]):
        d4, d1 = dist(12, 3), dist(12, 0)
        ring_conf = 2 if d4 < 0 < d1 else 1 if d4 > 0 > d1 else 0
    n_4c1 = n_1c4 = 0
    out = ""
    for k in planes[:len(best)]:
        a, b = OTHERS[k]
        da, db = dist(k, a), dist(k, b)
        c = KIND[k]
        if da < 0 < db: out = f"{b + 1}{c}{a + 1}"
        elif da > 0 > db: out = f"{a + 1}{c}{b + 1}"
        elif da > 0 and db > 0: out = f"{a + 1}{b + 1}{c}"
        elif da < 0 and db < 0: out = f"{c}{a + 1}{b + 1}"
        n_4c1 += any(s in out for s in D_4C1)
        n_1c4 += any(s in out for s in D_1C4)
    if ring_conf == 0 and n_1c4 >= 2:
        return 2
    if ring_conf == 0 and n_4c1 >= 2:
        return 1
    return ring_conf


def torsion(a, b, c, d):
    ab, bc, cd = b - a, c - b, d - c
    n1, n2 = np.cross(ab, bc), np.cross(bc, cd)
    return math.atan2(np.linalg.norm(bc) * (ab @ n2), n1 @ n2) * DEG


def perceive(pdbqt):
    """Per inter-residue BRANCH (not OME / ROH): dict of upstream's glyco_info fields, atoms as file indices."""
    atoms, branches = read(pdbqt)
    xyz = lambda i: atoms[i][3]
    out = []
    for b1, b2 in branches:
        if not (1 <= b1 <= len(atoms) and 1 <= b2 <= len(atoms)):
            continue
        a1, a2 = atoms[b1 - 1], atoms[b2 - 1]
        if a1[1] == a2[1] or {a1[0], a2[0]} & {"OME", "ROH"}:
            continue
        f = dict.fromkeys(("S1_O5", "S1_C1", "S1_C2", "S1_C3", "S1_C4", "S1_C5", "Ox", "Cx", "Cxm1", "S2_O5", "S2_C1",
                           "S2_C2", "S2_C3", "S2_C4", "S2_C5", "S2_O4"), 0)
        link = 0
        for idx in (b1 - 1, b2 - 1):
            res, name = atoms[idx][1], atoms[idx][2]
            same = [i for i, a in enumerate(atoms) if a[1] == res]
            if name == "C1":
                f["S1_C1"] = idx
                for i in same:
                    if atoms[i][2] in ("C2", "O5", "C5", "C4", "C3"):
                        f["S1_" + atoms[i][2]] = i
            elif name[0] == "O":
                f["Ox"] = idx
                for i in same:
                    n = atoms[i][2]
                    if n[0] == "C" and n[1:2] == name[1:2]:
                        f["Cx"] = i
                        link = {"2": 2, "3": 3, "4": 4, "6": 6}.get(n[1], link)
                    if n in ("C2", "C5", "C1"):
                        f["S2_" + n] = i
                before = [(d, i) for d, i in ((np.float32(np.linalg.norm(xyz(i) - xyz(f["Cx"]))), i) for i in same
                                              if atoms[i][2][0] == "C" and atoms[i][2] < atoms[f["Cx"]][2]) if d < 100]
                if before:
                    f["Cxm1"] = min(before)[1]
                for i in same:
                    if atoms[i][2] in ("O5", "O4", "C4", "C3"):
                        f["S2_" + atoms[i][2]] = i
        ab_t = torsion(xyz(f["S1_C5"]), xyz(f["S1_O5"]), xyz(f["S1_C1"]), xyz(f["Ox"]))
        om_t = torsion(xyz(f["S2_O4"]), xyz(f["S2_C4"]), xyz(f["S2_C3"]), xyz(f["S2_C5"]))
        v1, v2 = xyz(f["Ox"]) - xyz(f["Cx"]), xyz(f["S2_O5"]) - xyz(f["Cx"])
        ae_angle = math.degrees(math.acos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))
        ring = lambda s: [xyz(f[f"{s}_{a}"]) for a in ("C1", "C2", "C3", "C4", "C5", "O5")]
        out.append({
            "atoms": (f["S1_O5"], f["S1_C1"], f["Ox"], f["Cx"], f["Cxm1"], f["S2_O5"]),
            "anomer": 0 if 40 < abs(ab_t) < 80 else 1 if 160 < abs(ab_t) < 200 else UNSET,
            "ae": 0 if 80 < ae_angle < 120 else 1 if 130 < ae_angle < 170 else 0,
            "link": link,
            "6ae": 1 if om_t > 0 else 0 if om_t < 0 else UNSET,
            "ring1": bfmp(ring("S1")), "ring2": bfmp(ring("S2")),
        })
    return out


_KEYS = re.compile(r"(\w+)\s*=\s*(-?[\d.eE+-]+)")


def params():
    """{function name: {parameter: value}} for the six Gaussian-sum functions in upstream's model.cpp."""
    src = UPSTREAM.read_text(encoding="latin-1")
    out = {}
    for name in ("phi_alpha", "phi_beta", "psi_2A3E", "psi_2E3A", "psi_6A", "psi_6E"):
        body = re.search(rf"double model::{name}_energy\(double \w+\)\n\{{(.*?)\nreturn Totx;", src, re.S).group(1)
        decl = body.split(";")[0]
        out[name] = {k: float(v) for k, v in _KEYS.findall(decl)}
        if "Off" not in re.search(r"Totx = (.*);", body).group(1):  # phi_alpha declares Off but never adds it
            out[name].pop("Off", None)
    return out


def gauss_sum(p, x):
    """Σ H exp(-(x - c)² / W) over upstream's terms (L, R, a..i), plus the offset Off."""
    terms = sorted({k[:-1] for k in p if k.endswith("H")})
    return sum(p[t + "H"] * math.exp(-((x - p[t + "c"]) ** 2) / p[t + "W"]) for t in terms) + p.get("Off", 0.0)


def fitted(name, x, p):
    if name.startswith("psi") and x < 0:
        x += 360
    return gauss_sum(p[name], x)


def omega(kind, angle):
    x = angle + 360 if angle < 0 else angle
    base = {"6A": (0.0, 0.3, 1.0), "6E": (0.21, 1.39, 0.0)}[kind]
    for (lo, hi, centre), b in zip(((0, 120, 60), (120, 240, 180), (240, 360, 300)), base):
        if lo <= x < hi:
            return 0.0025 * (x - centre) ** 2 + b
    raise ValueError(f"omega {angle} outside [-360, 360)")  # upstream returns an uninitialised value


def chi(pdbqt, coeff=1.0, cutoff=0.0):
    """CHI energy (kcal/mol) of the ligand pose in the file, with this module's perception."""
    atoms, _ = read(pdbqt)
    if coeff == 0:
        return 0.0
    p = params()
    total = 0.0
    for L in perceive(pdbqt):
        x = [atoms[i][3] for i in L["atoms"]]
        terms = []
        if L["ring1"]:
            phi = torsion(x[0], x[1], x[2], x[3])
            terms.append(fitted("phi_alpha" if L["anomer"] == 0 else "phi_beta", phi if L["ring1"] == 1 else -phi, p))
        if L["ring2"]:
            psi = torsion(x[1], x[2], x[3], x[4])
            om = torsion(x[2], x[3], x[4], x[5])
            sign = 1 if L["ring2"] == 1 else -1
            if L["link"] in (2, 4, 3):
                axial_fn, eq_fn = ("psi_2A3E", "psi_2E3A") if L["link"] != 3 else ("psi_2E3A", "psi_2A3E")
                terms.append(fitted(axial_fn if L["ae"] == 0 else eq_fn, sign * psi, p))
            elif L["link"] == 6 and L["6ae"] in (0, 1):
                kind = "6A" if L["6ae"] == 0 else "6E"
                terms += [fitted("psi_" + kind, psi, p), omega(kind, om)]
        total += sum(e for e in terms if e > cutoff)
    return total * coeff
