"""NumPy reference for the GlycoTorch-Vina CHI energy (Boittier et al., J Chem Inf Model 60:6328 (2020),
doi:10.1021/acs.jcim.0c00373), written from upstream's rules (github.com/EricBoittier/GlycoTorch-Vina @ cc4f486,
Apache-2.0) independently of the core port.

The fitted parameters are read from upstream's own model.cpp (engines/GlycoTorchVina), not from the core's
generated table, so the two are checked against each other. Perception (parse_pdbqt.cpp 811-1094): for each BRANCH
whose two atoms (looked up as file position serial - 1, as upstream) lie in different residues (not OME / ROH), the
C1 side gives ring 1 (C1..C5, O5 by name in its residue), the O side gives Ox, Cx (same digit), the nearest carbon
named before Cx (Cx-1) and ring 2; rings are classified by Cremer-Pople puckering, the anomer by the C5-O5-C1-Ox
torsion, axial/equatorial by the Ox-Cx-O5 angle. Energy (model.cpp eval_chi): φ = O5-C1-Ox-Cx, ψ = C1-Ox-Cx-Cx-1 in
[0, 360), each fitted term counted above the cutoff, sum x coefficient. Atom names are upstream's columns 14-16 with
the first space removed; residue numbers its columns 24-27, compared as text.
"""
import math
import re

import numpy as np

from vinaverse import ROOT

UPSTREAM = ROOT / "engines/GlycoTorchVina/autodock_vina_1_1_2/src/lib/model.cpp"
# eval_chi's eight linkage conditions: (ring1, ring2, anomer, axial/equatorial, position); None = not checked
TYPES = {"2SO_1_e4_D": (3, 1, None, 1, 4), "D_a1_4_2SO": (1, 3, 0, None, 4), "L_a1_e4_D": (2, 1, 0, 1, 4),
         "D_1a_4a_L": (1, 1, 0, 0, 4), "4c1_a1_a4_4c1": (1, 2, 0, 0, 4), "D_1a_4e_D": (1, 1, 0, 1, 4),
         "4c1_b1_e3_4c1": (1, 1, 1, 1, 3), "4c1_b1_4e_4c1": (1, 1, 1, 1, 4)}
_KEYS = ["LH", "Lc", "LW", "RH", "Rc", "RW", "aH", "ac", "aW", "bH", "bc", "bW", "cH", "cc", "cW", "dH", "dc", "dW", "c"]


def params():
    """{type: (phi params, psi params)} from upstream model.cpp, in _KEYS order."""
    src = UPSTREAM.read_text(encoding="latin-1")
    out = {}
    for name in TYPES:
        pair = []
        for part in ("PHI", "PSI"):
            body = re.search(rf"double model::energy_{name}_{part}\(double angle\)\n\{{(.*?)\n\}}", src, re.S).group(1)
            p = dict(re.findall(r"(\w+)\s*=\s*(-?[\d.eE+-]+)", body))
            pair.append([float(p[k]) for k in _KEYS])
        out[name] = tuple(pair)
    return out


def fitted(p, x):
    g = lambda h, c, w: h * math.exp(-((x - c) ** 2) / w)
    return g(*p[3:6]) + g(*p[0:3]) + g(*p[6:9]) + g(*p[9:12]) + g(*p[12:15]) + g(*p[15:18]) + p[18]


def torsion(a, b, c, d):
    ab, bc, cd = b - a, c - b, d - c
    n1, n2 = np.cross(ab, bc), np.cross(bc, cd)
    return math.degrees(math.atan2(np.linalg.norm(bc) * ab.dot(n2), n1.dot(n2)))


def puckering(ring):
    """Cremer-Pople (Q, θ°, φ°) of a six-ring in order O5 C1 C2 C3 C4 C5."""
    r = np.asarray(ring, float)
    j = np.arange(6)
    r1 = (r * np.sin(2 * np.pi * j / 6)[:, None]).sum(0)
    r2 = (r * np.cos(2 * np.pi * j / 6)[:, None]).sum(0)
    n = np.cross(r1, r2); n /= np.linalg.norm(n)
    z = (r - r.mean(0)) @ n
    m, nn = (z * np.cos(4 * np.pi * j / 6)).sum() / math.sqrt(3), -(z * np.sin(4 * np.pi * j / 6)).sum() / math.sqrt(3)
    q3 = (z * (-1.0) ** j).sum() / math.sqrt(6)
    phi = math.degrees(math.atan2(nn, m)) % 360  # upstream's atan + quadrant fixes give the same angle
    big_q = math.sqrt(m * m + nn * nn + q3 * q3)
    return big_q, math.degrees(math.acos(q3 / big_q)), phi


def ring_conformation(ring):
    _, theta, phi = puckering(ring)
    if theta < 40: return 1          # 4C1
    if theta > 140: return 2         # 1C4
    if 67.5 < theta < 112.5 and 130 < phi < 170: return 3  # 2SO
    return 0


def read(pdbqt):
    atoms, branches = [], []
    for line in open(pdbqt):
        if line.startswith(("ATOM  ", "HETATM")):
            name = line[13:16]
            if " " in name:
                name = name.replace(" ", "", 1)
            atoms.append((line[17:20], line[23:27], name, np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
        elif line.startswith("BRANCH"):
            branches.append(tuple(int(x) for x in line.split()[1:3]))
    return atoms, branches


def perceive(pdbqt):
    """[(type, (O5, C1, Ox, Cx, Cx-1) file-order indices)] of the linkages with fitted functions."""
    atoms, branches = read(pdbqt)
    out = []
    for b1, b2 in branches:
        if not (1 <= b1 <= len(atoms) and 1 <= b2 <= len(atoms)):
            continue
        a1, a2 = atoms[b1 - 1], atoms[b2 - 1]
        if a1[1] == a2[1] or {a1[0], a2[0]} & {"OME", "ROH"}:
            continue
        s1 = s2 = None
        for idx in (b1 - 1, b2 - 1):
            res, name = atoms[idx][1], atoms[idx][2]
            named = {a[2]: i for i, a in enumerate(atoms) if a[1] == res}  # last of each name, as upstream
            if name == "C1":
                s1 = (idx, named)
            elif name[0] == "O":
                cxs = [i for i, a in enumerate(atoms) if a[1] == res and a[2][0] == "C" and a[2][1] == name[1]]
                s2 = (idx, cxs[-1] if cxs else 0, bool(cxs), named)  # upstream: Cx stays 0, link unset if none
        if s1 is None or s2 is None:
            continue
        c1, n1 = s1
        ox, cx, cx_found, n2 = s2
        if not all(k in n1 for k in ("C2", "C3", "C4", "C5", "O5")) or not all(k in n2 for k in ("C1", "C2", "C3", "C4", "C5", "O5")):
            continue
        xyz = lambda i: atoms[i][3]
        res2 = atoms[ox][1]
        before = [(d, i) for d, i in ((np.float32(np.linalg.norm(xyz(i) - xyz(cx))), i) for i, a in enumerate(atoms)
                                      if a[1] == res2 and a[2][0] == "C" and a[2] < atoms[cx][2]) if d < 100]
        cxm1 = min(before)[1] if before else 0  # first of the nearest (strict <) within 100 Å, else 0, as upstream
        ring = lambda n: [xyz(n["O5"]), xyz(n["C1"] if "C1" in n else c1), xyz(n["C2"]), xyz(n["C3"]), xyz(n["C4"]), xyz(n["C5"])]
        r1 = ring_conformation([xyz(n1["O5"]), xyz(c1), xyz(n1["C2"]), xyz(n1["C3"]), xyz(n1["C4"]), xyz(n1["C5"])])
        r2 = ring_conformation(ring(n2))
        ab_angle = torsion(xyz(n1["C5"]), xyz(n1["O5"]), xyz(c1), xyz(ox))
        ab = 0 if 40 < abs(ab_angle) < 80 else 1 if 160 < abs(ab_angle) < 200 else -1
        v1, v2 = xyz(cx) - xyz(ox), xyz(cx) - xyz(n2["O5"])
        ae_angle = math.degrees(math.acos(v1.dot(v2) / np.linalg.norm(v1) / np.linalg.norm(v2)))
        ae = 0 if 80 < ae_angle < 120 else 1 if 130 < ae_angle < 170 else 0
        link = {"2": 2, "3": 3, "4": 4, "6": 6}.get(atoms[cx][2][1], 0) if cx_found else 0
        for name, cond in TYPES.items():
            if all(want is None or got == want for want, got in zip(cond, (r1, r2, ab, ae, link))):
                out.append((name, (n1["O5"], c1, ox, cx, cxm1)))
                break
    return out


def chi(pdbqt, coeff=1.0, cutoff=0.0):
    """CHI energy (kcal/mol) of the ligand pose in the file, with its own perception, and the per-linkage φ, ψ."""
    atoms, _ = read(pdbqt)
    p = params()
    total, angles = 0.0, []
    for name, (o5, c1, ox, cx, cxm1) in perceive(pdbqt):
        x = [atoms[i][3] for i in (o5, c1, ox, cx, cxm1)]
        phi, psi = torsion(*x[0:4]) % 360, torsion(*x[1:5]) % 360
        angles.append((name, phi, psi))
        for e in (fitted(p[name][0], phi), fitted(p[name][1], psi)):
            if e > cutoff:
                total += e
    return total * coeff, angles
