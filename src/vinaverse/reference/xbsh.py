"""NumPy reference for the halogen-bond (XBSF) and sulfur σ-hole terms, as published.

XBSF: Koebel et al., J Cheminform 8:27 (2016), doi:10.1186/s13321-016-0139-1.
Sulfur: vinaSH, J Chem Inf Model 56:2298 (2016), doi:10.1021/acs.jcim.6b00236.
Functional forms and constants are those of vinaSH everything.cpp (they reproduce the XBSF paper's
3DY7 worked example); the angle is computed from current coordinates on the donor's side, without the
upstream defects listed in docs/engines/vina_xb.md. Where upstream leaves θ undefined (no carbon on the
halogen, sulfur without exactly two bonds), θ = 0, i.e. no σ-hole.

Returns raw (unweighted) intermolecular term values, comparable to Vina 1.1.2's
"Intermolecular contributions to the terms, before weighting".
"""
import numpy as np

CUTOFF = 8.0  # Å, Vina's interaction cutoff
# Vina 1.2.7 atom_constants.h atom_kind_data covalent radii (all AD types; unknown types raise)
COVALENT = {"C": 0.77, "A": 0.77, "N": 0.75, "O": 0.73, "P": 1.06, "S": 1.02, "H": 0.37, "F": 0.71, "I": 1.33,
            "NA": 0.75, "OA": 0.73, "SA": 1.02, "HD": 0.37, "Mg": 1.30, "Mn": 1.39, "Zn": 1.31, "Ca": 1.74,
            "Fe": 1.25, "Cl": 0.99, "Br": 1.14, "Si": 1.11, "At": 1.44, "G0": 0.77, "G1": 0.77, "G2": 0.77,
            "G3": 0.77, "CG0": 0.77, "CG1": 0.77, "CG2": 0.77, "CG3": 0.77, "W": 0.00}
XS_RADIUS = {"N": 1.8, "O": 1.7, "S": 2.0, "Cl": 1.8, "Br": 2.0, "I": 2.2}  # Vina xs_vdw_radii, by element
ACCEPTOR = {"OA", "NA", "SA"}  # halogen/sulfur-bond acceptors: XS N_A, N_DA, O_A, O_DA + vinaSH's S_A
# per halogen: (A, B, v) of the angle factor, angle cutoff, and the distance "good" values by θ band
HALOGEN = {"Cl": ((0.14, -0.016, 2.46), 140.0, (-0.25, -0.15, -0.15)),
           "Br": ((0.23, 0.15, 2.42), 120.0, (-0.45, -0.35, -0.25)),
           "I": ((0.46, 0.29, 2.23), 120.0, (-0.55, -0.45, -0.35))}
SULFUR_GOOD, SULFUR_THETA = -0.2, (140.0, 165.0)  # sulfur_bond(-0.2, 165, 0, 140)


def read_pdbqt(path, topology=False):
    """Atoms of a PDBQT (first MODEL only): coords (N,3) and AD types; with topology=True also each atom's
    rigid-fragment id and the BRANCH axis pairs (atom indices) of the torsion tree."""
    xyz, ad, frag, serial, axes = [], [], [], {}, []
    stack, next_frag = [0], 1
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if line.startswith("BRANCH"):
            axes.append(tuple(int(x) for x in line.split()[1:3]))
            stack.append(next_frag); next_frag += 1
        elif line.startswith("ENDBRANCH"):
            stack.pop()
        elif line.startswith(("ATOM", "HETATM")):
            serial[int(line[6:11])] = len(xyz)
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            ad.append(line[77:].strip())  # AD types can be 3 characters (CG0)
            if ad[-1] not in COVALENT:
                raise ValueError(f"{path}: AD type {ad[-1]!r} is not a Vina 1.2.7 type")
            frag.append(stack[-1])
    if topology:
        return np.array(xyz), ad, frag, [(serial[a], serial[b]) for a, b in axes]
    return np.array(xyz), ad


def element(t):
    if t.startswith("CG"):
        return "C"  # macrocycle closure carbons
    return {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}.get(t, t)


def bonds(xyz, ad, frag=None, axes=()):
    """Vina's model::assign_bonds: atoms that are not mobile relative to each other are bonded if
    r < 1.1 * (sum of covalent radii) and no atom fixed relative to both is closer to each of them than they
    are to each other. Mobility follows parse_pdbqt.cpp postprocess_branch: atoms of one fragment are fixed;
    for BRANCH a→b, both a and b are fixed relative to the child fragment (add_bonds), b is also inserted into
    the parent's range (fixed relative to the parent fragment), and a–b is the rotor."""
    n = len(ad)
    frag = np.zeros(n, int) if frag is None else np.asarray(frag)
    rng = frag.copy()
    for a, b in axes:
        rng[b] = frag[a]  # the child's axis atom is inserted into the parent's range (siblings share it)
    fixed = rng[:, None] == rng[None]
    for a, b in axes:
        child = rng == frag[b]  # the child's own range (without b)
        fixed[a, child] = fixed[child, a] = True
        fixed[b, child] = fixed[child, b] = True
    cov = np.array([COVALENT[t] for t in ad])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    cand = fixed & (d < 1.1 * (cov[:, None] + cov[None]))
    np.fill_diagonal(cand, False)
    out = [[] for _ in range(n)]
    for i, j in zip(*np.nonzero(np.triu(cand))):
        between = fixed[i] & fixed[j] & (d[i] < d[i, j]) & (d[j] < d[i, j])
        between[[i, j]] = False
        if not between.any():
            out[i].append(j); out[j].append(i)
    return [np.array(x, int) for x in out]


def angle(v1, v2):
    return np.degrees(np.arccos(np.clip(v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1)))


def slope_step(bad, good, x):
    if bad < good:
        return 0.0 if x <= bad else 1.0 if x >= good else (x - bad) / (good - bad)
    return 0.0 if x >= bad else 1.0 if x <= good else (x - bad) / (good - bad)


def donor_theta(i, acceptor_xyz, xyz, ad, nbrs):
    """C–X···A angle (halogen) or max C(ar)–S···A angle (sulfur) at donor atom i; 0 when undefined."""
    el = element(ad[i])
    if el in HALOGEN:
        carbons = [j for j in nbrs[i] if element(ad[j]) == "C"]
        return angle(xyz[i] - xyz[carbons[-1]], xyz[i] - acceptor_xyz) if carbons else 0.0
    if len(nbrs[i]) != 2:
        return 0.0
    return max(angle(xyz[i] - xyz[j], xyz[i] - acceptor_xyz) if ad[j] == "A" else 0.0 for j in nbrs[i])


def pair_terms(el, theta, r, acc_el):
    """Raw (Cl, Br, I, S) contributions of one donor–acceptor pair."""
    out = {"Cl": 0.0, "Br": 0.0, "I": 0.0, "S": 0.0}
    d = r - (XS_RADIUS[el] + XS_RADIUS[acc_el])
    if el in HALOGEN:
        (a, b, v), theta_min, goods = HALOGEN[el]
        good = goods[0] if theta > 165 else goods[1] if theta > 150 else goods[2]
        phi = max((a * np.cos(np.radians((180 - theta) * v)) + b) / (a + b), 0.0)
        phi = 0.0 if theta < theta_min else phi
        out[el] = slope_step(0.0, good, d) * phi
    else:
        out["S"] = slope_step(0.0, SULFUR_GOOD, d) * slope_step(*SULFUR_THETA, theta)
    return out


def intermolecular(receptor, ligand):
    """Raw intermolecular XB/SH terms {'Cl','Br','I','S'} for a ligand pose in a rigid receptor."""
    rxyz, rad = read_pdbqt(receptor)  # rigid receptor: one fragment
    lxyz, lad, lfrag, laxes = read_pdbqt(ligand, topology=True)
    rn, ln = bonds(rxyz, rad), bonds(lxyz, lad, lfrag, laxes)
    total = {"Cl": 0.0, "Br": 0.0, "I": 0.0, "S": 0.0}
    sides = ((lxyz, lad, ln, rxyz, rad), (rxyz, rad, rn, lxyz, lad))  # donor on ligand, donor on receptor
    for dxyz, dad, dn, axyz, aad in sides:
        donors = [i for i, t in enumerate(dad) if element(t) in HALOGEN or element(t) == "S"]
        acceptors = np.array([j for j, t in enumerate(aad) if t in ACCEPTOR], dtype=int)
        for i in donors:
            if acceptors.size == 0:
                continue
            r = np.linalg.norm(axyz[acceptors] - dxyz[i], axis=1)
            for j, rj in zip(acceptors[r < CUTOFF], r[r < CUTOFF]):
                if element(dad[i]) == "S" and element(aad[j]) == "S" and dxyz is rxyz:
                    continue  # S···S pair: counted once, with the ligand S as donor
                theta = donor_theta(i, axyz[j], dxyz, dad, dn)
                for k, val in pair_terms(element(dad[i]), theta, rj, element(aad[j])).items():
                    total[k] += val
    return total
