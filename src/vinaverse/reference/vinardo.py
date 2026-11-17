"""NumPy reference for the Vinardo intermolecular terms (Quiroga & Villarreal, PLoS One 11:e0155183 (2016),
doi:10.1371/journal.pone.0155183), in its two upstream variants:

- "vina127": AutoDock Vina 1.2.7 (atom_constants.h xs_vinardo_vdw_radii): one radius per X-Score type.
- "smina":   smina's builtin vinardo (src/lib/builtinscoring.cpp vinardo_data, numbers only; smina is GPL): the
             same, except aromatic carbons (AD type A) have radius 1.9 Å and are always hydrophobic, also when
             bonded to a heteroatom, and sulfur typed SA is hydrophobic (smina's default Vina table has neither).

Terms and weights are the same in both (gauss w 0.8, repulsion, hydrophobic 0..2.5, h-bond -0.6..0, cutoff 8 Å;
weights -0.045, 0.8, -0.035, -0.6). Returns raw (unweighted) term sums over receptor x ligand heavy-atom pairs,
comparable to smina's "Term values, before weighting". X-Score typing as Vina's model::assign_types.
"""
import numpy as np

from vinaverse.reference.xbsh import bonds, element, read_pdbqt

CUTOFF = 8.0
WEIGHTS = {"gauss": -0.045, "repulsion": 0.8, "hydrophobic": -0.035, "hbond": -0.6}
RADIUS = {"C": 2.0, "N": 1.7, "O": 1.6, "S": 2.0, "P": 2.1, "F": 1.5, "Cl": 1.8, "Br": 2.0, "I": 2.2, "Si": 2.2,
          "At": 2.3, "Met": 1.2}  # Vina 1.2.7 xs_vinardo_vdw_radii
SKIP = {"W", "G0", "G1", "G2", "G3"}  # hydrated-ligand water and macrocycle closure dummies: no XS pair terms
METALS = {"Mg", "Mn", "Zn", "Ca", "Fe"}


def xs_types(xyz, ad, frag=None, axes=()):
    """Per heavy atom: (element key for RADIUS, hydrophobic, donor, acceptor, smina-hydrophobic flag: aromatic C
    or SA); None for H and SKIP types. frag/axes: the ligand's torsion tree, so atoms that move relative to each
    other are never bonded (as Vina's DISTANCE_VARIABLE pairs)."""
    nb = bonds(xyz, ad, frag, axes)
    out = []
    for i, t in enumerate(ad):
        el = element(t)
        if el == "H" or t in SKIP:
            out.append(None)
            continue
        hd = any(ad[j] == "HD" for j in nb[i])
        if el == "C":
            hetero = any(element(ad[j]) not in ("C", "H") for j in nb[i])
            out.append(("C", not hetero, False, False, t == "A"))
        elif el == "N":
            out.append(("N", False, hd, t == "NA", False))
        elif el == "O":
            out.append(("O", False, hd, t == "OA", False))  # Vina: acceptor only if AD OA / NA
        elif el in METALS:
            out.append(("Met", False, True, False, False))
        else:  # S, P, halogens
            out.append((el, el in ("F", "Cl", "Br", "I"), False, False, t == "SA"))
    return out


def _heavy(xyz, ad, variant, frag=None, axes=()):
    keep, r, hyd, don, acc = [], [], [], [], []
    for i, x in enumerate(xs_types(xyz, ad, frag, axes)):
        if x is None:
            continue
        el, h, d, a, smina_hyd = x
        keep.append(i)
        r.append(1.9 if (variant == "smina" and el == "C" and smina_hyd) else RADIUS[el])
        hyd.append(h or (variant == "smina" and smina_hyd))
        don.append(d); acc.append(a)
    return (xyz[keep].reshape(-1, 3), np.array(r, float), np.array(hyd, bool), np.array(don, bool),
            np.array(acc, bool))


def intermolecular(receptor, ligand, variant="vina127"):
    """Raw term sums {gauss, repulsion, hydrophobic, hbond} for the ligand pose against the receptor."""
    if variant not in ("vina127", "smina"):
        raise ValueError(variant)
    lx, lad, lfrag, laxes = read_pdbqt(ligand, topology=True)
    rx, rad = read_pdbqt(receptor)
    near = np.linalg.norm(rx[:, None] - lx[None], axis=-1).min(1) < CUTOFF + 3  # + margin for bond perception
    rx, rad = rx[near], [t for t, k in zip(rad, near) if k]
    lig = _heavy(lx, lad, variant, lfrag, laxes)
    rec = _heavy(rx, rad, variant)
    r = np.linalg.norm(rec[0][:, None] - lig[0][None], axis=-1)
    d = r - rec[1][:, None] - lig[1][None]
    on = r < CUTOFF
    hyd = rec[2][:, None] & lig[2][None]
    hb = (rec[3][:, None] & lig[4][None]) | (rec[4][:, None] & lig[3][None])
    terms = {
        "gauss": np.exp(-(d / 0.8) ** 2),
        "repulsion": np.where(d < 0, d * d, 0.0),
        "hydrophobic": np.where(hyd, np.clip(1 - d / 2.5, 0, 1), 0.0),
        "hbond": np.where(hb, np.clip(d / -0.6, 0, 1), 0.0),
    }
    return {k: float(v[on].sum()) for k, v in terms.items()}


def weighted(terms):
    return sum(WEIGHTS[k] * v for k, v in terms.items())
