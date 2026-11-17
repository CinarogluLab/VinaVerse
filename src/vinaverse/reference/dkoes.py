"""NumPy reference for smina's dkoes_scoring and dkoes_fast (Koes et al., J Chem Inf Model 53:1893 (2013),
doi:10.1021/ci300604z). Weights and term parameters from smina's src/lib/builtinscoring.cpp (numbers only; smina
is GPL); term forms are Vina 1.1.2's (Apache-2.0, everything.cpp): vdw(i=4, j=8, s=0, cap 100), non_dir_h_bond
(g=-0.7, b=0), ad4_solvation(σ=3.6, s/q=0.01097, charge-dependent), num_tors_sqr, constant_term; cutoff 8 Å.

Raw (unweighted) intermolecular sums over receptor x ligand heavy-atom pairs, comparable to smina's "Term values,
before weighting". vdw and h-bond use X-Score types and Vina radii; desolvation uses each atom's AD type
(solvation, volume) and PDBQT charge:
  ((s_a + k|q_a|) V_b + (s_b + k|q_b|) V_a) exp(-r² / (2σ)²).
"""
import numpy as np

from vinaverse.reference.vinardo import CUTOFF, read_pdbqt, xs_types

XS_RADIUS = {"C": 1.9, "N": 1.8, "O": 1.7, "S": 2.0, "P": 2.1, "F": 1.5, "Cl": 1.8, "Br": 2.0, "I": 2.2, "Si": 2.2,
             "At": 2.3, "Met": 1.2}  # Vina xs_vdw_radii
# Vina atom_kind_data (AD4 parameters): AD type -> (solvation, volume)
AD = {"C": (-0.00143, 33.51030), "A": (-0.00052, 33.51030), "N": (-0.00162, 22.44930), "O": (-0.00251, 17.15730),
      "P": (-0.00110, 38.79240), "S": (-0.00214, 33.51030), "F": (-0.00110, 15.44800), "I": (-0.00110, 55.05850),
      "NA": (-0.00162, 22.44930), "OA": (-0.00251, 17.15730), "SA": (-0.00214, 33.51030), "Mg": (-0.00110, 1.56000),
      "Mn": (-0.00110, 2.14000), "Zn": (-0.00110, 1.70000), "Ca": (-0.00110, 2.77000), "Fe": (-0.00110, 1.84000),
      "Cl": (-0.00110, 35.82350), "Br": (-0.00110, 42.56610)}
SIGMA, SOLV_Q = 3.6, 0.01097
WEIGHTS = {"dkoes_scoring": {"vdw": 0.009900, "hbond": -0.153055, "desolvation": 0.048934, "num_tors_sqr": 0.317267,
                             "constant": -2.469020},
           "dkoes_fast": {"vdw": 0.008962, "hbond": 0.387739, "num_tors_sqr": 0.285035, "constant": -2.467357}}


def _charges(path):
    out = []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")):
            out.append(float(line[70:76]))
    return np.array(out)


def _heavy(path, topology):
    if topology:
        xyz, ad, frag, axes = read_pdbqt(path, topology=True)
        types = xs_types(xyz, ad, frag, axes)
    else:
        xyz, ad = read_pdbqt(path)
        types = xs_types(xyz, ad)
    q = _charges(path)
    keep = [i for i, t in enumerate(types) if t is not None]
    t = [types[i] for i in keep]
    return (xyz[keep].reshape(-1, 3), np.array([XS_RADIUS[x[0]] for x in t], float),
            np.array([x[2] for x in t], bool), np.array([x[3] for x in t], bool),
            np.array([AD[ad[i]][0] for i in keep], float), np.array([AD[ad[i]][1] for i in keep], float), q[keep])


def intermolecular(receptor, ligand):
    """Raw term sums {vdw, hbond, desolvation} of the ligand pose against the receptor."""
    lig = _heavy(ligand, True)
    rec = _heavy(receptor, False)
    near = np.linalg.norm(rec[0][:, None] - lig[0][None], axis=-1).min(1) < CUTOFF if len(lig[0]) else np.zeros(len(rec[0]), bool)
    rec = tuple(a[near] for a in rec)
    r = np.linalg.norm(rec[0][:, None] - lig[0][None], axis=-1)
    on = r < CUTOFF
    d0 = rec[1][:, None] + lig[1][None]
    with np.errstate(divide="ignore"):
        vdw = np.minimum(100.0, -2 * d0 ** 4 / r ** 4 + d0 ** 8 / r ** 8)  # find_vdw_coefficients<4,8>, depth 1
    vdw = np.where(r ** 4 > np.finfo(float).eps, vdw, 100.0)
    hb = (rec[2][:, None] & lig[3][None]) | (rec[3][:, None] & lig[2][None])
    hbond = np.where(hb, np.clip((r - d0) / -0.7, 0, 1), 0.0)  # slope_step(bad 0, good -0.7)
    solv = ((lig[4][None] + SOLV_Q * np.abs(lig[6][None])) * rec[5][:, None]
            + (rec[4][:, None] + SOLV_Q * np.abs(rec[6][:, None])) * lig[5][None]) * np.exp(-(r / (2 * SIGMA)) ** 2)
    return {"vdw": float(vdw[on].sum()), "hbond": float(hbond[on].sum()), "desolvation": float(solv[on].sum())}


def affinity(terms, num_tors, function="dkoes_scoring"):
    """smina's score: linear in the raw terms; num_tors_sqr's raw value is N² / 50, constant_term's is 1."""
    w = WEIGHTS[function]
    raw = dict(terms, num_tors_sqr=num_tors ** 2 / 50, constant=1.0)
    return sum(w[k] * raw[k] for k in w)
