Copied unmodified from engines/vina_aco/example/ at commit ccbb3c7 (Apache-2.0):
- 1iep/: basic_docking/solution/1iep_{receptor,ligand}.pdbqt, 1iep_ligand.sdf → reference.sdf (upstream Vina example)
- 5s8i/: aco_docking/{receptor,ligand}.pdbqt, reference.sdf (PoseBusters complex)
box.json: center/size in Å, from 1iep_receptor.box.txt and aco_docking/box.txt.

scoring/ — score-only fixtures for the halogen-bond / sulfur σ-hole terms, made by `prepare_rcsb.py`
(RCSB crystal pose, Open Babel 3.1.1 receptor at pH 7.4, RDKit + Meeko 0.7.1 ligand, 22.5 Å box):
- 3dy7: `prepare_rcsb.py 3DY7 1CX A ATP MG` — MEK1 + iodinated inhibitor; the XBSF paper's worked example (I term 0.99014).
- 1zoe: `prepare_rcsb.py 1ZOE K25 A` — CK2 + K25 (Br); active Br term.
- 2xu1: `prepare_rcsb.py 2XU1 424 A` — cathepsin L + nitrile inhibitor (Cl); active Cl term.
- 1j91: `prepare_rcsb.py 1J91 TBS A` — CK2 + TBB; 4 Br but no Br reaches XBSF geometry: zero-term control.
- 3hs4: `prepare_rcsb.py 3HS4 AZM A ZN` — human carbonic anhydrase II + acetazolamide, with the catalytic Zn kept
  as a cofactor. The metalloprotein fixture for Lin_F9's metal bond term (docs/engines/lin_f9.md); the ligand's
  thiadiazole S sits 3.05 Å from the Zn, which is what showed that Mbond pairs with S as well as N/O.
- 5s8i_s: SYNTHETIC. `prepare_rcsb.py 5S8I 2LY A`, then the ligand rigidly moved 0.43 Å RMSD (seeded random
  search, rotation σ 6°, translation σ 0.25 Å) so its thiophene S···O contact is in the sulfur term's active
  range (S term 0.538). Not a native pose; use for score-only parity only.

carb/ — carbohydrate complexes for the Vina-Carb / GlycoTorch CHI terms:
- 2axm: GlycoTorch-Vina Tutorial (engines/GlycoTorchVina @ cc4f486, Apache-2.0): 2axm_Hs.pdbqt → receptor.pdbqt,
  2axm_ligand.pdbqt → ligand.pdbqt (heparin-like hexasaccharide, 22 torsions), box from Tutorial/config.conf.
- 2axm/glycotorch/: pose0-6.pdbqt are `vv_core --scoring glycotorch` docked poses of 2axm (seed 1, exhaustiveness 2,
  2026-10-27); chi_oracle.json holds the GlycoTorch-Vina oracle's eval_chi for those and the crystal pose,
  from an instrumented scratch copy (engines/ untouched). Used by tests/test_glycotorch.py.
- glycotorch_types/: synthetic 2axm variants (make.py, seed 42; rings re-puckered, O4 of SGN 2 moved, names swapped
  for 1-3) whose first linkage is each of the six GlycoTorch linkage types 2axm lacks; not chemistry, inputs only.
  chi_oracle.json: the instrumented oracle's eval_chi at (coeff 1, cutoff 0) and (2, 0.5) and its printed linkage
  classification, 2026-11-01. Used by tests/test_glycotorch.py.
- vinacarb_types/: synthetic 2axm variants (make.py, seed 42; SGN 2 names swapped for links 2/3/6, both rings rebuilt
  as ideal chairs, the branch oxygen and SGN 2's O4 moved) whose first linkage takes each Vina-Carb eval_chi branch
  2axm lacks, plus a missing-atom case; not chemistry, inputs only. chi_oracle.json: the instrumented Vina-Carb
  oracle's eval_chi at (coeff 1, cutoff 0) and (2, 0.5) and its linkage fields, for these and the 2axm ligand.
  bfmp_oracle.json: 402 ring geometries (make_bfmp.py, seed 7) and the oracle's BFMP class. 2026-11-01.
  Used by tests/test_vinacarb.py.
