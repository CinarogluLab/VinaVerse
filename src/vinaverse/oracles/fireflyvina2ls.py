"""Phase 0 CPU oracle: FireflyVina2LS 1.0 (firefly algorithm on the PSOVina2LS framework; --num_fireflies 16,
beta 1, gamma 1, alpha 0.9; undocumented defaults: clustering 1, cluster_num 3, levy_flight, chaos, elite on).

With clustering 1 it writes three files: <out>_1.pdbqt from the swarm's global best (read here), _2 and _3
from the best fireflies of the two other k-means clusters.

Known upstream bug: on flexible ligands it often aborts with "internal error ... model.cpp(804)" while reporting
the cluster containers (poses never given a real energy, NaN RMSD), after <out>_1.pdbqt is complete. That
abort is accepted (and recorded in the provenance) only when _1 holds a full MODEL ... ENDMDL block."""
from vinaverse.oracles import _vina_cli


def dock(receptor, ligand, center, size, *, seed, exhaustiveness=8):
    return _vina_cli.dock("fireflyvina2ls", "fireflyvina2ls", receptor, ligand, center, size, seed=seed, scoring="vina",
                          search={"exhaustiveness": exhaustiveness}, args=["--exhaustiveness", exhaustiveness],
                          out_suffix="_1.pdbqt", known_abort=_cluster_abort)


def _cluster_abort(proc):
    return "model.cpp(804)" in proc.stdout + proc.stderr
