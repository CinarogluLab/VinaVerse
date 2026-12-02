/*

   Firefly algorithm global search (--search firefly), re-implemented against the Vina 1.2.7 API to reproduce
   the behaviour of FireflyVina2LS 1.0
   (github.com/MarcusAo/FireflyVina2LS @ 488752f: firefly.cpp, firefly_mutate.cpp, firefly_search.cpp,
   kmeans.cpp, parallel_firefly.cpp, main.cpp). Ao & Siu, ICBBT 2020. Validated against the fireflyvina2ls
   oracle (unmodified). Built on the PSOVina2LS framework: each step moves the whole swarm along one entity
   (position or orientation), with a two-stage local search (rough = local_steps * 5 / 10, then full).

   Upstream behaviour kept on purpose (marked "FireflyVina:" in firefly.cpp), with the defaults of its main.cpp
   (clustering 1, cluster_num 3, levy_flight 1, chaos 1, elite 1 — not in its README):
   - torsion moves never run: the torsion branch of firefly_mutate_conf sits inside the orientation branch's
     `if (which == 0)`, where the unsigned `which` has wrapped; a step that picks a torsion changes nothing;
   - three Metropolis chains: 1 follows the swarm best (the docking result), 2 and 3 the best fireflies of the two
     other k-means clusters of the swarm's energies. Chains 2 and 3 are run (they draw random numbers and set the
     search model, whose gyration radius scales orientation moves) but their poses are not output (upstream
     writes them to <out>_2.pdbqt and <out>_3.pdbqt);
   - k-means draws its initial centres with libc rand(), never seeded (glibc seed 1) and shared by all tasks;
   - out-of-box fireflies are re-randomised with a copy of the task generator taken when the swarm is built;
   - search-time redundancy threshold min_rmsd = 1e-6 and 200 saved minima per task (main.cpp).
   --search firefly_fixed (EXPERIMENTAL, maintainer 2026-10-26) changes only that: the torsion branch is moved to
   the ligand level, as PSOVina2LS's pso_mutate, so torsion picks move the swarm along that torsion (upstream's
   own moveFireflyTorsion / moveFireflyTorsionRandomly and elite loop). It has no oracle.
   Deviations: per-task swarm state instead of class statics (equivalent with cpu = 1: every task resets the
   swarm best before reading it); one shared rand() stream behind a mutex (with cpu > 1 its order follows the
   threads, as upstream's rand()); where upstream has undefined behaviour in k-means (see firefly.cpp) the port
   takes the value upstream reads in practice. Output poses are post-processed by Vina 1.2.7 (min_rmsd from
   --min_rmsd), not FireflyVina's 1.1.2 refinement and 1e-6 final redundancy filter.
   Upstream FireflyVina2LS: University of Macau, CBBio open-source license (non-commercial);
   see README, Licensing. Vina: Apache-2.0.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_FIREFLY_H
#define VINA_FIREFLY_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct firefly_rand; // libc rand() stream shared by all tasks (firefly.cpp)

struct firefly_search {
	int num_fireflies;      // --num_fireflies (16)
	double gamma, beta, alpha; // absorption 1, attractiveness 1, randomisation 0.9
	double mu1, mu2, lambda;   // chaotic maps 4, 4; Levy exponent 1.5
	unsigned num_steps;     // Vina's MC step heuristic, as FireflyVina main.cpp
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	bool fix_torsions;      // --search firefly_fixed (experimental): torsion moves reachable; no oracle
	firefly_search() : num_fireflies(16), gamma(1), beta(1), alpha(0.9), mu1(4), mu2(4), lambda(1.5),
		num_steps(2500), local_steps(0), temperature(1.2), hunt_cap(10, 10, 10), min_rmsd(0.000001),
		num_saved_mins(200), fix_torsions(false) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator,
	                firefly_rand& crand) const;
};

struct parallel_firefly {
	firefly_search firefly;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_firefly() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
