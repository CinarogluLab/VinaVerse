/*

   Multi-species particle swarm global search (--search empso), re-implemented against the Vina 1.2.7 API to
   reproduce the behaviour of EMPSOVina
   (github.com/li-jin-xing/EMPSOVina @ c2af774). Validated against the empsovina oracle (built with
   seed-from-rng.patch and zero-init-arrays.patch; this port follows that patched behaviour).

   The swarm is split into four species by particle index: QPSO (first 2/12), random-drift PSO (to 6/12), social
   learning (to 8/12) and chaotic PSO (rest). Each particle gets a rough then a full local search with a Markov
   burst feeding the output; the search stops after `struggle` steps without a change of the swarm best.
   Orientation means use Eigen's float eigensolver, built against Eigen 3.3.9 like the oracle.
   Deviations: per-task state instead of statics (equivalent with cpu = 1); libc rand() reproduced per task
   (glibc random_r); personal-best positions zero where upstream reads uninitialised vec members.
   Upstream licence: none (engines.yaml, license: NONE). Vina code: Apache-2.0.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_EMPSO_H
#define VINA_EMPSO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct multi_species_pso {
	unsigned num_particles; // --num_particles (EMPSOVina default 8; social-learning species of at most 8)
	int struggle;           // stop after this many steps with an unchanged swarm best (default 30)
	double c1, c2;          // 0.99, 0.99 (EMPSOVina's --w is unused upstream)
	unsigned num_steps;     // Vina's MC step heuristic
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	fl mutation_amplitude;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;      // EMPSOVina: num_modes
	multi_species_pso() : num_particles(8), struggle(30), c1(0.99), c2(0.99), num_steps(2500), local_steps(0),
		temperature(1.2), mutation_amplitude(2), hunt_cap(10, 10, 10), min_rmsd(1.0), num_saved_mins(9) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_empso {
	multi_species_pso empso;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_empso() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
