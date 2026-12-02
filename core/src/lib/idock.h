/*

   idock Monte Carlo + BFGS global search (--search idock), re-implemented against the Vina 1.2.7 API to
   reproduce the behaviour of idock
   (github.com/gloglita/idock @ 3e9bcb6, src/ligand.cpp bfgs() and src/main.cpp). Validated against the idock oracle.

   Each task: a random conformation (position center ± box span, normalised random quaternion, torsions in
   [-1, 1) rad), then `num_generations` rounds of a uniform ±1 Å position kick, a BFGS local search with a Wolfe line
   search (5 step sizes, ×0.1) and greedy acceptance. Every task returns its best pose; poses are sorted and
   clustered at 2 Å heavy-atom RMSD against all better poses (idock main.cpp).
   Searches on the core's Vina scoring. Deviations from idock, which scores with its own float re-implementation:
   trilinear grid interpolation at the core's spacing (idock: nearest lower grid corner at 0.15625 Å, forward-
   difference gradients), Vina's out-of-box slope penalty (idock: +10 kcal/mol per heavy atom outside the box),
   double precision, and the box span rounded to the core's grid (idock rounds to its 0.15625 Å granularity).
   Kept from idock: mt19937_64 seeding (one master stream, one seed per task), float uniform draws, only "active"
   torsions are searched (a leaf branch with one heavy atom, e.g. -OH, stays at its input angle), stale gradients
   when a conformation is refused by the energy upper bound.
   Upstream licence: Apache-2.0.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_IDOCK_H
#define VINA_IDOCK_H

#include <cstdint>
#include <functional>

#include "model.h"

struct idock_mc {
	unsigned num_generations; // idock --generations (default 100)
	int max_evals = 0;        // per-task soft evaluation limit (0 = unlimited)
	idock_mc() : num_generations(100) {}

	// One Monte Carlo task: the best pose found from the task's seed.
	output_type operator()(model& m, const precalculate_byatom& p, const igrid& ig, const vec& corner1,
	                       const vec& corner2, std::uint64_t seed) const;
};

// idock main.cpp: results sorted by energy and clustered at 2 Å heavy-atom RMSD against every better result; at most
// num_saved_mins appended to out (also applied to GPU idock results, vina.cpp)
void idock_cluster(std::vector<const output_type*>& results, output_container& out, sz num_saved_mins);

struct parallel_idock {
	idock_mc mc;
	sz num_tasks;            // idock --tasks (default 2048)
	sz num_threads;
	sz num_saved_mins;       // idock --max_conformations
	std::uint64_t seed;      // idock --seed: seeds the master mt19937_64 that draws one seed per task
	bool display_progress;
	parallel_idock() : num_tasks(2048), num_threads(1), num_saved_mins(9), seed(0), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, std::function<void(double)>* progress_callback) const;
};

#endif
