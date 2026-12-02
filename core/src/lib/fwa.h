/*

   Fireworks algorithm global search (--search fwa), re-implemented against the Vina 1.2.7 API to reproduce the
   behaviour of FWAVina 1.0
   (github.com/eddyblue/FWAVina @ 3f960e5; Li et al., Comput Biol Chem 2020, doi:10.1016/j.compbiolchem.2020.107363).
   Validated against the fwavina oracle, built with recipes/fwavina/seed-from-rng.patch (the libc shuffle seeded
   from Vina's rng instead of the clock); this port follows that patched behaviour.

   No upstream code copied; see README, Licensing.
   Re-implemented to reproduce the behaviour of fwa_search.cpp / fwa_mutate.cpp / parallel_fwa.cpp. Upstream
   quirks kept: the Esort list
   grows by 54 entries per step and is never cleared (stale indices pick the next fireworks); the spark count is
   hard-coded to 54, so exactly 9 fireworks are supported. Deviations: the convergence log written to
   "F:\research\...\interation.txt" is dropped; libc rand() is reproduced per task (glibc random_r).
   Upstream licence: none (engines.yaml, license: NONE). Vina code: Apache-2.0.

*/

#ifndef VINA_FWA_H
#define VINA_FWA_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct fireworks {
	unsigned num_fireworks; // FWAVina --num_firework; must be 9 (54 sparks hard-coded upstream)
	unsigned num_steps;     // Vina's MC step heuristic; the search runs num_steps / 80 generations
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	fl mutation_amplitude;
	bool fix_ranking;       // --search fwa_fixed (experimental): generation-local spark ranking after mutation
	fireworks() : num_fireworks(9), num_steps(2500), local_steps(0), temperature(1.2), hunt_cap(10, 10, 10),
		min_rmsd(1.0), num_saved_mins(20), mutation_amplitude(2), fix_ranking(false) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_fwa {
	fireworks fwa;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_fwa() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
