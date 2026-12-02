/*

   Random-drift particle swarm global search (--search rdpso), re-implemented against the Vina 1.2.7 API to
   reproduce the behaviour of RDPSOVina
   (github.com/li-jin-xing/RDPSOVina @ 3e17948; Li et al., J Comput Aided Mol Des 2022,
   doi:10.1007/s10822-022-00455-4). Validated against the rdpsovina oracle, which is built with
   recipes/rdpsovina/seed-from-rng.patch (libc rand() seeded from Vina's rng instead of the clock) and
   zero-init-arrays.patch; this port follows that patched behaviour.

   No upstream code copied; see README, Licensing.
   Re-implemented to reproduce the behaviour of rdpso.cpp / rdpso_mutate.cpp / rdpso_search.cpp /
   parallel_rdpso.cpp. Deviations:
   - the global best is per task instead of class statics (equivalent with cpu = 1, see pso.h);
   - libc rand() is reproduced per task with glibc's random_r (identical sequence, no shared state);
   - personal-best positions are zero where upstream reads uninitialised vec members (averages at step 0).
   Upstream licence: none (engines.yaml, license: NONE). Vina code: Apache-2.0.

*/

#ifndef VINA_RDPSO_H
#define VINA_RDPSO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct random_drift_pso {
	unsigned num_particles; // --num_particles (RDPSOVina default 12; at least 3: phase 2 refines the best 3)
	unsigned num_steps;     // Vina's MC step heuristic × ratio_steps (0.06), as RDPSOVina main.cpp
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	random_drift_pso() : num_particles(12), num_steps(150), local_steps(0), temperature(1.2), hunt_cap(10, 10, 10),
		min_rmsd(1.0), num_saved_mins(20) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_rdpso {
	random_drift_pso rdpso;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_rdpso() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
