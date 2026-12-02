/*

   Grey wolf optimizer global search (--search gwo), re-implemented against the Vina 1.2.7 API to reproduce the
   behaviour of
   GWOVina 1.0 (github.com/NiBoyang/gwovina @ e9ef1f9; Wong & Siu, Chem Biol Drug Des 2020,
   doi:10.1111/cbdd.13764). Validated against the gwovina oracle (engines.yaml).

   No upstream code copied; see README, Licensing.
   Re-implemented to reproduce the behaviour of gwo.cpp / gwo_mutate.cpp / parallel_gwo.cpp, adapted to the 1.2.7 API
   (precalculate_byatom, quasi_newton evalcount). Not ported: the rotamer-library initial
   population for flexible side chains (GWOVina's --rotamer option).

   Upstream GWOVina: University of Macau, CBBio open-source license (non-commercial);
   see README, Licensing. Vina code: Apache License 2.0.

*/

#ifndef VINA_GWO_H
#define VINA_GWO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct grey_wolf_optimizer {
	static const unsigned max_steps = 100000; // GWOVina constant; the 2^count skip rule ends far earlier
	unsigned num_wolves;  // --num_wolves (GWOVina default 12)
	unsigned local_steps; // BFGS steps, (25 + movable atoms) / 3 as in GWOVina main.cpp
	int max_evals = 0;    // per-task soft evaluation limit (0 = unlimited)
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	grey_wolf_optimizer() : num_wolves(12), local_steps(0), hunt_cap(10, 10, 10),
		min_rmsd(1.0), num_saved_mins(50) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_gwo {
	grey_wolf_optimizer gwo;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_gwo() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
