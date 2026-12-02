/*

   AutoDock Koto global search (--search koto): L-SHADE differential evolution with an Adam gradient refinement
   of each generation's best trial, re-implemented against the Vina 1.2.7 API to reproduce the behaviour of
   github.com/codezhouj/Molecular_Docking
   @ b557711 (Koto/source: lshade.cpp, adam_cal.h, energy.h, parallel_mc.cpp). Ji, Zhou et al., IEEE Trans Evol
   Comput 27:1648 (2023), doi:10.1109/tevc.2022.3225632. Validated against the autodock_koto oracle (built with
   recipes/autodock_koto/use-seed.patch: upstream replaced --seed by auto_seed() in do_search).

   As Koto's main.cpp, the search evaluates energies on non_cache (explicit receptor atoms, slope 1e6), not on the
   precomputed grid. Deviation: Koto disables Vina's refinement after the search and keeps those energies; the core
   always refines and rescores (shared post-processing for every search). With --scoring ad4 (experimental; maps
   only, no receptor atoms) it searches on the AD4 grid. Upstream licence: none (engines.yaml).
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_KOTO_H
#define VINA_KOTO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct koto_lshade {
	int num_steps;      // generations (Koto default 800)
	fl min_rmsd;
	int max_evals = 0; // per-task soft evaluation limit (0 = unlimited)
	sz num_saved_mins;
	koto_lshade() : num_steps(800), min_rmsd(1.0), num_saved_mins(20) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_koto {
	koto_lshade ls;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_koto() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
