/*

   Particle swarm optimisation global search (--search pso | pso2ls), re-implemented against the Vina 1.2.7 API
   to reproduce the behaviour of
   PSOVina 1.1 (pso) and PSOVina2LS 1.1 (pso2ls; two-stage local search), sourceforge.net/projects/psovina
   (tarballs sha256-pinned in engines.yaml). Ng, Fong & Siu, J Bioinform Comput Biol 2015,
   doi:10.1142/S0219720015410073; Tai, Lin & Siu, IEEE CEC 2016, doi:10.1109/CEC.2016.7743869.
   Validated against the psovina / psovina2ls oracles.

   No upstream code copied; see README, Licensing.
   Re-implemented to reproduce the behaviour of pso.cpp / pso_mutate.cpp / pso_search.cpp / parallel_pso.cpp,
   adapted to the 1.2.7 API.
   Deviation: upstream keeps the global best in class statics shared by all tasks (a data race with cpu > 1);
   here it is per task. With cpu = 1 this is equivalent: each task's init resets gbest_fit and its first
   evaluated particle overwrites every gbest field before any is read.

   Upstream PSOVina / PSOVina2LS: University of Macau, CBBio open-source license (non-commercial);
   see README, Licensing. Vina: Apache-2.0.

*/

#ifndef VINA_PSO_H
#define VINA_PSO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct particle_swarm {
	unsigned num_particles; // --num_particles (8)
	double w, c1, c2;       // pso: 0.72984, 1.4962, 1.4962; pso2ls: 0.36, 0.99, 0.99
	bool two_stage;         // PSOVina2LS: rough (1/10 steps) then full local search, Metropolis on the swarm best
	unsigned num_steps;     // Vina's MC step heuristic, as PSOVina main.cpp
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	particle_swarm() : num_particles(8), w(0.72984), c1(1.4962), c2(1.4962), two_stage(false), num_steps(2500),
		local_steps(0), temperature(1.2), hunt_cap(10, 10, 10), min_rmsd(1.0), num_saved_mins(20) {}

	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const;
};

struct parallel_pso {
	particle_swarm pso;
	sz num_tasks;
	sz num_threads;
	bool display_progress;
	parallel_pso() : num_tasks(8), num_threads(1), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
