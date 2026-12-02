/*

   Multi-swarm cooperative particle swarm global search (--search mpso), re-implemented against the Vina 1.2.7
   API to reproduce the behaviour of
   MPSOVina (github.com/li-jin-xing/MPSOVina @ 842b21f; Li et al., BMC Bioinformatics 2022,
   doi:10.1186/s12859-022-04711-0). Validated against the mpsovina oracle (built with seed-from-rng.patch and
   zero-init-arrays.patch; this port follows that patched behaviour).

   exhaustiveness - 1 "slave" swarms run chaotic PSO; the last task is the "master" swarm, which pulls the slaves'
   best poses into its particles every step. Upstream shares this through the task vector without a usable lock,
   which is only well-defined when tasks run one after another (cpu = 1); this port always runs them in that
   order, whatever --cpu says. Deviations: per-task state instead of statics; libc rand() reproduced per task
   (glibc random_r); torsion 0 only is exchanged, as upstream's sizeof(pointer) loop — skipped for rigid ligands,
   where upstream reads and writes past a zero-length array. Only --opt 1 (MPSOVina's default) is ported.
   Upstream licence: none (engines.yaml, license: NONE). Vina code: Apache-2.0.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_MPSO_H
#define VINA_MPSO_H

#include <functional>

#include "incrementable.h"
#include "model.h"

struct multi_swarm_pso {
	unsigned num_particles; // --num_particles (MPSOVina default 8)
	double c1, c2;          // MPSOVina defaults 1.0, 1.0
	unsigned num_steps;     // Vina's MC step heuristic × ratio_steps (0.06), as MPSOVina main.cpp
	unsigned local_steps;   // (25 + movable atoms) / 3
	int max_evals = 0;      // per-task soft evaluation limit (0 = unlimited)
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	multi_swarm_pso() : num_particles(8), c1(1.0), c2(1.0), num_steps(150), local_steps(0), temperature(1.2),
		hunt_cap(10, 10, 10), min_rmsd(1.0), num_saved_mins(20) {}
};

struct parallel_mpso {
	multi_swarm_pso mpso;
	sz num_tasks; // ≥ 2: one master + slaves
	bool display_progress;
	parallel_mpso() : num_tasks(8), display_progress(true) {}
	void operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
	                const vec& corner1, const vec& corner2, rng& generator,
	                std::function<void(double)>* progress_callback) const;
};

#endif
