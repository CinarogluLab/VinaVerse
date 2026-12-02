/*

   Random-drift particle swarm global search, ported from RDPSOVina — see rdpso.h.
   Upstream behaviour kept on purpose (parity with the patched oracle) is marked "RDPSOVina:".

*/

#include <cmath>
#include <cstdlib>

#include "coords.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "quasi_newton.h"
#include "quaternion.h"
#include "random.h"
#include "pso_family.h"
#include "rdpso.h"

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

using namespace pso_family;

namespace {

// RDPSOVina rdpso_mutate_conf1: drift every particle (phase 1)
void phase1(output_type& candidate, output_type& candidate_1, const model& m, rng& generator, libc_rand& crand,
            rd_swarm& s, const ctx& x, int step, int num_steps, int count) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	crand.srand(unsigned(generator())); // recipes/rdpsovina/seed-from-rng.patch (upstream: time(NULL))
	double alpha = (1 - 0.3) * (1 - step / (num_steps * 0.9));
	if (alpha < 0) alpha = 0;
	double beta = 1.5 - 0.3 * (step / (num_steps * 0.9));
	if (beta < 1) beta = 1;
	VINA_FOR_IN(i, candidate.c.ligands) { // a single ligand (checked in Vina::global_search)
		const int mc_par = random_int(0, int(s.particle.size()) - 1, generator);
		VINA_FOR_IN(y, s.particle) {
			s.load_current(candidate, y);
			const double isupdate = crand.uniform01();
			if (isupdate < 0.06 || s.particle[y].pbest_fit > 100) {
				x.full(x.tmp_m, x.p, x.ig, candidate, x.g, x.v, x.evalcount); // Lamarckian on the current pose
				s.store_current(y, candidate);
			} else
				candidate.e = x.eval(candidate);
			s.particle[y].current_fit = candidate.e;
			output_type tmp_2 = candidate;
			if (int(y) == mc_par && count < int(s.particle.size())) {
				s.load_pbest(candidate, y);
				candidate.e = s.particle[y].pbest_fit;
				markov(candidate, x.tmp_m, generator, x);
				if (candidate.e < tmp_2.e)
					tmp_2 = candidate;
				candidate_1 = tmp_2;
			}
			s.update_bests(y, tmp_2);
			const fl gr = m.gyration_radius(i);
			if (count < 50) {
				s.drift_position(y, alpha, beta);
				if (gr > epsilon_fl) s.drift_orientation(y, alpha, beta);
				VINA_FOR_IN(z, candidate.c.ligands[i].torsions) s.drift_torsion(y, z, alpha, beta);
			} else { // RDPSOVina: unsigned countdown — only the position or one torsion is drifted
				sz which1 = sz(which_int);
				if (which1 == 0) s.drift_position(y, alpha, beta);
				--which1;
				if (which1 == 0 && gr > epsilon_fl) s.drift_orientation(y, alpha, beta);
				--which1;
				if (which1 < candidate.c.ligands[i].torsions.size()) s.drift_torsion(y, which1, alpha, beta);
			}
		}
		return;
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

// RDPSOVina rdpso_mutate_conf2: Markov refinement of the 3 best personal bests (phase 2)
void phase2(output_type& candidate, output_type& candidate_1, const model& m, rng& generator, libc_rand& crand,
            rd_swarm& s, const ctx& x, int step, int num_steps, const std::vector<int>& index) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	crand.srand(unsigned(generator())); // seed-from-rng.patch; phase 2 itself draws no rand()
	const int par = random_int(0, 2, generator);
	VINA_FOR_IN(i, candidate.c.ligands) {
		for (int k = 0; k < 3; k++) {
			const int y = index[k];
			s.load_pbest(candidate, y);
			markov(candidate, m, generator, x); // RDPSOVina: tmp_m = m, untouched by the three refinements
			s.update_bests(y, candidate);
			if (y == par && step > 0.9 * num_steps) // RDPSOVina: a particle index compared with a rank
				candidate_1 = candidate;
		}
		if (step > num_steps - 10)
			s.copy_gbest_to(candidate_1);
		return;
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

} // namespace

// RDPSOVina rdpso_search.cpp
void random_drift_pso::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                  const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	vec authentic_v(1000, 1000, 1000);
	conf_size s = m.get_size();
	change g(s);
	output_type tmp(s, 0);
	tmp.c.randomize(corner1, corner2, generator);
	fl best_e = max_fl;
	int evalcount = 0;
	quasi_newton full, rough;
	full.max_steps = local_steps;
	rough.max_steps = (local_steps * 1) / 10; // RDPSOVina quasi_newton(..., shrink = 1)
	output_type tmp_rough = tmp;
	rd_swarm sw(num_particles, corner1, corner2, generator, tmp.c);
	model tmp_m = m;
	const ctx x = {tmp_m, p, ig, g, hunt_cap, full, rough, evalcount};
	libc_rand crand;

	double energy = 0;
	int count = 0, phrase = 1;
	std::vector<int> index(num_particles, 0);
	const int steps = int(num_steps);
	VINA_U_FOR(step, num_steps) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		output_type candidate = tmp_rough;
		output_type candidate_1 = tmp;
		if (phrase == 1)
			phase1(candidate, candidate_1, m, generator, crand, sw, x, int(step), steps, count);
		else
			phase2(candidate, candidate_1, m, generator, crand, sw, x, int(step), steps, index);
		tmp_rough = candidate;
		if (candidate_1.e < 0 && metropolis(tmp.e, candidate_1.e, temperature, generator)) {
			tmp = candidate_1;
			if (tmp.e < best_e || out.size() < num_saved_mins) {
				full(m, p, ig, tmp, g, authentic_v, evalcount);
				m.set(tmp.c);
				tmp.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, tmp, min_rmsd, num_saved_mins);
				if (tmp.e < best_e)
					best_e = tmp.e;
			}
		}
		// RDPSOVina phase switching: 100 stagnant steps → phase 2; back to phase 1 on renewed progress
		if (std::abs(sw.gbest_fit - energy) < 0.0001) {
			count += 1;
			if (phrase == 1 && count > 100) {
				sw.sort_by_pbest(index);
				phrase = 2;
			}
			if (phrase == 2 && count < 3) {
				phrase = 1;
				count = 0;
			}
		} else {
			energy = sw.gbest_fit;
			count = 0;
		}
		if (step > unsigned(int(num_steps * 0.9)))
			phrase = 2; // forced for the last 10% of steps
	}
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e);
}

namespace {
struct rdpso_task {
	model m;
	output_container out;
	rng generator;
	rdpso_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<rdpso_task> rdpso_task_container;

struct rdpso_aux {
	const random_drift_pso* rdpso;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	rdpso_aux(const random_drift_pso* r_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_, const vec* c2_,
	          parallel_progress* pg_) : rdpso(r_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_) {}
	void operator()(rdpso_task& t) const {
		(*rdpso)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

void parallel_rdpso::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                const vec& corner1, const vec& corner2, rng& generator,
                                std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	rdpso_aux aux(&rdpso, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	rdpso_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new rdpso_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<rdpso_aux, rdpso_task_container, rdpso_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks)
		merge_output_containers(tasks[i].out, out, 2, rdpso.num_saved_mins);
	out.sort();
}
