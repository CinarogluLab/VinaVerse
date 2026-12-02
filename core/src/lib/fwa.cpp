/*

   Fireworks algorithm global search, ported from FWAVina 1.0 — see fwa.h.
   Upstream behaviour kept on purpose (parity with the patched oracle) is marked "FWAVina:".

*/

#include <algorithm>
#include <cmath>

#include "coords.h"
#include "fwa.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "pso_family.h"

using pso_family::count_mutable_entities;
using pso_family::libc_rand;
using pso_family::metropolis;

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

namespace {

const int LENGTH = 54; // FWAVina: number of sparks for 9 fireworks (45 + 9), hard-coded

struct sort_type { int index; fl e; };
inline bool operator<(const sort_type& a, const sort_type& b) { return a.e < b.e; }

// FWAVina fwa_mutate.cpp
void mutate_orientation(conf& c, const model& m, fl amplitude, rng& generator) {
	if (count_mutable_entities(c) == 0) return;
	VINA_FOR_IN(i, c.ligands) {
		fl gr = m.gyration_radius(i);
		if (gr > epsilon_fl) {
			vec rotation = amplitude / gr * random_inside_sphere(generator);
			quaternion_increment(c.ligands[i].rigid.orientation, rotation);
		}
		return;
	}
}

void mutate_torsion(conf& c, rng& generator) {
	sz n = count_mutable_entities(c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int) - 2; // FWAVina: unsigned, so the position/orientation slots (0, 1) wrap and do nothing
	VINA_FOR_IN(i, c.ligands) {
		if (which < c.ligands[i].torsions.size()) { c.ligands[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= c.ligands[i].torsions.size();
	}
	VINA_FOR_IN(i, c.flex) {
		if (which < c.flex[i].torsions.size()) { c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= c.flex[i].torsions.size();
	}
}

void mutate_any(conf& c, const model& m, fl amplitude, rng& generator) { // Vina's mutate_conf
	sz n = count_mutable_entities(c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	VINA_FOR_IN(i, c.ligands) {
		if (which == 0) { c.ligands[i].rigid.position += amplitude * random_inside_sphere(generator); return; }
		--which;
		if (which == 0) {
			fl gr = m.gyration_radius(i);
			if (gr > epsilon_fl) {
				vec rotation = amplitude / gr * random_inside_sphere(generator);
				quaternion_increment(c.ligands[i].rigid.orientation, rotation);
			}
			return;
		}
		--which;
		if (which < c.ligands[i].torsions.size()) { c.ligands[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= c.ligands[i].torsions.size();
	}
	VINA_FOR_IN(i, c.flex) {
		if (which < c.flex[i].torsions.size()) { c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= c.flex[i].torsions.size();
	}
}

// FWAVina GetRandomArray with recipes/fwavina/seed-from-rng.patch: libc shuffle, reseeded from Vina's rng each call
void random_permutation(int arry[], int number, rng& generator, libc_rand& crand) {
	crand.srand(unsigned(generator()));
	for (int i = 0; i < number - 1; i++) {
		int32_t r;
		random_r(&crand.data, &r);
		const int k = r % (number - i) + i;
		std::swap(arry[i], arry[k]);
	}
}

} // namespace

// FWAVina fwa_search.cpp
void fireworks::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                           const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	VINA_CHECK(num_fireworks == 9); // checked in Vina::set_search_fwa
	vec authentic_v(1000, 1000, 1000);
	std::vector<output_type> Fwa;
	std::vector<sort_type> Esort; // FWAVina: never cleared, grows by LENGTH per generation
	int index[LENGTH];
	conf_size s = m.get_size();
	change g(s);
	output_type tmp(s, 0);
	const int num_fwa = int(num_fireworks);
	for (int y = 0; y < num_fwa; y++) {
		tmp.c.randomize(corner1, corner2, generator);
		Fwa.push_back(tmp);
	}
	fl best_e = max_fl;
	int evalcount = 0;
	quasi_newton eval_only, local;
	eval_only.max_steps = 0; // FWAVina: max_steps = 0 — evaluates the energy, no step taken
	local.max_steps = local_steps;
	libc_rand crand;
	double energy = 0;
	int count = 0;
	VINA_U_FOR(step, num_steps / 80) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		for (int y = 0; y < num_fwa; y++) {
			tmp = Fwa[y];
			output_type candidate = tmp;
			eval_only(m, p, ig, candidate, g, hunt_cap, evalcount);
			if (step == 0 || metropolis(tmp.e, candidate.e, temperature, generator))
				Fwa[y] = candidate;
		}
		std::sort(Fwa.begin(), Fwa.end());
		std::vector<output_type> Spark;
		for (int y = 0; y < num_fwa; y++) // sparks: fewer for worse fireworks; torsion / orientation by rank
			for (int j = 0; j < num_fwa - y; j++) {
				output_type candidate = Fwa[y];
				if (y <= 2 || (y < 6 && j >= (num_fwa - y) / 2))
					mutate_torsion(candidate.c, generator);
				else
					mutate_orientation(candidate.c, m, mutation_amplitude, generator);
				local(m, p, ig, candidate, g, hunt_cap, evalcount);
				Spark.push_back(candidate);
			}
		for (int y = 0; y < num_fwa; y++)
			Spark.push_back(Fwa[y]);
		for (int b = 0; b < LENGTH; b++) {
			index[b] = b;
			if (!fix_ranking) {
				sort_type sa = {b, Spark[b].e};
				Esort.push_back(sa);
			}
		}
		random_permutation(index, LENGTH, generator, crand);
		for (int b = 0; b < num_fwa; b++) // mutate num_fwa random sparks (index 0 excepted, as upstream)
			if (index[b] != 0) {
				output_type candidate = Spark[index[b]];
				mutate_any(candidate.c, m, mutation_amplitude, generator);
				eval_only(m, p, ig, candidate, g, hunt_cap, evalcount);
				Spark[index[b]] = candidate;
			}
		if (fix_ranking) {
			Esort.clear();
			Esort.reserve(LENGTH);
			for (int b = 0; b < LENGTH; b++)
				Esort.push_back({b, Spark[b].e});
		}
		std::sort(Esort.begin(), Esort.end());
		for (int y = 0; y < num_fwa; y++) {
			Fwa[y] = Spark[Esort[y].index];
			tmp = Fwa[y];
			if (tmp.e < best_e || out.size() < num_saved_mins) {
				local(m, p, ig, tmp, g, authentic_v, evalcount);
				m.set(tmp.c);
				tmp.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, tmp, min_rmsd, num_saved_mins);
				if (tmp.e < best_e) {
					best_e = tmp.e;
					Fwa[y] = tmp;
				}
			}
			// FWAVina stopping rule, checked per firework: 450 checks without a better best ends the search
			if (std::abs(best_e - energy) < 0.0001) {
				count += 1;
				if (count > 450) {
					step = num_steps; // FWAVina: also logs to F:\research\...\interation.txt (dropped)
					count = 0;
				}
			} else {
				energy = best_e;
				count = 0;
			}
		}
	}
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e);
}

namespace {
struct fwa_task {
	model m;
	output_container out;
	rng generator;
	fwa_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<fwa_task> fwa_task_container;

struct fwa_aux {
	const fireworks* fwa;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	fwa_aux(const fireworks* f_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_, const vec* c2_,
	        parallel_progress* pg_) : fwa(f_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_) {}
	void operator()(fwa_task& t) const {
		(*fwa)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

void parallel_fwa::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                              const vec& corner1, const vec& corner2, rng& generator,
                              std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	fwa_aux aux(&fwa, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	fwa_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new fwa_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<fwa_aux, fwa_task_container, fwa_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks)
		merge_output_containers(tasks[i].out, out, 2, fwa.num_saved_mins);
	out.sort();
}
