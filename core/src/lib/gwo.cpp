/*

   Grey wolf optimizer global search, ported from GWOVina 1.0 — see gwo.h for provenance.
   Upstream quirks are kept on purpose (parity with the gwovina oracle) and marked "GWOVina:".

*/

#include <cmath>
#include <queue>

#include "coords.h"
#include "gwo.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "quasi_newton.h"
#include "quaternion.h"
#include "random.h"

sz count_mutable_entities(const conf& c); // mutate.cpp
void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

namespace {

// GWOVina quaternion.cpp: rotation vector scaled by f, as a quaternion
qt my_angle_to_quaternion(const vec& rotation, float f) {
	fl angle = rotation.norm();
	if (angle > epsilon_fl) {
		vec axis = (1 / angle) * rotation;
		return angle_to_quaternion(axis, f * angle);
	}
	return qt_identity;
}

// GWOVina gwo_mutate.cpp: gwo_mutate_conf_team2 — move wolf `position` towards each leader, then average
void move_towards_leaders(std::vector<output_type>& populations, int position,
                          const std::vector<output_type>& leaders, float a, rng& generator) {
	sz mutable_entities_num = count_mutable_entities(populations[position].c);
	if (mutable_entities_num == 0) return;
	int which_int = random_int(0, int(mutable_entities_num - 1), generator); // GWOVina: drawn but unused
	VINA_CHECK(which_int >= 0);

	const output_type mutating_candidate = populations[position];
	std::vector<output_type> movements;
	VINA_FOR_IN(i, leaders) {
		fl A, C, r1, r2;
		output_type D = mutating_candidate;
		output_type X = mutating_candidate;
		const rigid_conf& lead = leaders[i].c.ligands[0].rigid;
		const rigid_conf& cur = mutating_candidate.c.ligands[0].rigid;
		// position
		r1 = random_fl(0.0, 1.0, generator);
		r2 = random_fl(0.0, 1.0, generator);
		A = 2 * a * r1 - a;
		C = 2 * r2;
		D.c.ligands[0].rigid.position = C * lead.position - cur.position;
		VINA_FOR(k, 3) D.c.ligands[0].rigid.position[k] = std::abs(D.c.ligands[0].rigid.position[k]);
		X.c.ligands[0].rigid.position = lead.position - A * D.c.ligands[0].rigid.position;
		// orientation
		r1 = random_fl(0.0, 1.0, generator);
		r2 = random_fl(0.0, 1.0, generator);
		A = 2 * a * r1 - a;
		C = 2 * r2;
		vec rotation = quaternion_to_angle(lead.orientation);
		vec D_rotation = quaternion_difference(my_angle_to_quaternion(rotation, C), cur.orientation);
		vec X_rotation = quaternion_difference(lead.orientation, my_angle_to_quaternion(D_rotation, A));
		X.c.ligands[0].rigid.orientation = angle_to_quaternion(X_rotation);
		// ligand torsions
		VINA_FOR_IN(j, mutating_candidate.c.ligands[0].torsions) {
			r1 = random_fl(0.0, 1.0, generator);
			r2 = random_fl(0.0, 1.0, generator);
			A = 2 * a * r1 - a;
			C = 2 * r2;
			D.c.ligands[0].torsions[j] = std::abs(C * leaders[i].c.ligands[0].torsions[j] - mutating_candidate.c.ligands[0].torsions[j]);
			X.c.ligands[0].torsions[j] = leaders[i].c.ligands[0].torsions[j] - A * D.c.ligands[0].torsions[j];
		}
		// flexible side-chain torsions
		VINA_FOR_IN(j, mutating_candidate.c.flex) {
			VINA_FOR_IN(k, mutating_candidate.c.flex[j].torsions) {
				r1 = random_fl(0.0, 1.0, generator);
				r2 = random_fl(0.0, 1.0, generator);
				A = 2 * a * r1 - a;
				C = 2 * r2;
				D.c.flex[j].torsions[k] = std::abs(C * leaders[i].c.flex[j].torsions[k] - mutating_candidate.c.flex[j].torsions[k]);
				X.c.flex[j].torsions[k] = leaders[i].c.flex[j].torsions[k] - A * D.c.flex[j].torsions[k];
			}
		}
		movements.push_back(X);
	}
	// Average over leaders. GWOVina: the orientation average is computed with 1/movements.size()
	// (integer division = 0) and then discarded, so the result keeps movements[0]'s orientation.
	output_type sum = movements[0];
	for (sz i = 1; i < movements.size(); i++) {
		sum.c.ligands[0].rigid.position = sum.c.ligands[0].rigid.position + movements[i].c.ligands[0].rigid.position;
		VINA_FOR_IN(j, mutating_candidate.c.ligands[0].torsions)
			sum.c.ligands[0].torsions[j] = sum.c.ligands[0].torsions[j] + movements[i].c.ligands[0].torsions[j];
		VINA_FOR_IN(j, mutating_candidate.c.flex)
			VINA_FOR_IN(k, mutating_candidate.c.flex[j].torsions)
				sum.c.flex[j].torsions[k] = sum.c.flex[j].torsions[k] + movements[i].c.flex[j].torsions[k];
	}
	sum.c.ligands[0].rigid.position = (1.0 / movements.size()) * sum.c.ligands[0].rigid.position; // 1.2.7 has fl*vec only
	VINA_FOR_IN(j, mutating_candidate.c.ligands[0].torsions)
		sum.c.ligands[0].torsions[j] = sum.c.ligands[0].torsions[j] / movements.size();
	VINA_FOR_IN(j, mutating_candidate.c.flex)
		VINA_FOR_IN(k, mutating_candidate.c.flex[j].torsions)
			sum.c.flex[j].torsions[k] = sum.c.flex[j].torsions[k] / movements.size();
	populations[position] = sum;
}

} // namespace

// GWOVina gwo.cpp: grey_wolf_optimizer::operator(), rigid-receptor / no-rotamer-library path
void grey_wolf_optimizer::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                     const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	vec authentic_v(1000, 1000, 1000);
	conf_size s = m.get_size();
	change g(s);
	int evalcount = 0;
	quasi_newton quasi_newton_par;
	quasi_newton_par.max_steps = local_steps;
	const int num_leaders = 3;

	std::vector<output_type> populations, p_best;
	VINA_FOR(i, num_wolves) {
		output_type tmp(s, 0);
		tmp.c.randomize(corner1, corner2, generator);
		quasi_newton_par(m, p, ig, tmp, g, authentic_v, evalcount);
		populations.push_back(tmp);
		p_best.push_back(tmp);
	}

	// max-heap of (energy, index): popping the top keeps the num_leaders lowest energies
	std::priority_queue<std::pair<float, int> > best_team;
	VINA_FOR_IN(i, populations)
		best_team.push(std::make_pair(populations[i].e, int(i)));
	while (best_team.size() > sz(num_leaders))
		best_team.pop();

	int count = 0;
	bool first = true;
	VINA_U_FOR(step, max_steps) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		fl a = 2.0 * (1 - ((double) step / (double) max_steps));

		std::vector<output_type> new_populations = populations;
		VINA_FOR_IN(i, new_populations) {
			fl r = random_fl(0, 1, generator);
			if (r > 0.2) {
				// GWOVina: leaders are looked up by index in new_populations, which this loop is updating
				std::vector<output_type> leaders;
				std::priority_queue<std::pair<float, int> > best_team_tmp = best_team;
				while (best_team_tmp.size() > 0) {
					leaders.push_back(new_populations[best_team_tmp.top().second]);
					best_team_tmp.pop();
				}
				move_towards_leaders(new_populations, int(i), leaders, float(a), generator);
			} else {
				output_type candidate = new_populations[i];
				float F = random_fl(0, 0.2, generator);
				candidate.c.ligands[0].rigid.position += F * random_inside_sphere(generator);
				fl gr = m.gyration_radius(0);
				F = random_fl(0, 0.2, generator);
				if (gr > epsilon_fl) {
					vec rotation = F / gr * random_inside_sphere(generator);
					quaternion_increment(candidate.c.ligands[0].rigid.orientation, rotation);
				}
				VINA_FOR_IN(j, candidate.c.ligands[0].torsions) {
					F = random_fl(0, 0.2, generator);
					candidate.c.ligands[0].torsions[j] += F * random_fl(-pi, pi, generator);
				}
				VINA_FOR_IN(j, candidate.c.flex)
					VINA_FOR_IN(k, candidate.c.flex[j].torsions) {
						F = random_fl(0, 0.2, generator);
						candidate.c.flex[j].torsions[k] += F * random_fl(-pi, pi, generator);
					}
				new_populations[i] = candidate;
			}
			quasi_newton_par(m, p, ig, new_populations[i], g, hunt_cap, evalcount);
			best_team.push(std::make_pair(new_populations[i].e, int(i)));
			best_team.pop();
		}

		bool better = false;
		VINA_FOR_IN(i, new_populations) {
			if (new_populations[i].e - p_best[i].e < -0.0001) {
				better = true;
				p_best[i] = new_populations[i];
				count = 0;
				output_type tmp = new_populations[i];
				m.set(tmp.c);
				tmp.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, tmp, min_rmsd, num_saved_mins);
			}
		}
		// GWOVina stopping rule: skip 2^count - 1 steps per stagnant generation; restart the count once at half way
		if (!better) {
			count++;
			step = step + (int) std::pow(2.0, count) - 1;
		}
		if (step > max_steps / 2 && first) {
			first = false;
			count = 0;
			step = max_steps / 2;
		}
		populations = p_best;
	}
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e);
}

// GWOVina parallel_gwo.cpp, with the 1.2.7 progress callback
namespace {
struct gwo_task {
	model m;
	output_container out;
	rng generator;
	gwo_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<gwo_task> gwo_task_container;

struct gwo_aux {
	const grey_wolf_optimizer* gwo;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	gwo_aux(const grey_wolf_optimizer* gwo_, const precalculate_byatom* p_, const igrid* ig_, const vec* corner1_,
	        const vec* corner2_, parallel_progress* pg_)
		: gwo(gwo_), p(p_), ig(ig_), corner1(corner1_), corner2(corner2_), pg(pg_) {}
	// progress counts finished tasks: the 2^count skip rule makes per-step progress never reach 100%
	void operator()(gwo_task& t) const {
		(*gwo)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

void parallel_gwo::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                              const vec& corner1, const vec& corner2, rng& generator,
                              std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	gwo_aux aux(&gwo, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	gwo_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new gwo_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<gwo_aux, gwo_task_container, gwo_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks) // GWOVina merges task outputs with min_rmsd = 2, like parallel_mc
		merge_output_containers(tasks[i].out, out, 2, gwo.num_saved_mins);
	out.sort();
}
