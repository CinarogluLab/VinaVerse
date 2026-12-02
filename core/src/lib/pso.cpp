/*

   Particle swarm optimisation global search, ported from PSOVina 1.1 / PSOVina2LS 1.1 — see pso.h.
   Upstream behaviour kept on purpose (parity with the oracles) is marked "PSOVina:".

*/

#include <cmath>
#include <cstdio>

#include "boost/random.hpp"
#include "coords.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "pso.h"
#include "quasi_newton.h"
#include "quaternion.h"
#include "random.h"

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

namespace {

// PSOVina random.cpp
double random_double(double a, double b, rng& generator) {
	typedef boost::uniform_real<double> distr;
	boost::variate_generator<rng&, distr> r(generator, distr(a, b));
	return r();
}

sz pso_count_mutable_entities(const conf& c) {
	sz counter = 0;
	VINA_FOR_IN(i, c.ligands) counter += 2 + c.ligands[i].torsions.size();
	VINA_FOR_IN(i, c.flex) counter += c.flex[i].torsions.size();
	return counter;
}

// PSOVina pso.cpp: the swarm of one task (upstream's gbest_* statics are members here, see pso.h)
struct swarm {
	struct bird {
		vec velocity, vO, pbest_pos, current_position;
		qt pbest_orientation, current_orientation;
		flv pbest_torsion, current_torsion, vT;
		double pbest_fit, tmp_fit;
	};
	sz torsion_size;
	double w, c1, c2;
	rng g; // PSOVina: copy of the task generator taken at construction, used only to re-place escaped particles
	vec corner1, corner2;
	std::vector<bird> particle;
	vec gbest_position;
	qt gbest_orientation;
	flv gbest_torsion;
	double gbest_fit;

	swarm(sz num_birds, double w_, double c1_, double c2_, const vec& corner1_, const vec& corner2_, rng& gen, const conf& c)
		: torsion_size(c.ligands[0].torsions.size()), w(w_), c1(c1_), c2(c2_), g(gen), corner1(corner1_), corner2(corner2_),
		  gbest_position(0, 0, 0), gbest_orientation(qt_identity), gbest_torsion(torsion_size, 0), gbest_fit(1.7976931348623158e+308) {
		VINA_FOR(i, num_birds) {
			bird b;
			b.pbest_fit = b.tmp_fit = 1.7976931348623158e+308;
			b.velocity = random_in_box(corner1, corner2, gen);
			b.current_position = random_in_box(corner1, corner2, gen);
			b.vO = random_inside_sphere(gen);
			qt tmp_o = c.ligands[0].rigid.orientation;
			quaternion_increment(tmp_o, random_inside_sphere(gen));
			b.current_orientation = tmp_o;
			// read by pso2ls before a particle's first negative full-search energy. Upstream: pbest_orientation is
			// boost's default quaternion (0, 0, 0, 0); pbest_pos is an uninitialised vec (release build), zero here
			b.pbest_pos = zero_vec;
			b.pbest_orientation = qt(0, 0, 0, 0);
			b.pbest_torsion.assign(torsion_size, 0); // upstream: uninitialised; zero, as recipes/*/zero-init-arrays.patch
			b.current_torsion.resize(torsion_size);
			b.vT.resize(torsion_size);
			VINA_FOR(x, torsion_size) {
				b.vT[x] = random_fl(-pi, pi, gen);
				b.current_torsion[x] = random_fl(-pi, pi, gen);
			}
			particle.push_back(b);
		}
	}

	void update_velocity(rng& gen, sz i) { // wv + c1 r1 (pbest - x) + c2 r2 (gbest - x), one r1/r2 for all 3 axes
		const double r1 = random_double(0, 1, gen), r2 = random_double(0, 1, gen);
		bird& b = particle[i];
		VINA_FOR(k, 3)
			b.velocity[k] = b.velocity[k] * w + c1 * r1 * (b.pbest_pos[k] - b.current_position[k]) + c2 * r2 * (gbest_position[k] - b.current_position[k]);
	}
	void update_velocity_orientation(rng& gen, sz i) {
		bird& b = particle[i];
		const qt p1 = b.pbest_orientation - b.current_orientation; // PSOVina: component-wise difference, not a rotation
		const qt p2 = gbest_orientation - b.current_orientation;
		const double r1 = random_double(0, 1, gen), r2 = random_double(0, 1, gen);
		b.vO = w * b.vO + c1 * r1 * quaternion_to_angle(p1) + c2 * r2 * quaternion_to_angle(p2);
	}
	void update_velocity_torsion(rng& gen, sz i, sz which) {
		const double r1 = random_double(0, 1, gen), r2 = random_double(0, 1, gen);
		bird& b = particle[i];
		b.vT[which] = b.vT[which] * w + c1 * r1 * (b.pbest_torsion[which] - b.current_torsion[which]) + c2 * r2 * (gbest_torsion[which] - b.current_torsion[which]);
	}
	void new_position(sz i) { // PSOVina: each axis checked in turn; an escape re-places the particle with the copied rng
		vec& x = particle[i].current_position;
		VINA_FOR(k, 3) x[k] = x[k] + particle[i].velocity[k];
		VINA_FOR(k, 3) if (x[k] < corner1[k]) x = random_in_box(corner1, corner2, g);
		VINA_FOR(k, 3) if (x[k] > corner2[k]) x = random_in_box(corner1, corner2, g);
	}
	void new_orientation(sz i) { quaternion_increment(particle[i].current_orientation, particle[i].vO); }
	void new_torsion(sz i, sz which) { particle[i].current_torsion[which] += particle[i].vT[which]; }

	void load(output_type& c, sz i) const {
		ligand_conf& l = c.c.ligands[0];
		l.rigid.position = particle[i].current_position;
		l.rigid.orientation = particle[i].current_orientation;
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = particle[i].current_torsion[z];
	}
	void set_pbest_pose(sz i, const output_type& c) {
		particle[i].pbest_pos = c.c.ligands[0].rigid.position;
		particle[i].pbest_orientation = c.c.ligands[0].rigid.orientation;
		VINA_FOR_IN(z, c.c.ligands[0].torsions) particle[i].pbest_torsion[z] = c.c.ligands[0].torsions[z];
	}
	void set_gbest(fl e, const output_type& c) {
		gbest_fit = e;
		gbest_position = c.c.ligands[0].rigid.position;
		gbest_orientation = c.c.ligands[0].rigid.orientation;
		VINA_FOR_IN(z, c.c.ligands[0].torsions) gbest_torsion[z] = c.c.ligands[0].torsions[z];
	}
	void copy_gbest_to(output_type& c) const {
		ligand_conf& l = c.c.ligands[0];
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = gbest_torsion[z];
		l.rigid.orientation = gbest_orientation;
		l.rigid.position = gbest_position;
	}
};

struct mutate_ctx {
	model& tmp_m;
	const precalculate_byatom& p;
	const igrid& ig;
	change& g;
	const vec& v; // hunt_cap
	const quasi_newton& full;
	const quasi_newton& rough; // PSOVina2LS: max_steps * 1 / 10
	int& evalcount;
};

// evaluate particle y and update personal / global bests (PSOVina pso_mutate.cpp, PSOVina2LS two-stage variant)
void evaluate(swarm& s, sz y, output_type& candidate, mutate_ctx& ctx, bool two_stage, unsigned step, std::vector<double>& personal_best) {
	s.load(candidate, y);
	if (!two_stage) {
		ctx.full(ctx.tmp_m, ctx.p, ctx.ig, candidate, ctx.g, ctx.v, ctx.evalcount);
		if (candidate.e < s.particle[y].pbest_fit) {
			s.particle[y].pbest_fit = candidate.e;
			s.set_pbest_pose(y, candidate);
			if (candidate.e < s.gbest_fit)
				s.set_gbest(s.particle[y].pbest_fit, candidate);
		}
		return;
	}
	ctx.rough(ctx.tmp_m, ctx.p, ctx.ig, candidate, ctx.g, ctx.v, ctx.evalcount);
	if (candidate.e < s.particle[y].pbest_fit || step <= 18) {
		if (candidate.e < s.particle[y].pbest_fit)
			s.particle[y].pbest_fit = candidate.e;
		output_type tmp_2 = candidate;
		ctx.full(ctx.tmp_m, ctx.p, ctx.ig, tmp_2, ctx.g, ctx.v, ctx.evalcount);
		if (tmp_2.e < personal_best[y]) { // PSOVina2LS: PersonalBest starts at 0, so only negative energies count
			personal_best[y] = tmp_2.e;
			s.set_pbest_pose(y, tmp_2);
		}
		if (tmp_2.e < s.gbest_fit)
			s.set_gbest(tmp_2.e, tmp_2);
	}
}

// PSOVina pso_mutate_conf: one of position / orientation / one torsion is moved for every particle.
// pso:    candidate gets the swarm best pose and keeps the last particle's energy (PSOVina).
// pso2ls: candidate keeps the last particle's rough pose; best gets the swarm best pose and energy.
void mutate(output_type& candidate, output_type& best, const model& m, rng& generator, swarm& s, mutate_ctx& ctx,
            bool two_stage, unsigned step, std::vector<double>& personal_best) {
	sz n = pso_count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	output_type& result = two_stage ? best : candidate;
	VINA_FOR_IN(i, candidate.c.ligands) { // a single ligand (checked in Vina::global_search)
		if (which == 0) {
			VINA_FOR_IN(y, s.particle) {
				evaluate(s, y, candidate, ctx, two_stage, step, personal_best);
				s.update_velocity(generator, y);
				s.new_position(y);
			}
		} else if (which == 1) {
			if (m.gyration_radius(i) > epsilon_fl) // PSOVina: nothing moves for 0-radius ligands
				VINA_FOR_IN(y, s.particle) {
					evaluate(s, y, candidate, ctx, two_stage, step, personal_best);
					s.update_velocity_orientation(generator, y);
					s.new_orientation(y);
				}
		} else if (which - 2 < candidate.c.ligands[i].torsions.size()) {
			VINA_FOR_IN(y, s.particle) {
				evaluate(s, y, candidate, ctx, two_stage, step, personal_best);
				s.update_velocity_torsion(generator, y, which - 2);
				s.new_torsion(y, which - 2);
			}
		} else {
			which -= 2 + candidate.c.ligands[i].torsions.size();
			continue;
		}
		s.copy_gbest_to(result);
		if (two_stage) best.e = s.gbest_fit;
		return;
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

bool metropolis(fl old_f, fl new_f, fl temperature, rng& generator) {
	if (new_f < old_f) return true;
	return random_fl(0, 1, generator) < std::exp((old_f - new_f) / temperature);
}

} // namespace

// PSOVina pso_search.cpp (pso) / PSOVina2LS pso_search.cpp (pso2ls)
void particle_swarm::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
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
	rough.max_steps = (local_steps * 1) / 10; // PSOVina2LS quasi_newton(..., shrink = 1)
	output_type tmp_rough = tmp;
	swarm sw(num_particles, w, c1, c2, corner1, corner2, generator, tmp.c);
	std::vector<double> personal_best(num_particles, 0);
	model tmp_m = m;
	mutate_ctx ctx = {tmp_m, p, ig, g, hunt_cap, full, rough, evalcount};

	double energy = 0;
	int count = 0;
	VINA_U_FOR(step, num_steps) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		bool accepted = true;
		if (!two_stage) {
			output_type candidate = tmp;
			mutate(candidate, candidate, m, generator, sw, ctx, false, step, personal_best);
			tmp = candidate;
		} else {
			output_type candidate = tmp_rough;
			output_type candidate_1 = tmp;
			mutate(candidate, candidate_1, m, generator, sw, ctx, true, step, personal_best);
			tmp_rough = candidate;
			accepted = step == 0 || metropolis(tmp.e, candidate_1.e, temperature, generator);
			if (accepted) tmp = candidate_1;
		}
		if (accepted && (tmp.e < best_e || out.size() < num_saved_mins)) {
			full(m, p, ig, tmp, g, authentic_v, evalcount);
			m.set(tmp.c);
			tmp.coords = m.get_heavy_atom_movable_coords();
			add_to_output_container(out, tmp, min_rmsd, num_saved_mins);
			if (tmp.e < best_e)
				best_e = tmp.e;
		}
		// PSOVina stopping rule: 350 steps with an unchanged swarm best
		if (std::abs(sw.gbest_fit - energy) < 0.0001) {
			count += 1;
			if (count > 350) {
				step = num_steps;
				count = 0;
			}
		} else {
			energy = sw.gbest_fit;
			count = 0;
		}
	}
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e);
}

namespace {
struct pso_task {
	model m;
	output_container out;
	rng generator;
	pso_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<pso_task> pso_task_container;

struct pso_aux {
	const particle_swarm* pso;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	pso_aux(const particle_swarm* pso_, const precalculate_byatom* p_, const igrid* ig_, const vec* corner1_,
	        const vec* corner2_, parallel_progress* pg_)
		: pso(pso_), p(p_), ig(ig_), corner1(corner1_), corner2(corner2_), pg(pg_) {}
	// progress counts finished tasks: the convergence rule ends a task early (cf. gwo.cpp)
	void operator()(pso_task& t) const {
		(*pso)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

// PSOVina parallel_pso.cpp
void parallel_pso::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                              const vec& corner1, const vec& corner2, rng& generator,
                              std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	pso_aux aux(&pso, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	pso_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new pso_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<pso_aux, pso_task_container, pso_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks) // merged with min_rmsd = 2, as upstream
		merge_output_containers(tasks[i].out, out, 2, pso.num_saved_mins);
	out.sort();
}
