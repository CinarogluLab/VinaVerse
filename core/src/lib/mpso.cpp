/*

   Multi-swarm cooperative particle swarm global search, ported from MPSOVina — see mpso.h.
   Upstream behaviour kept on purpose (parity with the patched oracle) is marked "MPSOVina:".

*/

#include "coords.h"
#include "mpso.h"
#include "parallel_progress.h"
#include "pso_family.h"

using namespace pso_family;

namespace {

// MPSOVina chaotic map of a uniform draw
double chaotic(double r) { return 1.07 * (7.86 * r - 23.31 * r * r + 28.75 * r * r * r - 13.302875 * r * r * r * r); }

// MPSOVina mpso.cpp: PSO velocity / position moves (cm = cognitive share, l = inertia)
struct pso_moves {
	rd_swarm& s;
	double c1, c2;
	void velocity(sz i, double cm, double l) {
		rd_swarm::bird& b = s.particle[i];
		VINA_FOR(k, 3)
			b.velocity[k] = b.velocity[k] * l + c1 * cm * (b.pbest_pos[k] - b.current_position[k]) + c2 * (1 - cm) * (s.gbest_position[k] - b.current_position[k]);
	}
	void velocity_orientation(sz i, double cm, double l) {
		rd_swarm::bird& b = s.particle[i];
		const qt p1 = b.pbest_orientation - b.current_orientation, p2 = s.gbest_orientation - b.current_orientation;
		b.vO = l * b.vO + c1 * cm * quaternion_to_angle(p1) + c2 * (1 - cm) * quaternion_to_angle(p2);
	}
	void velocity_torsion(sz i, sz which, double cm, double l) {
		rd_swarm::bird& b = s.particle[i];
		b.vT[which] = b.vT[which] * l + c1 * cm * (b.pbest_torsion[which] - b.current_torsion[which]) + c2 * (1 - cm) * (s.gbest_torsion[which] - b.current_torsion[which]);
	}
	void position(sz i) {
		vec& x = s.particle[i].current_position;
		VINA_FOR(k, 3) x[k] = x[k] + s.particle[i].velocity[k];
		VINA_FOR(k, 3) if (x[k] < s.corner1[k]) x = random_in_box(s.corner1, s.corner2, s.g);
		VINA_FOR(k, 3) if (x[k] > s.corner2[k]) x = random_in_box(s.corner1, s.corner2, s.g);
	}
	void orientation(sz i) { quaternion_increment(s.particle[i].current_orientation, s.particle[i].vO); }
	void torsion(sz i, sz which) {
		fl& t = s.particle[i].current_torsion[which];
		t = normalized_angle(t + s.particle[i].vT[which]);
		if (std::isnan(t)) t = random_fl(-pi, pi, s.g);
		if (std::isinf(t)) t = random_fl(-pi, pi, s.g);
		t = normalized_angle(t);
	}
};

void update_pbest(rd_swarm& s, sz y, const output_type& c) {
	if (c.e < s.particle[y].pbest_fit) {
		const ligand_conf& l = c.c.ligands[0];
		s.particle[y].pbest_fit = c.e;
		s.particle[y].pbest_pos = l.rigid.position;
		s.particle[y].pbest_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) s.particle[y].pbest_torsion[z] = l.torsions[z];
	}
}
void update_gbest(rd_swarm& s, const output_type& c) {
	if (c.e < s.gbest_fit) {
		const ligand_conf& l = c.c.ligands[0];
		s.gbest_fit = c.e;
		s.gbest_position = l.rigid.position;
		s.gbest_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) s.gbest_torsion[z] = l.torsions[z];
	}
}

void local_or_eval(output_type& candidate, rd_swarm& s, sz y, bool optimise, const ctx& x) {
	if (optimise) {
		x.full(x.tmp_m, x.p, x.ig, candidate, x.g, x.v, x.evalcount); // Lamarckian on the current pose
		s.store_current(y, candidate);
	} else
		candidate.e = x.eval(candidate);
}

// MPSOVina pso_mutate_conf1: slave swarm, chaotic PSO on every particle and dimension
void slave_step(output_type& candidate, output_type& candidate_1, const model& m, rng& generator, libc_rand& crand,
                rd_swarm& s, pso_moves& mv, const ctx& x, int step, int num_steps, int count) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	crand.srand(unsigned(generator())); // recipes/mpsovina/seed-from-rng.patch (upstream: time(NULL))
	const double r_cm = chaotic(crand.uniform01());
	const double w_cm = 0.9 - (double)step / num_steps * 0.5;
	VINA_FOR_IN(i, candidate.c.ligands) { // a single ligand (checked in Vina::global_search)
		const int mc_par = random_int(0, int(s.particle.size()) - 1, generator);
		VINA_FOR_IN(y, s.particle) {
			s.load_current(candidate, y);
			const double isupdate = crand.uniform01();
			local_or_eval(candidate, s, y, isupdate < 0.06 || s.particle[y].pbest_fit > 50, x);
			s.particle[y].current_fit = candidate.e;
			output_type tmp_2 = candidate;
			if (int(y) == mc_par && count < int(s.particle.size()) / 2) {
				s.load_pbest(candidate, y);
				markov(candidate, x.tmp_m, generator, x);
				if (candidate.e < tmp_2.e) tmp_2 = candidate;
			}
			update_pbest(s, y, tmp_2);
			update_gbest(s, tmp_2);
			mv.velocity(y, r_cm, w_cm);
			mv.position(y);
			if (m.gyration_radius(i) > epsilon_fl) {
				mv.velocity_orientation(y, r_cm, w_cm);
				mv.orientation(y);
			}
			VINA_FOR_IN(z, candidate.c.ligands[i].torsions) {
				mv.velocity_torsion(y, z, r_cm, w_cm);
				mv.torsion(y, z);
			}
		}
		s.copy_gbest_to(candidate_1);
		return;
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

// MPSOVina mpso_mutate_conf2, opt = 1: master swarm, chaotic PSO on one dimension, occasional Markov refinement
void master_step(output_type& candidate, output_type& candidate_1, const model& m, rng& generator, libc_rand& crand,
                 rd_swarm& s, pso_moves& mv, const ctx& x) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	crand.srand(unsigned(generator()));
	const double r_draw = crand.uniform01(), w_draw = crand.uniform01();
	const double r_cm = chaotic(r_draw), w_cm = chaotic(w_draw);
	VINA_FOR_IN(i, candidate.c.ligands) {
		const int mc_par = random_int(0, int(s.particle.size()) - 1, generator);
		VINA_FOR_IN(y, s.particle) {
			s.load_current(candidate, y);
			const double isupdate = crand.uniform01();
			local_or_eval(candidate, s, y, isupdate < 0.06, x);
			s.particle[y].current_fit = candidate.e;
			output_type tmp_2 = candidate;
			if (crand.uniform01() < 0.01 && int(y) == mc_par) { // the draw happens for every particle
				s.load_pbest(candidate, y);
				markov(candidate, x.tmp_m, generator, x);
				if (candidate.e < tmp_2.e) tmp_2 = candidate;
			}
			update_pbest(s, y, tmp_2);
			if (crand.uniform01() < 0.01 && int(y) == mc_par) {
				s.copy_gbest_to(candidate); // pose only matters: markov re-evaluates
				markov(candidate, x.tmp_m, generator, x);
				if (candidate.e < tmp_2.e) tmp_2 = candidate;
			}
			update_gbest(s, tmp_2);
			sz which1 = sz(which_int); // MPSOVina: unsigned countdown, as RDPSOVina
			if (which1 == 0) { mv.velocity(y, r_cm, w_cm); mv.position(y); }
			--which1;
			if (which1 == 0 && m.gyration_radius(i) > epsilon_fl) { mv.velocity_orientation(y, r_cm, w_cm); mv.orientation(y); }
			--which1;
			if (which1 < candidate.c.ligands[i].torsions.size()) { mv.velocity_torsion(y, which1, r_cm, w_cm); mv.torsion(y, which1); }
		}
		s.copy_gbest_to(candidate_1);
		return;
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

// MPSOVina parallel_pso_task: per-task fields the swarms exchange (upstream best_* / best_*1)
struct exchange {
	double best_fit, best_fit1;
	vec best_position, best_position1;
	qt best_orientation, best_orientation1;
	fl best_torsion, best_torsion1; // torsion 0 only: upstream copies sizeof(fl*) / sizeof(fl) = 1 element
	exchange() : best_fit(max_double), best_fit1(max_double), best_position(0, 0, 0), best_position1(0, 0, 0),
		best_orientation(0, 0, 0, 0), best_orientation1(0, 0, 0, 0), best_torsion(0), best_torsion1(0) {}
};

// slave, before each step (MPSOVina mpso_search.cpp): import a better best from its entry, export its own
void slave_exchange(rd_swarm& s, exchange& e) {
	const bool tors = s.torsion_size > 0;
	if (e.best_fit < s.gbest_fit) {
		s.gbest_fit = e.best_fit;
		s.gbest_position = e.best_position;
		s.gbest_orientation = e.best_orientation;
		if (tors) s.gbest_torsion[0] = e.best_torsion;
	}
	if (e.best_fit1 > s.gbest_fit) {
		e.best_fit1 = s.gbest_fit;
		e.best_position1 = s.gbest_position;
		e.best_orientation1 = s.gbest_orientation;
		if (tors) e.best_torsion1 = s.gbest_torsion[0];
	}
}

// master, after each step: particles pull the slaves' bests; slaves' entries get the particles' personal bests
void master_exchange(rd_swarm& s, std::vector<exchange>& ex) {
	const sz exhaust = ex.size() - 1;
	const sz number = s.particle.size();
	const bool tors = s.torsion_size > 0;
	const sz rounds = (number >= exhaust) ? number : exhaust;
	VINA_FOR(r, rounds) {
		const sz y = (number >= exhaust) ? r : r % number;
		exchange& e = ex[(number >= exhaust) ? r % exhaust : r];
		rd_swarm::bird& b = s.particle[y];
		if (b.pbest_fit > e.best_fit1) {
			b.current_fit = e.best_fit1;
			b.current_position = e.best_position1;
			b.current_orientation = e.best_orientation1;
			if (tors) b.current_torsion[0] = e.best_torsion1;
		}
		if (e.best_fit > b.pbest_fit) {
			e.best_fit = b.pbest_fit;
			e.best_position = b.pbest_pos;
			e.best_orientation = b.pbest_orientation;
			if (tors) e.best_torsion = b.pbest_torsion[0];
		}
	}
}

// MPSOVina pso_search::operator(): one task (slave unless it is the last one)
void run_task(const multi_swarm_pso& par, std::vector<exchange>& ex, sz num, model& m, output_container& out,
              const precalculate_byatom& p, const igrid& ig, const vec& corner1, const vec& corner2, rng& generator) {
	const bool master = (num == ex.size() - 1);
	vec authentic_v(1000, 1000, 1000);
	conf_size sz_ = m.get_size();
	change g(sz_);
	output_type tmp(sz_, 0);
	tmp.c.randomize(corner1, corner2, generator);
	fl best_e = max_fl;
	int evalcount = 0;
	quasi_newton full, rough;
	full.max_steps = par.local_steps;
	rough.max_steps = (par.local_steps * 1) / 10;
	output_type tmp_rough = tmp;
	rd_swarm sw(par.num_particles, corner1, corner2, generator, tmp.c);
	pso_moves mv = {sw, par.c1, par.c2};
	model tmp_m = m;
	const ctx x = {tmp_m, p, ig, g, par.hunt_cap, full, rough, evalcount};
	libc_rand crand;
	double energy = 0;
	int count = 0;
	const int steps = int(par.num_steps);
	VINA_U_FOR(step, par.num_steps) {
		if (par.max_evals > 0 && evalcount >= par.max_evals && !out.empty()) break;
		if (!master) slave_exchange(sw, ex[num]);
		output_type candidate = tmp_rough;
		output_type candidate_1 = tmp;
		if (master)
			master_step(candidate, candidate_1, m, generator, crand, sw, mv, x);
		else
			slave_step(candidate, candidate_1, m, generator, crand, sw, mv, x, int(step), steps, count);
		tmp_rough = candidate;
		if (candidate_1.e < 0 && metropolis(tmp.e, candidate_1.e, par.temperature, generator)) {
			tmp = candidate_1;
			if (tmp.e < best_e || out.size() < par.num_saved_mins) {
				full(m, p, ig, tmp, g, authentic_v, evalcount);
				m.set(tmp.c);
				tmp.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, tmp, par.min_rmsd, par.num_saved_mins);
				if (tmp.e < best_e) best_e = tmp.e;
			}
		}
		if (master) master_exchange(sw, ex);
		if (std::abs(sw.gbest_fit - energy) < 0.0001) // MPSOVina: tracked, never stops the search
			count += 1;
		else {
			energy = sw.gbest_fit;
			count = 0;
		}
	}
}

} // namespace

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

// MPSOVina parallel_mpso.cpp; tasks run one after another (see mpso.h)
void parallel_mpso::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                               const vec& corner1, const vec& corner2, rng& generator,
                               std::function<void(double)>* progress_callback) const {
	VINA_CHECK(num_tasks >= 2);
	parallel_progress pp(progress_callback);
	if (display_progress) pp.init(num_tasks);
	std::vector<int> seeds;
	VINA_FOR(i, num_tasks) seeds.push_back(random_int(0, 1000000, generator));
	std::vector<exchange> ex(num_tasks);
	std::vector<output_container> outs(num_tasks);
	VINA_FOR(i, num_tasks) {
		model mi = m;
		rng gi(static_cast<rng::result_type>(seeds[i]));
		run_task(mpso, ex, i, mi, outs[i], p, ig, corner1, corner2, gi);
		if (display_progress) ++pp;
	}
	VINA_FOR(i, num_tasks)
		merge_output_containers(outs[i], out, 2, mpso.num_saved_mins);
	out.sort();
}
