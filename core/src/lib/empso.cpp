/*

   Multi-species particle swarm global search, ported from EMPSOVina — see empso.h.
   Upstream behaviour kept on purpose (parity with the patched oracle) is marked "EMPSOVina:".

*/

#include <cmath>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "coords.h"
#include "empso.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "pso_family.h"

using pso_family::count_mutable_entities;
using pso_family::libc_rand;
using pso_family::metropolis;
using pso_family::mul;
using pso_family::div;

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

namespace {

const double max_double = 1.7976931348623158e+308;

double chaotic(double r) { return 1.07 * (7.86 * r - 23.31 * r * r + 28.75 * r * r * r - 13.302875 * r * r * r * r); }
qt q_log(const qt& q) { return qt(std::log(q.R_component_1()), std::log(q.R_component_2()), std::log(q.R_component_3()), std::log(q.R_component_4())); }
qt q_abs(const qt& q) { return qt(std::fabs(q.R_component_1()), std::fabs(q.R_component_2()), std::fabs(q.R_component_3()), std::fabs(q.R_component_4())); }
fl comp(const qt& q, int c) { return c == 0 ? q.R_component_1() : c == 1 ? q.R_component_2() : c == 2 ? q.R_component_3() : q.R_component_4(); }

// EMPSOVina pso.cpp: dot(q) = q qᵀ in float, and the mean orientation as the dominant (pseudo) eigenvector
Eigen::MatrixXf dot(const qt& qutar) {
	Eigen::MatrixXf m(4, 4);
	float tmp[4] = {float(qutar.R_component_1()), float(qutar.R_component_2()), float(qutar.R_component_3()), float(qutar.R_component_4())};
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++)
			m(i, j) = tmp[i] * tmp[j];
	return m;
}

struct em_swarm {
	struct bird {
		vec velocity, vO, pbest_pos, current_position;
		qt pbest_orientation, current_orientation;
		flv pbest_torsion, current_torsion, vT;
		fl learning_rate;
		int order;
		double pbest_fit, tmp_fit;
	};
	sz torsion_size;
	double c1, c2;
	rng g; // EMPSOVina: copy of the task generator taken at construction, used by all species moves
	vec corner1, corner2;
	std::vector<bird> particle;
	vec gbest_position;
	qt gbest_orientation;
	flv gbest_torsion;
	double gbest_fit;

	em_swarm(sz n, double c1_, double c2_, const vec& cr1, const vec& cr2, rng& gen, const conf& c)
		: torsion_size(c.ligands[0].torsions.size()), c1(c1_), c2(c2_), g(gen), corner1(cr1), corner2(cr2),
		  gbest_position(0, 0, 0), gbest_orientation(0, 0, 0, 0), gbest_torsion(torsion_size, 0), gbest_fit(max_double) {
		VINA_FOR(i, n) {
			bird b;
			b.pbest_fit = b.tmp_fit = max_double;
			b.learning_rate = 1;
			b.order = 0;
			b.velocity = random_in_box(corner1, corner2, gen);
			b.current_position = random_in_box(corner1, corner2, gen);
			b.vO = random_inside_sphere(gen);
			qt tmp_o = c.ligands[0].rigid.orientation;
			quaternion_increment(tmp_o, random_inside_sphere(gen));
			b.current_orientation = tmp_o;
			b.pbest_pos = zero_vec;              // upstream: uninitialised vec
			b.pbest_orientation = qt(0, 0, 0, 0); // upstream: boost's default quaternion
			b.pbest_torsion.assign(torsion_size, 0);
			b.current_torsion.resize(torsion_size);
			b.vT.resize(torsion_size);
			VINA_FOR(x, torsion_size) {
				b.vT[x] = random_fl(-pi, pi, gen);
				b.current_torsion[x] = random_fl(-pi, pi, gen);
			}
			particle.push_back(b);
		}
	}

	fl rnd() { return random_fl(0, 1, g); }
	qt draw_quaternion() { // qt(random_fl() ×4): GCC evaluates the arguments right to left
		const fl d = rnd(), c = rnd(), b = rnd(), a = rnd();
		return qt(a, b, c, d);
	}
	void escape(sz i) { // each axis in turn; an escape re-places the particle
		vec& x = particle[i].current_position;
		VINA_FOR(k, 3) if (x[k] < corner1[k]) x = random_in_box(corner1, corner2, g);
		VINA_FOR(k, 3) if (x[k] > corner2[k]) x = random_in_box(corner1, corner2, g);
	}

	vec mean_pbest_pos(int start, int end) const {
		vec tmp(0, 0, 0);
		for (int i = start; i <= end; i++) VINA_FOR(k, 3) tmp[k] += particle[i].pbest_pos[k];
		VINA_FOR(k, 3) tmp[k] = tmp[k] / float(end - start + 1);
		return tmp;
	}
	qt mean_pbest_orientation(int start, int end) const {
		Eigen::MatrixXf M(4, 4), eig_vec, eig_val;
		Eigen::MatrixXf::Index valMax;
		M << 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
		for (int i = start; i <= end; i++)
			M += (1.0 / (end - start + 1)) * dot(particle[i].pbest_orientation);
		Eigen::EigenSolver<Eigen::MatrixXf> es(M);
		eig_val = es.pseudoEigenvalueMatrix();
		eig_vec = es.pseudoEigenvectors();
		eig_val.rowwise().sum().maxCoeff(&valMax);
		return qt(eig_vec(0, valMax), eig_vec(1, valMax), eig_vec(2, valMax), eig_vec(3, valMax));
	}
	fl mean_pbest_torsion(sz which, int start, int end) const {
		fl tmp = 0;
		for (int i = start; i <= end; i++) tmp += particle[i].pbest_torsion[which];
		return tmp / float(end - start + 1);
	}
	int all_end() const { return int(particle.size()) - 1; }

	// QPSO species
	void qpso_position(sz i, fl a) {
		const vec ave = mean_pbest_pos(0, all_end());
		bird& b = particle[i];
		VINA_FOR(k, 3) {
			const fl fi1 = rnd(), fi2 = rnd();
			const fl p = (fi1 * b.pbest_pos[k] + fi2 * gbest_position[k]) / (fi1 + fi2);
			const fl v = std::log(1.0 / rnd());
			const fl bb = a * std::fabs(ave[k] - b.current_position[k]);
			const fl z = rnd();
			b.current_position[k] = (z < 0.5) ? p + bb * v : p - bb * v;
		}
		escape(i);
	}
	void apply_quaternion_move(bird& b, const qt& p, const qt& v, const qt& bq) {
		double d[4];
		for (int c = 0; c < 4; c++) {
			const fl z = rnd();
			d[c] = (z < 0.5) ? comp(p, c) + comp(bq, c) * comp(v, c) : comp(p, c) - comp(bq, c) * comp(v, c);
		}
		b.current_orientation = qt(d[0], d[1], d[2], d[3]);
		quaternion_normalize_approx(b.current_orientation);
	}
	void qpso_orientation(sz i, fl a) {
		const qt ave = mean_pbest_orientation(0, all_end());
		bird& b = particle[i];
		const qt fi1 = draw_quaternion(), fi2 = draw_quaternion(), u = draw_quaternion();
		const qt p = div(mul(fi1, b.pbest_orientation) + mul(fi2, gbest_orientation), fi1 + fi2);
		const qt v = q_log(div(qt(1.0, 1.0, 1.0, 1.0), u));
		const qt bq = a * q_abs(ave - b.current_orientation);
		apply_quaternion_move(b, p, v, bq);
	}
	void qpso_torsion(sz i, sz which, fl a) {
		const fl ave = mean_pbest_torsion(which, 0, all_end());
		bird& b = particle[i];
		const fl fi1 = rnd(), fi2 = rnd();
		const fl p = (fi1 * b.pbest_torsion[which] + fi2 * gbest_torsion[which]) / (fi1 + fi2);
		const fl v = std::log(1.0 / rnd());
		const fl bb = a * std::fabs(ave - b.current_torsion[which]);
		const fl z = rnd();
		b.current_torsion[which] = (z < 0.5) ? p + bb * v : p - bb * v;
	}

	// random-drift species (EMPSOVina's: fixed alpha 0.75, beta 1, random sign on the log draw)
	void rdpso_position(sz i) {
		const vec ave = mean_pbest_pos(0, all_end());
		bird& b = particle[i];
		const fl alpha = 0.75, beta = 1;
		VINA_FOR(k, 3) {
			const fl fi1 = rnd(), fi2 = rnd();
			const fl p = (fi1 * b.pbest_pos[k] + fi2 * gbest_position[k]) / (fi1 + fi2);
			const fl v = std::log(1.0 / rnd());
			const fl z = rnd();
			const fl rdn = (z < 0.5) ? v : -v;
			fl V = alpha * std::fabs(ave[k] - b.current_position[k]) * rdn + beta * (p - b.current_position[k]);
			if (V > (corner2[k] - corner1[k])) V = corner2[k] - corner1[k];
			if (V < (corner1[k] - corner2[k])) V = corner1[k] - corner2[k];
			b.current_position[k] = b.current_position[k] + V;
		}
		escape(i);
	}
	void rdpso_orientation(sz i) {
		const qt ave = mean_pbest_orientation(0, all_end());
		bird& b = particle[i];
		const fl alpha = 0.75, beta = 1;
		const qt fi1 = draw_quaternion(), fi2 = draw_quaternion(), u = draw_quaternion();
		const qt p = div(mul(fi1, b.pbest_orientation) + mul(fi2, gbest_orientation), fi1 + fi2);
		const qt v = q_log(div(qt(1.0, 1.0, 1.0, 1.0), u));
		const fl z = rnd();
		const qt rdn = (z < 0.5) ? v : -v;
		const qt V = alpha * mul(q_abs(ave - b.current_orientation), rdn) + beta * (p - b.current_orientation);
		b.current_orientation = b.current_orientation + V;
		quaternion_normalize_approx(b.current_orientation);
	}
	void rdpso_torsion(sz i, sz which) {
		const fl ave = mean_pbest_torsion(which, 0, all_end());
		bird& b = particle[i];
		const fl alpha = 0.75, beta = 1;
		const fl fi1 = rnd(), fi2 = rnd();
		const fl p = (fi1 * b.pbest_torsion[which] + fi2 * gbest_torsion[which]) / (fi1 + fi2);
		const fl v = std::log(1.0 / rnd());
		const fl z = rnd();
		const fl rdn = (z < 0.5) ? v : -v;
		const fl V = alpha * std::fabs(ave - b.current_torsion[which]) * rdn + beta * (p - b.current_torsion[which]);
		b.current_torsion[which] = b.current_torsion[which] + V;
	}

	// social-learning species: learn from a better-ranked particle (picked with libc rand) and the species mean
	void sort_species(std::vector<int>& num, int a, int b) { // EMPSOVina sortParticle
		const int n = b - a + 1;
		std::vector<double> fitness(n);
		for (int i = 0; i < n; i++) { fitness[i] = particle[i + a].pbest_fit; num[i] = i + a; }
		for (int i = 0; i < n - 1; i++)
			for (int j = 1; j < n - i; j++)
				if (fitness[j - 1] < fitness[j]) { // descending
					std::swap(num[j - 1], num[j]);
					const int tmp = int(fitness[j - 1]); // EMPSOVina: swapped through an int, truncating
					fitness[j - 1] = fitness[j];
					fitness[j] = tmp;
				}
		for (int i = 0; i < n; i++) particle[num[i]].order = i;
		for (int i = a; i <= b; i++)
			particle[i].learning_rate = std::pow((1 - particle[i].order / double(n)), 0.01 * std::log(n / 8.0));
	}
	int better_of(sz i, const std::vector<int>& num, int n, libc_rand& crand) {
		const bird& b = particle[i];
		int better = -1;
		if (b.order < n - 1) {
			int32_t r;
			random_r(&crand.data, &r);
			better = num[r % (n - b.order - 1) + b.order + 1];
		}
		if (b.order == n - 1) better = num[n - 1];
		return better;
	}
	void sl_position(sz i, fl a, const std::vector<int>& num, int start, int end, libc_rand& crand) {
		const vec ave = mean_pbest_pos(start, end);
		const int n = end - start + 1;
		bird& b = particle[i];
		VINA_FOR(k, 3) {
			const fl fi1 = rnd(), fi2 = rnd(), fi3 = rnd();
			const fl rand_learning = rnd();
			fl p = 0; // set whenever learning_rate >= 1, i.e. species of at most 8 (enforced)
			if (rand_learning < b.learning_rate) {
				const int better = better_of(i, num, n, crand);
				p = (fi1 * b.pbest_pos[k] + fi2 * std::fabs(particle[better].pbest_pos[k] - b.pbest_pos[k]) + fi3 * std::fabs(ave[k] - b.pbest_pos[k])) / (fi1 + fi2 + fi3);
			}
			const fl v = std::log(1.0 / rnd());
			const fl bb = a * std::fabs(ave[k] - b.current_position[k]);
			const fl z = rnd();
			b.current_position[k] = (z < 0.5) ? p + bb * v : p - bb * v;
		}
		escape(i);
	}
	void sl_orientation(sz i, fl a, const std::vector<int>& num, int start, int end, libc_rand& crand) {
		const qt ave = mean_pbest_orientation(start, end);
		const int n = end - start + 1;
		bird& b = particle[i];
		const qt fi1 = draw_quaternion(), fi2 = draw_quaternion(), fi3 = draw_quaternion(), u = draw_quaternion();
		const fl rand_learning = rnd();
		qt p(0, 0, 0, 0);
		if (rand_learning < b.learning_rate) {
			const int better = better_of(i, num, n, crand);
			p = div(mul(fi1, b.pbest_orientation) + mul(fi2, q_abs(particle[better].pbest_orientation - b.pbest_orientation))
			        + mul(fi3, q_abs(ave - b.pbest_orientation)), fi1 + fi2 + fi3);
		}
		const qt v = q_log(div(qt(1.0, 1.0, 1.0, 1.0), u));
		const qt bq = a * q_abs(ave - b.current_orientation);
		apply_quaternion_move(b, p, v, bq);
	}
	void sl_torsion(sz i, sz which, fl a, const std::vector<int>& num, int start, int end, libc_rand& crand) {
		const fl ave = mean_pbest_torsion(which, start, end);
		const int n = end - start + 1;
		bird& b = particle[i];
		const fl fi1 = rnd(), fi2 = rnd(), fi3 = rnd();
		const fl rand_learning = rnd();
		fl p = 0;
		if (rand_learning < b.learning_rate) {
			const int better = better_of(i, num, n, crand);
			p = (fi1 * b.pbest_torsion[which] + fi2 * std::fabs(particle[better].pbest_torsion[which] - b.pbest_torsion[which]) + fi3 * std::fabs(ave - b.pbest_torsion[which])) / (fi1 + fi2 + fi3);
		}
		const fl v = std::log(1.0 / rnd());
		const fl bb = a * std::fabs(ave - b.current_torsion[which]);
		const fl z = rnd();
		b.current_torsion[which] = (z < 0.5) ? p + bb * v : p - bb * v;
	}

	// chaotic PSO species
	void pso_position(sz i, double cm, double l) {
		bird& b = particle[i];
		VINA_FOR(k, 3)
			b.velocity[k] = b.velocity[k] * l + c1 * cm * (b.pbest_pos[k] - b.current_position[k]) + c2 * (1 - cm) * (gbest_position[k] - b.current_position[k]);
		VINA_FOR(k, 3) b.current_position[k] = b.current_position[k] + b.velocity[k];
		escape(i);
	}
	void pso_orientation(sz i, double cm, double l) {
		bird& b = particle[i];
		const qt p1 = b.pbest_orientation - b.current_orientation, p2 = gbest_orientation - b.current_orientation;
		b.vO = l * b.vO + c1 * cm * quaternion_to_angle(p1) + c2 * (1 - cm) * quaternion_to_angle(p2);
		quaternion_increment(b.current_orientation, b.vO);
	}
	void pso_torsion(sz i, sz which, double cm, double l) {
		bird& b = particle[i];
		b.vT[which] = b.vT[which] * l + c1 * cm * (b.pbest_torsion[which] - b.current_torsion[which]) + c2 * (1 - cm) * (gbest_torsion[which] - b.current_torsion[which]);
		b.current_torsion[which] = b.current_torsion[which] + b.vT[which];
	}

	void load_current(output_type& c, sz y) const {
		ligand_conf& l = c.c.ligands[0];
		l.rigid.position = particle[y].current_position;
		l.rigid.orientation = particle[y].current_orientation;
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = particle[y].current_torsion[z];
	}
	void set_pbest_pose(sz y, const output_type& c) {
		const ligand_conf& l = c.c.ligands[0];
		particle[y].pbest_pos = l.rigid.position;
		particle[y].pbest_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) particle[y].pbest_torsion[z] = l.torsions[z];
	}
	void set_gbest(const output_type& c) {
		const ligand_conf& l = c.c.ligands[0];
		gbest_fit = c.e;
		gbest_position = l.rigid.position;
		gbest_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) gbest_torsion[z] = l.torsions[z];
	}
	void copy_gbest_to(output_type& c) const {
		ligand_conf& l = c.c.ligands[0];
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = gbest_torsion[z];
		l.rigid.orientation = gbest_orientation;
		l.rigid.position = gbest_position;
		c.e = gbest_fit;
	}
};

struct search_ctx {
	model& tmp_m;
	const precalculate_byatom& p;
	const igrid& ig;
	change& g;
	const vec& v; // hunt_cap
	const quasi_newton& full;
	const quasi_newton& rough; // max_steps * 1 / 10
	int& evalcount;
	output_container& out;
	const multi_species_pso& par;
};

// EMPSOVina markov_mutate_conf: one random move (unsigned countdown), then a full local search
// m is only read (gyration radius); the search runs on a copy, as upstream, so m's coordinates stay as they were.
void markov(output_type& candidate, const model& m, fl amplitude, rng& generator, const search_ctx& x) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	VINA_FOR_IN(i, candidate.c.ligands) {
		model tmp_m = m;
		if (which == 0)
			candidate.c.ligands[i].rigid.position += amplitude * random_inside_sphere(generator);
		--which;
		if (which == 0) {
			fl gr = m.gyration_radius(i);
			if (gr > epsilon_fl) {
				vec rotation = amplitude / gr * random_inside_sphere(generator);
				quaternion_increment(candidate.c.ligands[i].rigid.orientation, rotation);
			}
		}
		--which;
		if (which < candidate.c.ligands[i].torsions.size())
			candidate.c.ligands[i].torsions[which] = random_fl(-pi, pi, generator);
		which -= candidate.c.ligands[i].torsions.size();
		x.full(tmp_m, x.p, x.ig, candidate, x.g, x.v, x.evalcount);
	}
	VINA_FOR_IN(i, candidate.c.flex) {
		if (which < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= candidate.c.flex[i].torsions.size();
	}
}

void add_output(output_type& c, model& m, const search_ctx& x, const vec& authentic_v) {
	x.full(m, x.p, x.ig, c, x.g, authentic_v, x.evalcount);
	m.set(c.c);
	c.coords = m.get_heavy_atom_movable_coords();
	add_to_output_container(x.out, c, x.par.min_rmsd, x.par.num_saved_mins);
}

// EMPSOVina pso_mutate_conf, the per-particle block shared by the three dimension branches
void evaluate(em_swarm& s, sz y, output_type& candidate, const model& m, rng& generator, const search_ctx& x,
              unsigned step, std::vector<double>& personal_best) {
	const vec authentic_v(1000, 1000, 1000);
	s.load_current(candidate, y);
	x.rough(x.tmp_m, x.p, x.ig, candidate, x.g, x.v, x.evalcount);
	if (!(candidate.e < s.particle[y].pbest_fit || step <= 18)) return;
	if (candidate.e < s.particle[y].pbest_fit) { // EMPSOVina: the rough pose becomes the personal best pose
		s.particle[y].pbest_fit = candidate.e;
		s.set_pbest_pose(y, candidate);
	}
	output_type tmp_2 = candidate;
	x.full(x.tmp_m, x.p, x.ig, tmp_2, x.g, x.v, x.evalcount);
	if (tmp_2.e < personal_best[y]) { // PersonalBest starts at 0: only negative energies
		output_type newtmp = tmp_2;
		for (int k = 0; k < 0.5 * s.particle.size(); k++) { // Markov burst feeding the output
			output_type tmp_markov = newtmp;
			markov(tmp_markov, x.tmp_m, x.par.mutation_amplitude, generator, x);
			if (step == 0 || metropolis(newtmp.e, tmp_markov.e, x.par.temperature, generator)) {
				newtmp = tmp_markov;
				x.tmp_m.set(newtmp.c);
				if (newtmp.e < personal_best[y] || x.out.size() < x.par.num_saved_mins) {
					add_output(newtmp, x.tmp_m, x, authentic_v);
					if (newtmp.e < personal_best[y]) {
						personal_best[y] = newtmp.e;
						tmp_2 = newtmp;
					}
				}
			}
		}
		personal_best[y] = tmp_2.e;
		s.set_pbest_pose(y, tmp_2);
	}
	if (tmp_2.e < s.gbest_fit)
		s.set_gbest(tmp_2);
}

struct chaos_state { double r_cm, w_cm, q_cm, sl_cm, alpha_cm, beta_cm; };

// species of particle y: 0 QPSO, 1 RDPSO, 2 social learning, 3 chaotic PSO (EMPSOVina's thresholds)
int species(sz y, sz n) {
	if (y < n * (2 / 12.0)) return 0;
	if (y < n * (6 / 12.0)) return 1;
	if (y < n * (8 / 12.0)) return 2;
	return 3;
}

void mutate(output_type& candidate, output_type& candidate_1, const model& m, rng& generator, libc_rand& crand,
            em_swarm& s, const search_ctx& x, unsigned step, std::vector<double>& personal_best) {
	sz n_ent = count_mutable_entities(candidate.c);
	if (n_ent == 0) return;
	int which_int = random_int(0, int(n_ent - 1), generator);
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	crand.srand(unsigned(generator())); // recipes/empsovina/seed-from-rng.patch (upstream: time(NULL))
	chaos_state cs;
	cs.r_cm = crand.uniform01(); cs.w_cm = crand.uniform01(); cs.q_cm = crand.uniform01();
	cs.sl_cm = crand.uniform01(); cs.alpha_cm = crand.uniform01(); cs.beta_cm = crand.uniform01();
	const sz n = s.particle.size();
	std::vector<int> num(n, 0);
	const int a_floor = int(std::ceil(6 / 12.0 * n)), b_ceil = int(std::floor(8 / 12.0 * n));
	VINA_FOR_IN(i, candidate.c.ligands) { // a single ligand (checked in Vina::global_search)
		int dim = -1; // 0 position, 1 orientation, 2 torsion `which`
		if (which == 0) dim = 0;
		else if (which == 1) dim = 1;
		else if (which - 2 < candidate.c.ligands[i].torsions.size()) { dim = 2; which -= 2; }
		else { which -= 2 + candidate.c.ligands[i].torsions.size(); continue; }
		if (dim == 1 && !(m.gyration_radius(i) > epsilon_fl))
			return; // EMPSOVina: no orientation move for a zero radius, and candidate_1 is left as it was
		VINA_FOR(y, n) {
				evaluate(s, y, candidate, m, generator, x, step, personal_best);
				switch (species(y, n)) {
				case 0:
					cs.q_cm = chaotic(cs.q_cm);
					if (dim == 0) s.qpso_position(y, cs.q_cm);
					else if (dim == 1) s.qpso_orientation(y, cs.q_cm);
					else s.qpso_torsion(y, which, cs.q_cm);
					break;
				case 1:
					cs.alpha_cm = chaotic(cs.alpha_cm);
					cs.beta_cm = chaotic(cs.beta_cm); // iterated although EMPSOVina's RDPSO moves ignore them
					if (dim == 0) s.rdpso_position(y);
					else if (dim == 1) s.rdpso_orientation(y);
					else s.rdpso_torsion(y, which);
					break;
				case 2:
					cs.sl_cm = chaotic(cs.sl_cm);
					s.sort_species(num, a_floor, b_ceil);
					if (dim == 0) s.sl_position(y, cs.sl_cm, num, a_floor, b_ceil, crand);
					else if (dim == 1) s.sl_orientation(y, cs.sl_cm, num, a_floor, b_ceil, crand);
					else s.sl_torsion(y, which, cs.sl_cm, num, a_floor, b_ceil, crand);
					break;
				default:
					cs.r_cm = chaotic(cs.r_cm);
					cs.w_cm = chaotic(cs.w_cm);
					if (dim == 0) s.pso_position(y, cs.r_cm, cs.w_cm);
					else if (dim == 1) s.pso_orientation(y, cs.r_cm, cs.w_cm);
					else s.pso_torsion(y, which, cs.r_cm, cs.w_cm);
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

} // namespace

// EMPSOVina pso_search.cpp
void multi_species_pso::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                   const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	vec authentic_v(1000, 1000, 1000);
	conf_size s = m.get_size();
	change g(s);
	output_type tmp(s, 0);
	tmp.c.randomize(corner1, corner2, generator);
	output_type unused(s, 0);
	unused.c.randomize(corner1, corner2, generator); // EMPSOVina: a second random pose (newtmp), never used
	fl best_e = max_fl;
	int evalcount = 0;
	quasi_newton full, rough;
	full.max_steps = local_steps;
	rough.max_steps = (local_steps * 1) / 10;
	output_type tmp_rough = tmp;
	em_swarm sw(num_particles, c1, c2, corner1, corner2, generator, tmp.c);
	std::vector<double> personal_best(num_particles, 0); // upstream: double[100] set to 0
	model tmp_m = m;
	const search_ctx x = {tmp_m, p, ig, g, hunt_cap, full, rough, evalcount, out, *this};
	libc_rand crand;
	double energy = 0;
	int count = 0;
	VINA_U_FOR(step, num_steps) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		output_type candidate = tmp_rough;
		output_type candidate_1 = tmp;
		mutate(candidate, candidate_1, m, generator, crand, sw, x, step, personal_best);
		tmp_rough = candidate;
		if (step == 0 || metropolis(tmp.e, candidate_1.e, temperature, generator)) {
			tmp = candidate_1;
			m.set(tmp.c);
			if (tmp.e < best_e || out.size() < num_saved_mins) {
				add_output(tmp, m, x, authentic_v);
				if (tmp.e < best_e) best_e = tmp.e;
			}
		}
		if (std::abs(sw.gbest_fit - energy) > 0.0001) { // swarm best moved: Markov burst from the step's best
			output_type newtmp = candidate_1;
			for (sz k = 0; k < 3 * sw.particle.size(); k++) {
				output_type tmp_markov = newtmp;
				markov(tmp_markov, m, mutation_amplitude, generator, x);
				if (step == 0 || metropolis(newtmp.e, tmp_markov.e, temperature, generator)) {
					newtmp = tmp_markov;
					m.set(newtmp.c);
					if (newtmp.e < best_e || out.size() < num_saved_mins) {
						add_output(newtmp, m, x, authentic_v);
						if (newtmp.e < best_e) {
							tmp = newtmp;
							best_e = newtmp.e;
							sw.gbest_fit = best_e; // EMPSOVina: the fitness only, not the pose
						}
					}
				}
			}
		}
		if (std::abs(sw.gbest_fit - energy) < 0.0001) { // EMPSOVina stopping rule
			count += 1;
			if (count > struggle) {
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
struct empso_task {
	model m;
	output_container out;
	rng generator;
	empso_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<empso_task> empso_task_container;

struct empso_aux {
	const multi_species_pso* empso;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	empso_aux(const multi_species_pso* e_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_, const vec* c2_,
	          parallel_progress* pg_) : empso(e_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_) {}
	void operator()(empso_task& t) const {
		(*empso)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

void parallel_empso::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                const vec& corner1, const vec& corner2, rng& generator,
                                std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	empso_aux aux(&empso, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	empso_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new empso_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<empso_aux, empso_task_container, empso_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks)
		merge_output_containers(tasks[i].out, out, 2, empso.num_saved_mins);
	out.sort();
}
