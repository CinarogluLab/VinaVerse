/*

   vinaverse: state and moves shared by the PSO-family ports derived from PSOVina 2.0 / RDPSOVina
   (rdpso.cpp, mpso.cpp): the swarm, glibc rand() per task, RDPSO drift moves and the Markov refinement.
   Behaviour notes are in rdpso.h; upstream quirks kept on purpose are marked with the fork's name.

*/

#ifndef VINA_PSO_FAMILY_H
#define VINA_PSO_FAMILY_H

#include <cmath>
#include <cstdlib>
#include <vector>

#include "model.h"
#include "quasi_newton.h"
#include "quaternion.h"
#include "random.h"

namespace pso_family {

const double max_double = 1.7976931348623158e+308;

// glibc rand() after srand(seed), per task: srand/rand are srandom/random with the default 128-byte TYPE_3 state
struct libc_rand {
	char state[128];
	random_data data;
	libc_rand() : data() { initstate_r(1, state, sizeof state, &data); }
	void srand(unsigned seed) { srandom_r(seed, &data); }
	double uniform01() { // (double) rand() / (RAND_MAX + 1.0)
		return double(next()) / (RAND_MAX + 1.0);
	}
	int next() { // rand()
		int32_t r;
		random_r(&data, &r);
		return r;
	}
};

inline sz count_mutable_entities(const conf& c) {
	sz counter = 0;
	VINA_FOR_IN(i, c.ligands) counter += 2 + c.ligands[i].torsions.size();
	VINA_FOR_IN(i, c.flex) counter += c.flex[i].torsions.size();
	return counter;
}

inline bool metropolis(fl old_f, fl new_f, fl temperature, rng& generator) {
	if (new_f < old_f) return true;
	return random_fl(0, 1, generator) < std::exp((old_f - new_f) / temperature);
}

inline vec vec_abs(const vec& q) { return vec(std::fabs(q[0]), std::fabs(q[1]), std::fabs(q[2])); }
inline qt mul(const qt& a, const qt& b) { // RDPSOVina quaternion_mul / quaternion_div: component-wise
	return qt(a.R_component_1() * b.R_component_1(), a.R_component_2() * b.R_component_2(),
	          a.R_component_3() * b.R_component_3(), a.R_component_4() * b.R_component_4());
}
inline qt div(const qt& a, const qt& b) {
	return qt(a.R_component_1() / b.R_component_1(), a.R_component_2() / b.R_component_2(),
	          a.R_component_3() / b.R_component_3(), a.R_component_4() / b.R_component_4());
}

// RDPSOVina rdpso.cpp
struct rd_swarm {
	struct bird {
		vec velocity, vO, pbest_pos, current_position;
		qt pbest_orientation, current_orientation;
		flv pbest_torsion, current_torsion, vT;
		double pbest_fit, current_fit;
	};
	sz torsion_size;
	rng g; // RDPSOVina: copy of the task generator taken at construction; all drift draws use it
	vec corner1, corner2;
	std::vector<bird> particle;
	vec gbest_position;
	qt gbest_orientation;
	flv gbest_torsion;
	double gbest_fit;

	rd_swarm(sz n, const vec& c1, const vec& c2, rng& gen, const conf& c)
		: torsion_size(c.ligands[0].torsions.size()), g(gen), corner1(c1), corner2(c2), gbest_position(0, 0, 0),
		  gbest_orientation(0, 0, 0, 0), gbest_torsion(torsion_size, 0), gbest_fit(max_double) {
		VINA_FOR(i, n) {
			bird b;
			b.pbest_fit = b.current_fit = max_double;
			b.velocity = random_in_box(corner1, corner2, gen);
			b.current_position = random_in_box(corner1, corner2, gen);
			b.vO = random_inside_sphere(gen);
			qt tmp_o = c.ligands[0].rigid.orientation;
			quaternion_increment(tmp_o, random_inside_sphere(gen));
			b.current_orientation = tmp_o;
			b.pbest_pos = zero_vec;              // upstream: uninitialised vec (read by the step-0 averages)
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

	vec average_position() const {
		vec tmp(0, 0, 0);
		VINA_FOR_IN(i, particle) VINA_FOR(k, 3) tmp[k] += particle[i].pbest_pos[k];
		VINA_FOR(k, 3) tmp[k] = tmp[k] / float(particle.size());
		return tmp;
	}
	qt average_orientation() const { // RDPSOVina: accumulated in float
		float tmp[4] = {0, 0, 0, 0};
		const float len = float(particle.size());
		for (int i = 0; i < len; i++) {
			const qt& q = particle[i].pbest_orientation;
			tmp[0] += q.R_component_1(); tmp[1] += q.R_component_2(); tmp[2] += q.R_component_3(); tmp[3] += q.R_component_4();
		}
		return qt(1.0 / len * tmp[0], 1.0 / len * tmp[1], 1.0 / len * tmp[2], 1.0 / len * tmp[3]);
	}
	fl average_torsion(sz which) const {
		fl tmp = 0;
		VINA_FOR_IN(i, particle) tmp += particle[i].pbest_torsion[which];
		return tmp / float(particle.size());
	}

	void drift_position(sz i, fl alpha, fl beta) {
		const vec ave = average_position();
		bird& b = particle[i];
		VINA_FOR(k, 3) {
			const fl fi1 = random_fl(0, 1, g), fi2 = random_fl(0, 1, g);
			const fl p = (fi1 * b.pbest_pos[k] + fi2 * gbest_position[k]) / (fi1 + fi2);
			std::log(1.0 / random_fl(0, 1, g)); // RDPSOVina: computed into an unused variable; the draw is kept
			const fl rdn = random_fl(0, 1, g);
			fl V = alpha * std::fabs(ave[k] - b.current_position[k]) * rdn + beta * (p - b.current_position[k]);
			if (V > (corner2[k] - corner1[k])) V = corner2[k] - corner1[k];
			if (V < (corner1[k] - corner2[k])) V = corner1[k] - corner2[k];
			b.current_position[k] = b.current_position[k] + V;
		}
		vec& x = b.current_position; // each axis in turn; an escape re-places the particle
		VINA_FOR(k, 3) if (x[k] < corner1[k]) x = random_in_box(corner1, corner2, g);
		VINA_FOR(k, 3) if (x[k] > corner2[k]) x = random_in_box(corner1, corner2, g);
	}
	qt draw_quaternion() { // RDPSOVina: qt(random_fl(), ×4) — GCC evaluates the arguments right to left
		const fl d = random_fl(0, 1, g), c = random_fl(0, 1, g), b = random_fl(0, 1, g), a = random_fl(0, 1, g);
		return qt(a, b, c, d);
	}
	void drift_orientation(sz i, fl alpha, fl beta) {
		const qt ave = average_orientation();
		bird& b = particle[i];
		const qt fi1 = draw_quaternion();
		const qt fi2 = draw_quaternion();
		const qt p = div(mul(fi1, b.pbest_orientation) + mul(fi2, gbest_orientation), fi1 + fi2);
		const fl rdn = random_fl(0, 1, g);
		const qt p1 = ave - b.current_orientation, p2 = p - b.current_orientation;
		const vec tmp_v = rdn * (alpha * vec_abs(quaternion_to_angle(p1))) + beta * quaternion_to_angle(p2); // = (α|·|)·rdn
		quaternion_increment(b.current_orientation, tmp_v);
	}
	void drift_torsion(sz i, sz which, fl alpha, fl beta) {
		const fl ave = average_torsion(which);
		bird& b = particle[i];
		const fl fi1 = random_fl(0, 1, g), fi2 = random_fl(0, 1, g);
		const fl p = (fi1 * b.pbest_torsion[which] + fi2 * gbest_torsion[which]) / (fi1 + fi2);
		std::log(1.0 / random_fl(0, 1, g)); // unused, as upstream
		const fl rdn = random_fl(0, 1, g);
		const fl V = alpha * std::fabs(ave - b.current_torsion[which]) * rdn + beta * (p - b.current_torsion[which]);
		fl& t = b.current_torsion[which];
		t = normalized_angle(t + V);
		if (std::isnan(t)) t = random_fl(-pi, pi, g);
		if (std::isinf(t)) t = random_fl(-pi, pi, g);
	}

	void load_current(output_type& c, sz y) const {
		ligand_conf& l = c.c.ligands[0];
		l.rigid.position = particle[y].current_position;
		l.rigid.orientation = particle[y].current_orientation;
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = particle[y].current_torsion[z];
	}
	void store_current(sz y, const output_type& c) {
		const ligand_conf& l = c.c.ligands[0];
		particle[y].current_position = l.rigid.position;
		particle[y].current_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) particle[y].current_torsion[z] = l.torsions[z];
	}
	void load_pbest(output_type& c, sz y) const {
		ligand_conf& l = c.c.ligands[0];
		l.rigid.position = particle[y].pbest_pos;
		l.rigid.orientation = particle[y].pbest_orientation;
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = particle[y].pbest_torsion[z];
	}
	void update_bests(sz y, const output_type& c) {
		const ligand_conf& l = c.c.ligands[0];
		if (c.e < particle[y].pbest_fit) {
			particle[y].pbest_fit = c.e;
			particle[y].pbest_pos = l.rigid.position;
			particle[y].pbest_orientation = l.rigid.orientation;
			VINA_FOR_IN(z, l.torsions) particle[y].pbest_torsion[z] = l.torsions[z];
		}
		if (c.e < gbest_fit) {
			gbest_fit = c.e;
			gbest_position = l.rigid.position;
			gbest_orientation = l.rigid.orientation;
			VINA_FOR_IN(z, l.torsions) gbest_torsion[z] = l.torsions[z];
		}
	}
	void copy_gbest_to(output_type& c) const {
		ligand_conf& l = c.c.ligands[0];
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = gbest_torsion[z];
		l.rigid.orientation = gbest_orientation;
		l.rigid.position = gbest_position;
		c.e = gbest_fit;
	}
	void sort_by_pbest(std::vector<int>& num) const { // RDPSOVina sortParticle: bubble sort, ties keep order
		const int n = int(particle.size());
		std::vector<double> fitness(n);
		for (int i = 0; i < n; i++) { fitness[i] = particle[i].pbest_fit; num[i] = i; }
		for (int i = 0; i < n - 1; i++)
			for (int j = 1; j < n - i; j++)
				if (fitness[j - 1] > fitness[j]) { std::swap(num[j - 1], num[j]); std::swap(fitness[j - 1], fitness[j]); }
	}
};

struct ctx {
	model& tmp_m;
	const precalculate_byatom& p;
	const igrid& ig;
	change& g;
	const vec& v; // hunt_cap
	const quasi_newton& full;
	const quasi_newton& rough; // max_steps * 1 / 10
	int& evalcount;
	fl eval(output_type& c) const { tmp_m.set(c.c); return tmp_m.eval_deriv(p, ig, v, g); } // 1.1.2 eval_deriv(c)
};

// RDPSOVina markov_mutate_conf (amplitude 2): one random move, then rough and full local search if they help.
// m is only read (gyration radius); the searches run on a copy, as upstream, so m's coordinates stay as they were.
inline void markov(output_type& candidate, const model& m, rng& generator, const ctx& x) {
	sz n = count_mutable_entities(candidate.c);
	if (n == 0) return;
	int which = random_int(0, int(n - 1), generator); // RDPSOVina: a signed int here
	const fl amplitude = 2;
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
		if (which >= 0 && sz(which) < candidate.c.ligands[i].torsions.size())
			candidate.c.ligands[i].torsions[which] = random_fl(-pi, pi, generator);
		which -= int(candidate.c.ligands[i].torsions.size());
		tmp_m.set(candidate.c);
		candidate.e = tmp_m.eval_deriv(x.p, x.ig, x.v, x.g);
		output_type tmp_1 = candidate;
		x.rough(tmp_m, x.p, x.ig, tmp_1, x.g, x.v, x.evalcount);
		if (tmp_1.e < candidate.e) {
			candidate = tmp_1;
			output_type tmp_2 = candidate;
			x.full(tmp_m, x.p, x.ig, tmp_2, x.g, x.v, x.evalcount);
			if (tmp_2.e < candidate.e)
				candidate = tmp_2;
		}
	}
	VINA_FOR_IN(i, candidate.c.flex) { // int vs size comparison as upstream: negative which never matches
		if (which >= 0 && sz(which) < candidate.c.flex[i].torsions.size()) { candidate.c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return; }
		which -= int(candidate.c.flex[i].torsions.size());
	}
}

} // namespace pso_family

#endif
