/*

   AutoDock Koto (L-SHADE + Adam) global search — see koto.h. Upstream behaviour kept on purpose (parity with the
   patched oracle) is marked "Koto:".

*/

#include <algorithm>
#include <cmath>

#include "boost/random.hpp"
#include "coords.h"
#include "koto.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "quaternion.h"
#include "random.h"

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

namespace {

const fl beta1 = 0.5, beta2 = 0.999, sigma = 0.00000001, lr = 0.01; // Koto lshade.cpp

fl random_cauchy(fl mean, fl s, rng& generator) { // Koto random.cpp
	typedef boost::cauchy_distribution<fl> distr;
	boost::variate_generator<rng&, distr> r(generator, distr(mean, s));
	return r();
}

// Koto conf.h: output_type extended with the DE control parameters and the orientation as three angles
struct individual {
	output_type o;
	fl F, CR;
	vec rotor_angle;
	individual() : o(conf(), 0), F(0), CR(0), rotor_angle(0, 0, 0) {}
	explicit individual(const output_type& o_) : o(o_), F(0), CR(0), rotor_angle(0, 0, 0) {}
	fl x(int j) const { return j < 3 ? o.c.ligands[0].rigid.position[j] : o.c.ligands[0].torsions[j - 6]; } // j ∉ [3, 6)
};
bool by_energy(const individual& a, const individual& b) { return a.o.e < b.o.e; } // Koto MyCompare

struct energy_cal { // Koto energy.h: m.eval_deriv(p, ig, v, c, g) with v = (10, 10, 10)
	model& m;
	const precalculate_byatom& p;
	const igrid& ig;
	vec v;
	fl operator()(const conf& c, change& g) const { m.set(c); return m.eval_deriv(p, ig, v, g); }
};

void normalize_angles(vec& a) { // Koto MyNormalize (its asserts are compiled out)
	while (a[0] > 2 * pi) a[0] -= 2 * pi;
	while (a[0] < 0) a[0] += 2 * pi;
	while (a[1] > 2 * pi) a[1] -= 2 * pi;
	while (a[1] < -2 * pi) a[1] += 2 * pi;
	if (a[1] > pi && a[1] < 2 * pi) a[1] = 2 * pi - a[1];
	if (a[1] > -2 * pi && a[1] < -pi) a[1] = 2 * pi + a[1];
	if (a[1] > -pi && a[1] < 0) a[1] = -a[1];
	while (a[2] > 2 * pi) a[2] -= 2 * pi;
	while (a[2] < 0) a[2] += 2 * pi;
}

inline double clamp_unit(double v) { return v < -1.0 ? -1.0 : (v > 1.0 ? 1.0 : v); }

void quaternion_to_3angles(const output_type& x, vec& three) {
	const qt& q = x.c.ligands[0].rigid.orientation;
	double theta = 2 * std::acos(clamp_unit(q.R_component_1()));
	if (theta < 0.00000001) {
		three = vec(0, 0, 0);
	} else {
		const double sin_half = std::sin(theta / 2);
		vec qv;
		qv[0] = q.R_component_2() / sin_half;
		qv[1] = q.R_component_3() / sin_half;
		qv[2] = q.R_component_4() / sin_half;
		fl alpha = std::acos(clamp_unit(qv[2]));
		fl beta = 0;
		const fl sin_alpha = std::sin(alpha);
		if (sin_alpha > epsilon_fl) {
			fl sin_beta = qv[1] / sin_alpha;
			fl cos_beta = clamp_unit(qv[0] / sin_alpha);
			if (sin_beta > 0) beta = std::acos(cos_beta);
			else if (sin_beta < 0) beta = 2 * pi - std::acos(cos_beta);
		}
		three[0] = theta;
		three[1] = alpha;
		three[2] = beta;
	}
}

qt three_angles_to_quaternion(const vec& three) { // Koto threeangles_to_quaternion + the qt built from it
	double quater[4];
	if (std::fabs(three[0] - 0.0) < 1e-6) {
		quater[0] = quater[1] = quater[2] = quater[3] = 0;
	} else {
		quater[0] = three[0] / 2;
		quater[1] = std::sin(three[1]) * std::cos(three[2]);
		quater[2] = std::sin(three[1]) * std::sin(three[2]);
		quater[3] = std::cos(three[1]);
	}
	const fl cos_theta = std::cos(quater[0]), sin_theta = std::sin(quater[0]);
	return qt(cos_theta, quater[1] * sin_theta, quater[2] * sin_theta, quater[3] * sin_theta);
}

// Koto increment_position / increment_orientation / increment_torsions: one Adam step from gradient g
void adam_vec(vec& V, vec& S, const vec& d, fl b1_corr, fl b2_corr, vec& step) {
	VINA_FOR(k, 3) {
		V[k] = beta1 * V[k] + (1 - beta1) * d[k];
		S[k] = beta2 * S[k] + (1 - beta2) * (d[k] * d[k]);
		const fl Vc = V[k] / b1_corr;
		fl Sc = S[k] / b2_corr;
		Sc = std::sqrt(Sc);
		Sc += sigma;
		step[k] = Vc / Sc;
	}
}
void adam_step(conf& c, const change& g, vec& Vp, vec& Sp, vec& Vo, vec& So, flv& Vt, flv& St, unsigned t) {
	const fl b1_corr = 1 - std::pow(beta1, t);
	const fl b2_corr = 1 - std::pow(beta2, t);
	vec step;
	adam_vec(Vp, Sp, g.ligands[0].rigid.position, b1_corr, b2_corr, step);
	VINA_FOR(k, 3) c.ligands[0].rigid.position[k] = c.ligands[0].rigid.position[k] - lr * step[k];
	adam_vec(Vo, So, g.ligands[0].rigid.orientation, b1_corr, b2_corr, step);
	vec rotation = -lr * step;
	quaternion_increment(c.ligands[0].rigid.orientation, rotation);
	const flv& d = g.ligands[0].torsions;
	VINA_FOR_IN(i, Vt) { // Koto: Vt/St sized by degrees of freedom, as torsions_* in adam_cal.h
		Vt[i] = beta1 * Vt[i] + (1 - beta1) * d[i];
		St[i] = beta2 * St[i] + (1 - beta2) * (d[i] * d[i]);
		const fl Vc = Vt[i] / b1_corr;
		fl Sc = St[i] / b2_corr;
		Sc = std::sqrt(Sc);
		Sc += sigma;
		const fl torsion_ = lr * (Vc / Sc);
		c.ligands[0].torsions[i] -= normalized_angle(torsion_);
		normalize_angle(c.ligands[0].torsions[i]);
	}
}

struct lshade_state { // Koto lshade_aux
	int po_size, po_size_min, A_size, H_size;
	double p;
	int dim, NFE, MAX_NFE, best_index;
	std::vector<double> M_CR, M_F;
	int k;
	std::vector<individual> A, now, mut;
	explicit lshade_state(const model& m) : H_size(5), p(0.1), NFE(0), k(0) {
		dim = int(m.ligand_degrees_of_freedom(0)) + 6;
		po_size = dim * 8;
		po_size_min = 4;
		now.resize(po_size);
		mut.resize(po_size);
		MAX_NFE = po_size * 600;
		A_size = po_size;
		M_CR.assign(H_size, 0.5);
		M_F.assign(H_size, 0.5);
		best_index = -1;
	}

	// Koto mutate_cross1: current-to-pbest/1 with archive, binomial crossover
	void mutate_cross(const energy_cal& energy, rng& generator, const vec& corner1, const vec& corner2, change& g) {
		fl best_e = max_fl;
		best_index = -1;
		const int size = int(now.size());
		for (int i = 0; i < size; i++) {
			NFE++;
			const int r_i = random_int(0, H_size - 1, generator);
			individual& cur = now[i];
			cur.CR = random_normal(M_CR[r_i], 0.1, generator);
			if (cur.CR > 1) cur.CR = 1;
			else if (cur.CR < 0) cur.CR = 0;
			cur.F = random_cauchy(M_F[r_i], 0.05, generator);
			while (cur.F <= 0) cur.F = random_cauchy(M_F[r_i], 0.05, generator);
			if (cur.F > 1) cur.F = 1;
			const int pbest = random_int(0, int(p * size - 1), generator); // Koto: double → int truncation
			int index1 = random_int(0, size - 1, generator);
			while (i == index1) index1 = random_int(0, size - 1, generator);
			int index2 = random_int(0, size + int(A.size()) - 1, generator);
			while (index1 == index2 || index2 == i) index2 = random_int(0, size + int(A.size()) - 1, generator);
			bool isA = false;
			if (index2 >= size) { index2 -= size; isA = true; }
			const individual& b = now[pbest];
			const individual& r1 = now[index1];
			const individual& r2 = isA ? A[index2] : now[index2];
			individual& t = mut[i];
			const int dim_j = random_int(0, dim - 1, generator);
			for (int j = 0; j < dim; j++) {
				const double p_cr = random_fl(0, 1.0, generator);
				const bool cross = p_cr < cur.CR || j == dim_j;
				if (j < 3) {
					fl& x = t.o.c.ligands[0].rigid.position[j];
					x = cross ? cur.x(j) + cur.F * (b.x(j) - cur.x(j)) + cur.F * (r1.x(j) - r2.x(j)) : cur.x(j);
					if (cross) {
						if (x < corner1[j]) x = corner1[j];
						else if (x > corner2[j]) x = corner2[j];
					}
				} else if (j < 6) {
					const int a = j - 3;
					t.rotor_angle[a] = cross ? cur.rotor_angle[a] + cur.F * (b.rotor_angle[a] - cur.rotor_angle[a]) + cur.F * (r1.rotor_angle[a] - r2.rotor_angle[a])
					                         : cur.rotor_angle[a];
				} else {
					fl& x = t.o.c.ligands[0].torsions[j - 6];
					x = cross ? cur.x(j) + cur.F * (b.x(j) - cur.x(j)) + cur.F * (r1.x(j) - r2.x(j)) : cur.x(j);
					normalize_angle(x);
				}
			}
			normalize_angles(t.rotor_angle);
			t.o.c.ligands[0].rigid.orientation = three_angles_to_quaternion(t.rotor_angle);
			t.o.e = energy(t.o.c, g);
			if (t.o.e < best_e) { best_e = t.o.e; best_index = i; }
		}
	}

	// Koto select: greedy selection, Adam refinement of the best trial, success-history update, size reduction
	void select(const model& m, const energy_cal& energy, rng& generator, change& g) {
		std::vector<double> SCR, SF, improvement;
		int count_zero = 0;
		const int size = int(now.size());
		for (int i = 0; i < size; i++) {
			if (now[i].o.e <= mut[i].o.e) continue;
			A.push_back(now[i]);
			SCR.push_back(now[i].CR);
			SF.push_back(now[i].F);
			if (SCR.back() == 0) count_zero++;
			improvement.push_back(std::fabs(now[i].o.e - mut[i].o.e));
			now[i] = mut[i];
		}
		const sz total_torsions = m.ligand_degrees_of_freedom(0);
		vec Vp(0, 0, 0), Sp(0, 0, 0), Vo(0, 0, 0), So(0, 0, 0);
		flv Vt(total_torsions, 0), St(total_torsions, 0);
		individual& best = mut[best_index];
		for (unsigned t = 1; t <= 40; t++) {
			best.o.e = energy(best.o.c, g);
			adam_step(best.o.c, g, Vp, Sp, Vo, So, Vt, St, t);
		}
		best.o.e = energy(best.o.c, g);
		quaternion_to_3angles(best.o, best.rotor_angle);
		if (now[best_index].o.e > best.o.e) now[best_index] = best;
		std::sort(now.begin(), now.end(), by_energy);
		if (!SCR.empty() && !SF.empty()) {
			double sum = 0;
			for (sz i = 0; i < improvement.size(); i++) sum += improvement[i];
			double nF = 0, dF = 0, nCR = 0, dCR = 0;
			for (sz i = 0; i < SCR.size(); i++) {
				const double Wi = improvement[i] / sum;
				nF += Wi * SF[i] * SF[i];
				nCR += Wi * SCR[i] * SCR[i];
				dF += Wi * SF[i];
				dCR += Wi * SCR[i];
			}
			M_F[k] = nF / dF;
			M_CR[k] = (int(SCR.size()) == count_zero) ? -1 : nCR / dCR;
			k++;
			if (k >= H_size) k = 0;
		}
		const int new_size = int(std::round(((po_size_min - po_size) * NFE / MAX_NFE) + po_size)); // Koto: integer division
		now.resize(new_size);
		mut.resize(new_size);
		const int A_size_cur = int(std::round(((po_size_min - A_size) * NFE / MAX_NFE) + A_size));
		while (int(A.size()) > A_size_cur)
			A.erase(A.begin() + random_int(0, int(A.size()) - 1, generator));
	}
};

} // namespace

// Koto lshade::operator()
void koto_lshade::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                             const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	fl best_e = max_fl;
	conf_size s = m.get_size();
	const energy_cal energy = {m, p, ig, vec(10, 10, 10)};
	lshade_state st(m);
	change g(s);
	output_type tmp_o(s, 0);
	for (int i = 0; i < st.po_size; i++) {
		tmp_o.c.randomize(corner1, corner2, generator); // Koto: the random orientation drawn here is replaced below
		individual tmp(tmp_o);
		tmp.rotor_angle[0] = random_fl(0, 2 * pi, generator);
		tmp.rotor_angle[1] = random_fl(0, pi, generator);
		tmp.rotor_angle[2] = random_fl(0, 2 * pi, generator);
		qt q = three_angles_to_quaternion(tmp.rotor_angle);
		quaternion_normalize(q);
		tmp.o.c.ligands[0].rigid.orientation = q;
		tmp.o.e = energy(tmp.o.c, g);
		st.now[i] = tmp;
		st.mut[i] = tmp;
		tmp_o = tmp.o;
	}
	std::sort(st.now.begin(), st.now.end(), by_energy);
	for (int gen = 0; gen < num_steps; gen++) {
		if (max_evals > 0 && st.NFE >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		st.mutate_cross(energy, generator, corner1, corner2, g);
		st.select(m, energy, generator, g);
		if (st.now[0].o.e < best_e || out.size() < num_saved_mins) {
			m.set(st.now[0].o.c);
			st.now[0].o.coords = m.get_heavy_atom_movable_coords();
			add_to_output_container(out, st.now[0].o, min_rmsd, num_saved_mins);
			if (st.now[0].o.e < best_e)
				best_e = st.now[0].o.e;
		}
	}
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e);
}

namespace {
struct koto_task {
	model m;
	output_container out;
	rng generator;
	koto_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<koto_task> koto_task_container;

struct koto_aux {
	const koto_lshade* ls;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	koto_aux(const koto_lshade* ls_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_, const vec* c2_,
	         parallel_progress* pg_) : ls(ls_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_) {}
	void operator()(koto_task& t) const {
		(*ls)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator);
		if (pg) ++(*pg);
	}
};
} // namespace

// Koto parallel_mc.cpp
void parallel_koto::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                               const vec& corner1, const vec& corner2, rng& generator,
                               std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	koto_aux aux(&ls, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	koto_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new koto_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<koto_aux, koto_task_container, koto_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks)
		merge_output_containers(tasks[i].out, out, 2, ls.num_saved_mins);
	out.sort();
}
