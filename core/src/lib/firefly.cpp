/*

   Firefly algorithm global search, ported from FireflyVina2LS — see firefly.h. Upstream behaviour kept on purpose
   (parity with the oracle) is marked "FireflyVina:". Evaluation orders were checked against the oracle's own
   object code (2026-10-26): vec(a, b, c) evaluates c, b, a; random() draws the sign before the Levy step;
   levy() uses the double abs.

*/

#include <algorithm>
#include <cmath>
#include <mutex>

#include "coords.h"
#include "firefly.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "pso_family.h"
#include "quasi_newton.h"
#include "quaternion.h"
#include "random.h"

void merge_output_containers(const output_container& in, output_container& out, fl min_rmsd, sz max_size); // parallel_mc.cpp

struct firefly_rand {
	pso_family::libc_rand r; // FireflyVina: rand() is never seeded (glibc seed 1)
	std::mutex lock;
	int next() { std::lock_guard<std::mutex> l(lock); return r.next(); }
};

namespace {

const double max_double = 1.7976931348623158e+308;

// FireflyVina kmeans.cpp, one-dimensional (the fireflies' energies): returns the lowest-energy firefly of each
// of the 3 clusters
struct kmeans {
	struct point { int id, cluster; double value; };
	struct cluster {
		int id;
		double centroid;
		std::vector<point> points;
		int last_removed; // id left in an emptied vector's storage, which upstream reads (see best())
	};
	std::vector<cluster> clusters;

	int nearest(const point& p) const { // Euclidean distance as upstream: sqrt(pow(d, 2))
		double min_dist = std::sqrt(std::pow(clusters[0].centroid - p.value, 2.0));
		int id = clusters[0].id;
		for (sz i = 1; i < clusters.size(); i++) {
			const double dist = std::sqrt(std::pow(clusters[i].centroid - p.value, 2.0));
			if (dist < min_dist) {
				min_dist = dist;
				id = clusters[i].id;
			}
		}
		return id;
	}
	// FireflyVina: an emptied cluster's points[0] is read (undefined behaviour); its storage still holds the id of
	// the last point erased from it, which is what the port returns
	int best(const cluster& c) const {
		if (c.points.empty()) return c.last_removed;
		double min = c.points[0].value;
		int r = c.points[0].id;
		VINA_FOR_IN(j, c.points)
			if (min > c.points[j].value) {
				min = c.points[j].value;
				r = c.points[j].id;
			}
		return r;
	}
	void run(const std::vector<double>& fits, firefly_rand& crand, int out[3]) {
		const int total = int(fits.size());
		std::vector<point> all(total);
		VINA_FOR(x, fits.size()) all[x] = point{int(x), 0, fits[x]};
		std::vector<int> used;
		for (int i = 1; i <= 3; i++)
			while (true) {
				const int index = crand.next() % total;
				if (std::find(used.begin(), used.end(), index) == used.end()) {
					used.push_back(index);
					all[index].cluster = i;
					cluster c = {i, all[index].value, std::vector<point>(1, all[index]), -1};
					clusters.push_back(c);
					break;
				}
			}
		for (int iter = 1;; iter++) {
			bool done = true;
			for (int i = 0; i < total; i++) {
				const int current = all[i].cluster;
				const int near = nearest(all[i]);
				if (current != near) {
					if (current != 0)
						VINA_FOR_IN(j, clusters)
							if (clusters[j].id == current) { // erase the first point with this id
								std::vector<point>& ps = clusters[j].points;
								VINA_FOR_IN(k, ps)
									if (ps[k].id == all[i].id) {
										clusters[j].last_removed = ps.back().id; // storage of the destroyed tail element
										ps.erase(ps.begin() + k);
										break;
									}
							}
					VINA_FOR_IN(j, clusters)
						if (clusters[j].id == near) {
							point moved = all[i];
							moved.cluster = near;
							clusters[j].points.push_back(moved);
						}
					all[i].cluster = near;
					done = false;
				}
			}
			VINA_FOR_IN(j, clusters) {
				const sz size = clusters[j].points.size();
				if (size > 0) {
					double sum = 0.0;
					VINA_FOR(q, size) sum += clusters[j].points[q].value;
					clusters[j].centroid = sum / size;
				}
			}
			if (done || iter >= 100) break;
		}
		VINA_FOR(i, 3) out[i] = best(clusters[i]);
	}
};

struct swarm {
	struct lampyridae {
		double current_fit;
		vec current_position;
		qt current_orientation;
		flv current_torsion;
		double pbest_fit;
	};
	std::vector<lampyridae> fireflies;
	double gamma, beta, alpha, mu1, mu2, lbeta, sigma_u, sigma_v;
	vec corner1, corner2;
	rng g; // FireflyVina: a copy of the task generator, used only to re-randomise out-of-box fireflies
	// FireflyVina keeps these in class statics; per task here (see firefly.h)
	double gbest_fit;
	vec gbest_position;
	qt gbest_orientation;
	flv gbest_torsion;

	swarm(const firefly_search& par, const vec& c1, const vec& c2, rng& generator, const conf& c)
		: gamma(par.gamma), beta(par.beta), alpha(par.alpha), mu1(par.mu1), mu2(par.mu2), lbeta(par.lambda),
		  corner1(c1), corner2(c2), g(generator), gbest_fit(max_double), gbest_position(0, 0, 0),
		  gbest_orientation(0, 0, 0, 0), gbest_torsion(c.ligands[0].torsions.size(), 0) {
		// FireflyVina (levy_flight 1)
		sigma_u = std::pow(std::tgamma(1 + lbeta) * std::sin(pi * lbeta / 2)
		                   / (std::tgamma((1 + lbeta) / 2) * lbeta * std::pow(2, ((lbeta - 1) / 2))), 1 / lbeta);
		sigma_v = 1;
		const sz torsions = c.ligands[0].torsions.size();
		VINA_FOR(i, par.num_fireflies) {
			lampyridae f;
			f.current_fit = max_double;
			f.pbest_fit = max_double;
			f.current_position = random_in_box(corner1, corner2, generator);
			qt tmp_o = c.ligands[0].rigid.orientation;
			quaternion_increment(tmp_o, random_inside_sphere(generator));
			f.current_orientation = tmp_o;
			f.current_torsion.resize(torsions);
			VINA_FOR(x, torsions) f.current_torsion[x] = random_fl(-pi, pi, generator);
			fireflies.push_back(f);
		}
	}
	int number() const { return int(fireflies.size()); }
	double fit(int i) const { return fireflies[i].current_fit; }

	double levy(rng& generator) {
		const double u = random_normal(0, sigma_u, generator);
		const double v = random_normal(0, sigma_v, generator);
		return u / std::pow(std::abs(v), 1 / lbeta);
	}
	static int sign(double x) { return x > 0 ? 1 : (x < 0 ? -1 : 0); }
	double random(rng& generator) { // levy_flight 1: the sign is drawn first
		const int s = sign(random_fl(0, 1, generator) - 0.5);
		return s * levy(generator);
	}
	vec random_vec(rng& generator) { // FireflyVina: vec(alpha * random(), ×3), arguments evaluated z, y, x
		const fl z = alpha * random(generator);
		const fl y = alpha * random(generator);
		const fl x = alpha * random(generator);
		return vec(x, y, z);
	}
	void rebox(int i) { // FireflyVina: six separate checks, each on the possibly re-randomised position
		vec& p = fireflies[i].current_position;
		VINA_FOR(k, 3) if (p[k] < corner1[k]) p = random_in_box(corner1, corner2, g);
		VINA_FOR(k, 3) if (p[k] > corner2[k]) p = random_in_box(corner1, corner2, g);
	}
	void elite_beta(int master, int slave) { beta = std::exp(std::abs(fit(master) - fit(slave))) - 1; } // elite 1

	void move_position(int master, int slave, rng& generator) {
		const vec mp = fireflies[master].current_position, sp = fireflies[slave].current_position;
		const fl distance_sqr = sqr(mp[0] - sp[0]) + sqr(mp[1] - sp[1]) + sqr(mp[2] - sp[2]);
		elite_beta(master, slave);
		VINA_FOR(k, 3)
			fireflies[slave].current_position[k] += beta * (mp[k] - sp[k]) * std::exp(gamma * distance_sqr * (-1))
			                                        + alpha * random(generator);
		rebox(slave);
	}
	void move_position_randomly(int i, rng& generator) {
		VINA_FOR(k, 3) fireflies[i].current_position[k] += alpha * random(generator);
		rebox(i);
	}
	void move_orientation(int master, int slave, rng& generator) {
		const qt mo = fireflies[master].current_orientation, so = fireflies[slave].current_orientation;
		elite_beta(master, slave);
		const fl distance_sqr = quaternion_difference(mo, so).norm_sqr();
		const vec a = quaternion_to_angle(mo - so); // FireflyVina: the angle of an unnormalised difference
		const fl e = std::exp(gamma * distance_sqr * (-1));
		quaternion_increment(fireflies[slave].current_orientation, vec(beta * a[0] * e, beta * a[1] * e, beta * a[2] * e));
		quaternion_increment(fireflies[slave].current_orientation, random_vec(generator));
	}
	void move_orientation_randomly(int i, rng& generator) {
		quaternion_increment(fireflies[i].current_orientation, random_vec(generator));
	}
	// FireflyVina moveFireflyTorsion / moveFireflyTorsionRandomly: unreachable upstream, used by firefly_fixed
	void move_torsion(int master, int slave, rng& generator, sz which) {
		const fl mt = fireflies[master].current_torsion[which], st = fireflies[slave].current_torsion[which];
		const fl distance_sqr = sqr(mt - st);
		elite_beta(master, slave);
		fireflies[slave].current_torsion[which] += beta * (mt - st) * std::exp(gamma * distance_sqr * (-1)) + alpha * random(generator);
	}
	void move_torsion_randomly(int i, rng& generator, sz which) {
		fireflies[i].current_torsion[which] += alpha * random(generator);
	}

	void load(output_type& c, int y) const {
		ligand_conf& l = c.c.ligands[0];
		l.rigid.position = fireflies[y].current_position;
		l.rigid.orientation = fireflies[y].current_orientation;
		VINA_FOR_IN(z, l.torsions) l.torsions[z] = fireflies[y].current_torsion[z];
	}
	void store(int y, const output_type& c) {
		const ligand_conf& l = c.c.ligands[0];
		fireflies[y].current_fit = c.e;
		fireflies[y].current_position = l.rigid.position;
		fireflies[y].current_orientation = l.rigid.orientation;
		VINA_FOR_IN(z, l.torsions) fireflies[y].current_torsion[z] = l.torsions[z];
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

struct mutate_ctx {
	model& tmp_m;
	const precalculate_byatom& p;
	const igrid& ig;
	change& g;
	const vec& v; // hunt_cap
	const quasi_newton& full;
	const quasi_newton& rough;    // FireflyVina quasi_newton(..., int shrink = 5): max_steps * 5 / 10
	const quasi_newton& one_step; // FireflyVina quasi_newton(..., bool true): one BFGS step
	int& evalcount;
	std::vector<double>& personal_best; // FireflyVina firefly_search.cpp PersonalBest[1000], starts at max double
	firefly_rand& crand;
};

// FireflyVina update_2_and_3: candidates 2 and 3 take the best fireflies of the two clusters without the swarm best
void update_2_and_3(int order0, swarm& s, output_type& candidate_2, output_type& candidate_3, firefly_rand& crand) {
	std::vector<double> fits(s.number());
	VINA_FOR_IN(k, fits) fits[k] = s.fit(int(k));
	int cluster_best[3];
	kmeans().run(fits, crand, cluster_best);
	// FireflyVina: with tied energies other_cluster is overrun (all three differ from order0) or left
	// uninitialised (two equal it), both undefined; the port keeps the first two and zero-fills
	int other[2] = {0, 0};
	int count = 0;
	for (int k = 0; k < 3; k++)
		if (cluster_best[k] != order0 && count < 2)
			other[count++] = cluster_best[k];
	int second, third;
	if (s.fit(other[0]) < s.fit(other[1])) { second = other[0]; third = other[1]; }
	else { second = other[1]; third = other[0]; }
	s.load(candidate_2, second);
	candidate_2.e = s.fit(second);
	s.load(candidate_3, third);
	candidate_3.e = s.fit(third);
}

// FireflyVina firefly_mutate_conf (clustering, levy_flight, chaos, elite = 1). fix_torsions (firefly_fixed): the
// torsion branch sits at the ligand level, as in PSOVina2LS's pso_mutate, so a torsion pick moves that torsion.
void mutate(output_type& candidate, output_type& candidate_1, output_type& candidate_2, output_type& candidate_3,
            const model& m, rng& generator, swarm& s, mutate_ctx& x, unsigned step, bool fix_torsions) {
	const int cr = 20; // roughing condition
	s.gamma = s.mu1 * s.gamma * (1 - s.gamma); // chaos: logistic map (alpha's map only without Levy flights)
	s.alpha = s.alpha * 0.99;
	const sz n = pso_family::count_mutable_entities(candidate.c);
	if (n == 0) return;
	const int which_int = random_int(0, int(n - 1), generator);
	VINA_CHECK(which_int >= 0);
	const sz which = sz(which_int);
	enum { POSITION, ORIENTATION, TORSION } kind;
	sz torsion = 0;
	if (which == 0)
		kind = POSITION;
	else if (which == 1 && m.gyration_radius(0) > epsilon_fl)
		kind = ORIENTATION;
	else if (fix_torsions && which >= 2 && which - 2 < candidate.c.ligands[0].torsions.size()) {
		kind = TORSION;
		torsion = which - 2;
	} else
		return; // FireflyVina: torsion picks (and orientation picks at zero radius) reach no code (see firefly.h)

	for (int y = 0; y < s.number(); y++) {
		s.load(candidate, y);
		x.rough(x.tmp_m, x.p, x.ig, candidate, x.g, x.v, x.evalcount);
		if (candidate.e < s.fireflies[y].pbest_fit || step <= unsigned(cr)) {
			if (candidate.e < s.fireflies[y].pbest_fit)
				s.fireflies[y].pbest_fit = candidate.e;
			output_type tmp_2 = candidate;
			x.full(x.tmp_m, x.p, x.ig, tmp_2, x.g, x.v, x.evalcount);
			if (tmp_2.e < x.personal_best[y]) {
				x.personal_best[y] = tmp_2.e;
				s.store(y, tmp_2);
			}
			if (tmp_2.e < s.gbest_fit)
				s.set_gbest(tmp_2);
		}
	}
	std::vector<int> order(s.number());
	VINA_FOR_IN(k, order) order[k] = int(k);
	for (int t = 0; t < s.number() - 1; t++) // FireflyVina's exchange sort
		for (int u = t + 1; u < s.number(); u++)
			if (s.fit(order[t]) > s.fit(order[u]))
				std::swap(order[t], order[u]);
	update_2_and_3(order[0], s, candidate_2, candidate_3, x.crand);
	for (int k = 0; k < s.number(); k++)
		for (int j = 0; j < s.number(); j++)
			if (s.fit(k) > s.fit(order[j])) {
				if (kind == POSITION) s.move_position(order[j], k, generator);
				else if (kind == ORIENTATION) s.move_orientation(order[j], k, generator);
				else s.move_torsion(order[j], k, generator, torsion);
			}
	// elite: up to 20 random moves of the brightest firefly, kept only if one step of BFGS beats the swarm best
	const int b = order[0];
	const vec original_position = s.fireflies[b].current_position;
	const qt original_orientation = s.fireflies[b].current_orientation;
	const fl original_torsion = kind == TORSION ? s.fireflies[b].current_torsion[torsion] : 0;
	bool success = false;
	for (int t = 0; t < 20; t++) {
		if (kind == POSITION) {
			s.fireflies[b].current_position = original_position;
			s.move_position_randomly(b, generator);
		} else if (kind == ORIENTATION) {
			s.fireflies[b].current_orientation = original_orientation;
			s.move_orientation_randomly(b, generator);
		} else {
			s.fireflies[b].current_torsion[torsion] = original_torsion;
			s.move_torsion_randomly(b, generator, torsion);
		}
		output_type tmp_3 = candidate;
		s.load(tmp_3, b);
		x.one_step(x.tmp_m, x.p, x.ig, tmp_3, x.g, x.v, x.evalcount);
		if (tmp_3.e < s.gbest_fit) {
			x.personal_best[b] = tmp_3.e;
			s.store(b, tmp_3);
			s.set_gbest(tmp_3);
			success = true;
			break;
		}
	}
	if (!success) {
		if (kind == POSITION) s.fireflies[b].current_position = original_position;
		else if (kind == ORIENTATION) s.fireflies[b].current_orientation = original_orientation;
		else s.fireflies[b].current_torsion[torsion] = original_torsion;
	}
	s.copy_gbest_to(candidate_1);
}

// FireflyVina firefly_search.cpp: a Metropolis chain accepts its candidate and refines new minima into out
void chain_step(bool accept, output_type& tmp, const output_type& candidate, fl& best_e, output_container& out,
                model& m, const precalculate_byatom& p, const igrid& ig, change& g, const quasi_newton& full,
                const vec& authentic_v, int& evalcount, fl min_rmsd, sz num_saved_mins) {
	if (!accept) return;
	tmp = candidate;
	m.set(tmp.c); // FireflyVina: sets the search model, whose gyration radius scales orientation moves
	if (tmp.e < best_e || out.size() < num_saved_mins) {
		full(m, p, ig, tmp, g, authentic_v, evalcount);
		m.set(tmp.c);
		tmp.coords = m.get_heavy_atom_movable_coords();
		add_to_output_container(out, tmp, min_rmsd, num_saved_mins);
		if (tmp.e < best_e)
			best_e = tmp.e;
	}
}

} // namespace

void firefly_search::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator,
                                firefly_rand& crand) const {
	vec authentic_v(1000, 1000, 1000);
	conf_size s = m.get_size();
	change g(s);
	output_type tmp(s, 0), tmp_2(s, 0), tmp_3(s, 0);
	tmp.c.randomize(corner1, corner2, generator);
	tmp_2.c.randomize(corner1, corner2, generator);
	tmp_3.c.randomize(corner1, corner2, generator);
	fl best_e = max_fl, best_e_2 = max_fl, best_e_3 = max_fl;
	output_container out_2, out_3; // FireflyVina writes these to <out>_2.pdbqt / _3.pdbqt; not output here
	int evalcount = 0;
	quasi_newton full, rough, one_step;
	full.max_steps = local_steps;
	rough.max_steps = (local_steps * 5) / 10;
	one_step.max_steps = 1;
	output_type tmp_rough = tmp;
	swarm sw(*this, corner1, corner2, generator, tmp.c);
	std::vector<double> personal_best(num_fireflies, max_double);
	model tmp_m = m;
	mutate_ctx ctx = {tmp_m, p, ig, g, hunt_cap, full, rough, one_step, evalcount, personal_best, crand};

	double energy = 0;
	int count = 0;
	VINA_U_FOR(step, num_steps) {
		if (max_evals > 0 && evalcount >= max_evals && !out.empty()) break;
		if (increment_me)
			++(*increment_me);
		output_type candidate = tmp_rough;
		output_type candidate_1 = tmp, candidate_2 = tmp_2, candidate_3 = tmp_3;
		mutate(candidate, candidate_1, candidate_2, candidate_3, m, generator, sw, ctx, step, fix_torsions);
		tmp_rough = candidate;
		chain_step(step == 0 || pso_family::metropolis(tmp.e, candidate_1.e, temperature, generator), tmp, candidate_1,
		           best_e, out, m, p, ig, g, full, authentic_v, evalcount, min_rmsd, num_saved_mins);
		chain_step(step == 0 || pso_family::metropolis(tmp_2.e, candidate_2.e, temperature, generator), tmp_2,
		           candidate_2, best_e_2, out_2, m, p, ig, g, full, authentic_v, evalcount, min_rmsd, num_saved_mins);
		chain_step(step == 0 || pso_family::metropolis(tmp_3.e, candidate_3.e, temperature, generator), tmp_3,
		           candidate_3, best_e_3, out_3, m, p, ig, g, full, authentic_v, evalcount, min_rmsd, num_saved_mins);
		// FireflyVina stopping rule: 350 steps with an unchanged swarm best
		if (std::abs(sw.gbest_fit - energy) < 0.000001) {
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
struct firefly_task {
	model m;
	output_container out;
	rng generator;
	firefly_task(const model& m_, int seed) : m(m_), generator(static_cast<rng::result_type>(seed)) {}
};
typedef boost::ptr_vector<firefly_task> firefly_task_container;

struct firefly_aux {
	const firefly_search* firefly;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	firefly_rand* crand;
	firefly_aux(const firefly_search* f_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_,
	            const vec* c2_, parallel_progress* pg_, firefly_rand* crand_)
		: firefly(f_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_), crand(crand_) {}
	void operator()(firefly_task& t) const {
		(*firefly)(t.m, t.out, *p, *ig, *corner1, *corner2, NULL, t.generator, *crand);
		if (pg) ++(*pg);
	}
};
} // namespace

// FireflyVina parallel_firefly.cpp
void parallel_firefly::operator()(const model& m, output_container& out, const precalculate_byatom& p,
                                  const igrid& ig, const vec& corner1, const vec& corner2, rng& generator,
                                  std::function<void(double)>* progress_callback) const {
	parallel_progress pp(progress_callback);
	firefly_rand crand; // FireflyVina: one process-wide rand() stream
	firefly_aux aux(&firefly, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL), &crand);
	firefly_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new firefly_task(m, random_int(0, 1000000, generator)));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<firefly_aux, firefly_task_container, firefly_task, true> iter(&aux, num_threads);
	iter.run(tasks);
	VINA_FOR_IN(i, tasks) // FireflyVina: merged with min_rmsd = 1e-6
		merge_output_containers(tasks[i].out, out, 0.000001, firefly.num_saved_mins);
	out.sort();
}
