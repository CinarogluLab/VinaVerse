/*

   idock Monte Carlo + BFGS global search — see idock.h. Upstream behaviour kept on purpose is marked "idock:".

*/

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>

#include "idock.h"
#include "parallel.h"
#include "parallel_progress.h"
#include "quaternion.h"

namespace {

const vec authentic_v(1000, 1000, 1000); // no energy cap: idock caps nothing

// idock: a BRANCH frame that is a leaf holding a single heavy atom (rotor Y, plus hydrogens) is inactive. Vina
// keeps rotor Y in the parent's atom range (parse_pdbqt.cpp postprocess_branch), so that is a leaf segment with no
// heavy atom. Pre-order, the order of Vina's torsions and of idock's frames.
void mark_active(const branches& b, const model& m, std::vector<bool>& active) {
	VINA_FOR_IN(i, b) {
		sz heavy = 0;
		for (sz a = b[i].node.begin; a < b[i].node.end; ++a)
			if (m.movable_atom(a).el != EL_TYPE_H) ++heavy;
		active.push_back(!(b[i].children.empty() && heavy == 0));
		mark_active(b[i].children, m, active);
	}
}

struct search_space {
	model& m;
	const precalculate_byatom& p;
	const igrid& ig;
	std::vector<sz> torsion; // conf torsion index of each searched variable 6, 7, ...
	change tmp;
	search_space(model& m_, const precalculate_byatom& p_, const igrid& ig_, const std::vector<sz>& torsion_)
		: m(m_), p(p_), ig(ig_), torsion(torsion_), tmp(m_.get_size()) {}

	// idock ligand::evaluate: false when e >= e_upper_bound, and then g is left as it was.
	bool evaluate(const conf& c, fl e_upper_bound, fl& e, flv& g) {
		m.set(c);
		e = m.eval_deriv(p, ig, authentic_v, tmp);
		if (e >= e_upper_bound) return false;
		const ligand_change& lc = tmp.ligands[0];
		VINA_FOR(k, 3) {
			g[k] = lc.rigid.position[k];
			g[3 + k] = lc.rigid.orientation[k];
		}
		VINA_FOR_IN(t, torsion)
			g[6 + t] = lc.torsions[torsion[t]];
		return true;
	}

	// idock: c2 = c1 + alpha p, the orientation rotated by alpha p[3..5] (left product, no renormalisation)
	void step(const conf& c1, fl alpha, const flv& p, conf& c2) const {
		c2 = c1;
		ligand_conf& l2 = c2.ligands[0];
		const ligand_conf& l1 = c1.ligands[0];
		VINA_FOR(k, 3) l2.rigid.position[k] = l1.rigid.position[k] + alpha * p[k];
		l2.rigid.orientation = angle_to_quaternion(alpha * vec(p[3], p[4], p[5])) * l1.rigid.orientation;
		VINA_FOR_IN(t, torsion)
			l2.torsions[torsion[t]] = l1.torsions[torsion[t]] + alpha * p[6 + t];
	}
};

fl dot(const flv& a, const flv& b) {
	fl s = 0;
	VINA_FOR_IN(i, a) s += a[i] * b[i];
	return s;
}

} // namespace

// idock ligand::bfgs
output_type idock_mc::operator()(model& m, const precalculate_byatom& p, const igrid& ig, const vec& corner1,
                                 const vec& corner2, std::uint64_t seed) const {
	std::vector<bool> active;
	mark_active(m.get_ligand(0).children, m, active);
	std::vector<sz> torsion;
	VINA_FOR_IN(i, active)
		if (active[i]) torsion.push_back(i);
	search_space s(m, p, ig, torsion);

	const sz n = 6 + torsion.size();
	const fl e_upper_bound = 40 * fl(m.get_heavy_atom_movable_coords().size());
	const vec center = 0.5 * (corner1 + corner2);
	const vec span = corner2 - corner1; // idock: center + U(-1, 1) * span, i.e. up to a full span off-centre
	std::mt19937_64 rng(seed);
	std::uniform_real_distribution<float> uniform_11(-1.0f, 1.0f); // idock: float draws

	conf c0 = m.get_initial_conf(), c1 = c0, c2 = c0;
	flv g0(n, 0), g1(n, 0), g2(n, 0), pv(n), y(n), mhy(n);
	std::vector<flv> h(n, flv(n));
	fl e0, e1, e2;

	ligand_conf& l0 = c0.ligands[0];
	VINA_FOR(k, 3) l0.rigid.position[k] = center[k] + uniform_11(rng) * span[k];
	const float q[4] = {uniform_11(rng), uniform_11(rng), uniform_11(rng), uniform_11(rng)}; // left to right
	const float q_inv = 1.0f / std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
	l0.rigid.orientation = qt(q[0] * q_inv, q[1] * q_inv, q[2] * q_inv, q[3] * q_inv);
	VINA_FOR_IN(t, torsion)
		l0.torsions[torsion[t]] = uniform_11(rng);
	int evalcount = 0;
	s.evaluate(c0, e_upper_bound, e0, g0);
	++evalcount;
	output_type r(c0, e0);

	VINA_U_FOR(g, num_generations) {
		if (max_evals > 0 && evalcount >= max_evals) break;
		c1 = c0;
		VINA_FOR(k, 3) c1.ligands[0].rigid.position[k] += uniform_11(rng);
		s.evaluate(c1, e_upper_bound, e1, g1);
		++evalcount;

		VINA_FOR(i, n) VINA_FOR(j, n) h[i][j] = (i == j) ? 1 : 0;
		while (true) {
			VINA_FOR(i, n) {
				fl sum = 0;
				VINA_FOR(j, n) sum += h[i][j] * g1[j];
				pv[i] = -sum;
			}
			const fl pg1 = dot(pv, g1);
			fl alpha = 1;
			sz j;
			for (j = 0; j < 5; ++j) {
				s.step(c1, alpha, pv, c2);
				++evalcount;
				if (s.evaluate(c2, e1 + 0.0001 * alpha * pg1, e2, g2) && dot(pv, g2) >= 0.9 * pg1)
					break; // Wolfe conditions met
				alpha *= 0.1;
			}
			if (j == 5) break;

			VINA_FOR(i, n) y[i] = g2[i] - g1[i];
			VINA_FOR(i, n) {
				fl sum = 0;
				VINA_FOR(k, n) sum += h[i][k] * y[k];
				mhy[i] = -sum;
			}
			const fl yhy = -dot(y, mhy);
			const fl ryp = 1 / dot(y, pv);
			const fl pco = ryp * (ryp * yhy + alpha); // idock: p (not alpha p) in the update
			VINA_FOR(i, n)
				for (sz k = i; k < n; ++k)
					h[k][i] = h[i][k] += ryp * (mhy[i] * pv[k] + mhy[k] * pv[i]) + pco * pv[i] * pv[k];
			c1 = c2;
			e1 = e2;
			g1 = g2;
		}

		if (e1 < e0) { // idock: greedy acceptance (its comment says Metropolis)
			r = output_type(c1, e1);
			c0 = c1;
			e0 = e1;
		}
	}
	m.set(r.c);
	r.coords = m.get_heavy_atom_movable_coords();
	return r;
}

namespace {
struct idock_task {
	model m;
	std::uint64_t seed;
	output_type r;
	idock_task(const model& m_, std::uint64_t seed_) : m(m_), seed(seed_), r(m_.get_initial_conf(), 0) {}
};
typedef boost::ptr_vector<idock_task> idock_task_container;

struct idock_aux {
	const idock_mc* mc;
	const precalculate_byatom* p;
	const igrid* ig;
	const vec* corner1;
	const vec* corner2;
	parallel_progress* pg;
	idock_aux(const idock_mc* mc_, const precalculate_byatom* p_, const igrid* ig_, const vec* c1_, const vec* c2_,
	          parallel_progress* pg_) : mc(mc_), p(p_), ig(ig_), corner1(c1_), corner2(c2_), pg(pg_) {}
	void operator()(idock_task& t) const {
		t.r = (*mc)(t.m, *p, *ig, *corner1, *corner2, t.seed);
		if (pg) ++(*pg);
	}
};
bool by_energy(const output_type* a, const output_type* b) { return a->e < b->e; }
} // namespace

// idock main.cpp: results sorted by energy, then kept if at RMSD >= 2 Å (squared distance sum >= 4 N) from every
// better result, kept or not; at most num_saved_mins. Also used for GPU idock results (vina.cpp)
void idock_cluster(std::vector<const output_type*>& results, output_container& out, sz num_saved_mins) {
	std::sort(results.begin(), results.end(), by_energy);
	const fl required_square_error = 4 * fl(results.front()->coords.size());
	for (sz i = 0; i < results.size() && out.size() < num_saved_mins; ++i) {
		bool representative = true;
		for (sz j = 0; j < i && representative; ++j) {
			fl square_error = 0;
			VINA_FOR_IN(k, results[i]->coords)
				square_error += vec_distance_sqr(results[i]->coords[k], results[j]->coords[k]);
			representative = !(square_error < required_square_error);
		}
		if (representative)
			out.push_back(new output_type(*results[i]));
	}
}

// idock main.cpp: tasks seeded from one mt19937_64, results sorted, clustered at RMSD < 2 Å against all better ones
void parallel_idock::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                                const vec& corner1, const vec& corner2,
                                std::function<void(double)>* progress_callback) const {
	if (std::getenv("VINA_IDOCK_DEBUG") != NULL) { // active-torsion mapping, checked against idock's rule in tests
		std::vector<bool> active;
		mark_active(m.get_ligand(0).children, m, active);
		std::cerr << "idock: " << std::count(active.begin(), active.end(), true) << " of " << active.size()
		          << " torsions active\n";
	}
	parallel_progress pp(progress_callback);
	idock_aux aux(&mc, &p, &ig, &corner1, &corner2, (display_progress ? (&pp) : NULL));
	std::mt19937_64 rng(seed);
	idock_task_container tasks;
	VINA_FOR(i, num_tasks)
		tasks.push_back(new idock_task(m, rng()));
	if (display_progress)
		pp.init(num_tasks);
	parallel_iter<idock_aux, idock_task_container, idock_task, true> iter(&aux, num_threads);
	iter.run(tasks);

	std::vector<const output_type*> results;
	VINA_FOR_IN(i, tasks) results.push_back(&tasks[i].r);
	idock_cluster(results, out, num_saved_mins);
}
