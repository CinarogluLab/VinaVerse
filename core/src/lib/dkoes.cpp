/*

   vinaverse: dkoes_scoring receptor-ligand desolvation (dkoes.h).

*/

#include "dkoes.h"
#include "potentials.h"

static const fl dkoes_cutoff_sqr = 8.0 * 8.0;

void dkoes_grid::receptor_params(const model& m) {
	rec_s.assign(m.grid_atoms.size(), 0);
	rec_v.assign(m.grid_atoms.size(), 0);
	VINA_FOR_IN(b, m.grid_atoms)
		if (dkoes_desolvation_atom(m.grid_atoms[b])) {
			rec_s[b] = dkoes_solvation(m.grid_atoms[b]);
			rec_v[b] = dkoes_volume(m.grid_atoms[b]);
		}
}

void dkoes_grid::build_maps(const model& m, const grid_dims& gd_) {
	exact = false;
	gd = gd_;
	receptor_params(m);
	const szv_grid cells(m, szv_grid_dims(gd), dkoes_cutoff_sqr);
	gv.init(gd);
	gs.init(gd);
	VINA_FOR(z, gv.m_data.dim2())
		VINA_FOR(y, gv.m_data.dim1())
			VINA_FOR(x, gv.m_data.dim0()) {
				const vec p = gv.index_to_argument(x, y, z);
				fl sum_v = 0, sum_s = 0;
				const szv& near = cells.possibilities(p);
				VINA_FOR_IN(k, near) {
					const sz b = near[k];
					const fl r2 = vec_distance_sqr(p, m.grid_atoms[b].coords);
					if (r2 < dkoes_cutoff_sqr) {
						const fl g = dkoes_gauss(r2);
						sum_v += rec_v[b] * g;
						sum_s += rec_s[b] * g;
					}
				}
				gv.m_data(x, y, z) = sum_v;
				gs.m_data(x, y, z) = sum_s;
			}
}

void dkoes_grid::build_exact(const model& m, const grid_dims& gd_) {
	exact = true;
	gd = gd_;
	receptor_params(m);
	sgrid = szv_grid(m, szv_grid_dims(gd), dkoes_cutoff_sqr);
}

fl dkoes_grid::atom_energy(const model& m, sz i, vec* deriv) const {
	const atom& a = m.atoms[i];
	if (deriv) deriv->assign(0);
	if (!dkoes_desolvation_atom(a)) return 0;
	const fl sa = dkoes_solvation(a), va = dkoes_volume(a);
	if (!exact) {
		vec dv, ds;
		const fl e = sa * gv.evaluate(m.coords[i], 0, max_fl, dv) + va * gs.evaluate(m.coords[i], 0, max_fl, ds);
		if (deriv) *deriv = sa * dv + va * ds;
		return e;
	}
	// as non_cache: atoms outside the box are scored at the nearest box point (no gradient along clamped axes)
	vec x = m.coords[i];
	bool clamped[3] = {false, false, false};
	VINA_FOR(d, 3)
		if (gd[d].n_voxels > 0) {
			if (x[d] < gd[d].begin) { x[d] = gd[d].begin; clamped[d] = true; }
			else if (x[d] > gd[d].end) { x[d] = gd[d].end; clamped[d] = true; }
		}
	fl e = 0;
	vec grad(0, 0, 0);
	const szv& near = sgrid.possibilities(x);
	VINA_FOR_IN(k, near) {
		const sz b = near[k];
		const vec r = x - m.grid_atoms[b].coords;
		const fl r2 = sqr(r);
		if (r2 < dkoes_cutoff_sqr) {
			const fl pe = (sa * rec_v[b] + rec_s[b] * va) * dkoes_gauss(r2);
			e += pe;
			grad += (-pe / (2 * sqr(dkoes_desolvation_sigma))) * r;
		}
	}
	if (deriv) {
		VINA_FOR(d, 3) if (clamped[d]) grad[d] = 0;
		*deriv = grad;
	}
	return e;
}

fl dkoes_grid::eval(const model& m, fl v) const {
	fl e = base->eval(m, v), d = 0;
	VINA_FOR(i, m.num_movable_atoms()) d += atom_energy(m, i, NULL);
	return e + weight * d;
}

fl dkoes_grid::eval_deriv(model& m, fl v) const {
	fl e = base->eval_deriv(m, v), d = 0; // base sets m.minus_forces
	VINA_FOR(i, m.num_movable_atoms()) {
		vec g;
		d += atom_energy(m, i, &g);
		m.minus_forces[i] += weight * g;
	}
	return e + weight * d;
}

fl dkoes_grid::gradient_error(const model& m_in, fl h, sz* skipped) const {
	model m = m_in;
	fl worst = 0;
	VINA_FOR(i, m.num_movable_atoms()) {
		vec g;
		const fl e0 = atom_energy(m, i, &g);
		VINA_FOR(k, 3) {
			const fl x0 = m.coords[i][k];
			m.coords[i][k] = x0 + h; const fl ep = atom_energy(m, i, NULL);
			m.coords[i][k] = x0 - h; const fl em = atom_energy(m, i, NULL);
			m.coords[i][k] = x0;
			// a step across the 8 Å cutoff or a map cell face (gradient jumps there) makes the one-sided differences disagree
			if (std::abs((ep - e0) - (e0 - em)) / h > 1e-3) { if (skipped) ++*skipped; continue; }
			worst = (std::max)(worst, std::abs((ep - em) / (2 * h) - g[k]));
		}
	}
	return worst;
}

fl dkoes_grid::energy(const model& m) const {
	fl e = 0;
	VINA_FOR(i, m.num_movable_atoms()) e += atom_energy(m, i, NULL);
	return e;
}
