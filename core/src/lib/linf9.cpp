/*

   Lin_F9's metal bond term — see linf9.h for provenance and the form.

*/

#include <algorithm>
#include <cmath>

#include "linf9.h"
#include "potentials.h"   // slope_step

// SI Table S7: Lin_F9 tunes a radius per metal (Vina uses 1.2 for all of them). Fe is tuned on iron(III).
fl linf9_metal_radius(sz ad_type) {
	switch (ad_type) {
		case AD_TYPE_Zn: return 3.2;
		case AD_TYPE_Ca: return 3.3;
		case AD_TYPE_Fe: return 2.8;
		case AD_TYPE_Mn: return 3.4;
		default: return -1;
	}
}

bool linf9_is_known_metal(sz ad_type) { return linf9_metal_radius(ad_type) >= 0; }

// The paper says the metal bond term pairs a metal with "polar atoms (N and O atom types) of the ligand", but the
// Lin_F9 binary also pairs it with sulfur: on 3hs4 (carbonic anhydrase II + acetazolamide + Zn) the oracle's raw
// Mbond is 1.99220, which is N/O (1.38359) plus one thiadiazole S at r = 3.048 A (0.60861). AD type S, not SA.
bool linf9_is_mbond_polar(sz el_type) {
	return el_type == EL_TYPE_N || el_type == EL_TYPE_O || el_type == EL_TYPE_S;
}

linf9_grid::linf9_grid() : base(NULL), weight(-3.356), good(-2.7), bad(-1.3),
                           hbond_weight(-0.170027), hbond_good(-0.7), hbond_bad(0) { }

void linf9_grid::setup(const model& m) {
	rec_metals.clear(); lig_metals.clear(); rec_polars.clear(); lig_polars.clear();
	VINA_FOR_IN(i, m.grid_atoms) {
		const atom& a = m.grid_atoms[i];
		const fl r = linf9_metal_radius(a.ad);
		if (r >= 0) { linf9_metal_atom me = {atom_index(i, true), r}; rec_metals.push_back(me); }
		else if (linf9_is_mbond_polar(a.el) && a.xs < XS_TYPE_SIZE) {
			linf9_polar_atom p = {atom_index(i, true), xs_radius(a.xs)}; rec_polars.push_back(p);
		}
	}
	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms[i];
		const fl r = linf9_metal_radius(a.ad);
		if (r >= 0) { linf9_metal_atom me = {atom_index(i, false), r}; lig_metals.push_back(me); }
		else if (linf9_is_mbond_polar(a.el) && a.xs < XS_TYPE_SIZE) {
			linf9_polar_atom p = {atom_index(i, false), xs_radius(a.xs)}; lig_polars.push_back(p);
		}
	}
	// drop the lists that can form no cross pair, so the hot loop stays empty in the common metal-free case
	if (rec_metals.empty()) lig_polars.clear();
	if (lig_metals.empty()) rec_polars.clear();

	// SA-acceptor correction: AD "SA" atoms on one side, hydrogen-bond donors on the other
	rec_sa.clear(); lig_sa.clear(); rec_donors.clear(); lig_donors.clear();
	// xs_radius() is only defined below XS_TYPE_SIZE: hydrogens keep an unset XS type and W (water) dummies are
	// assigned XS_TYPE_SIZE, so the type must be checked before the radius is read. Lin_F9's four metals are
	// excluded from the donor lists: Vina types a metal as a hydrogen-bond donor and Lin_F9 does not, and leaving
	// them in would also score a metal-SA pair twice, once here and once as Mbond.
	VINA_FOR_IN(i, m.grid_atoms) {
		const atom& a = m.grid_atoms[i];
		if (a.xs >= XS_TYPE_SIZE) continue;
		if (a.ad == AD_TYPE_SA) { linf9_polar_atom p = {atom_index(i, true), xs_radius(a.xs)}; rec_sa.push_back(p); }
		else if (xs_is_donor(a.xs) && !linf9_is_known_metal(a.ad)) { linf9_polar_atom p = {atom_index(i, true), xs_radius(a.xs)}; rec_donors.push_back(p); }
	}
	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms[i];
		if (a.xs >= XS_TYPE_SIZE) continue;
		if (a.ad == AD_TYPE_SA) { linf9_polar_atom p = {atom_index(i, false), xs_radius(a.xs)}; lig_sa.push_back(p); }
		else if (xs_is_donor(a.xs) && !linf9_is_known_metal(a.ad)) { linf9_polar_atom p = {atom_index(i, false), xs_radius(a.xs)}; lig_donors.push_back(p); }
	}
	if (rec_sa.empty()) lig_donors.clear();
	if (lig_sa.empty()) rec_donors.clear();
	rec_sa_grid.clear(8.0);
	VINA_FOR_IN(i, rec_sa) rec_sa_grid.insert(m.atom_coords(rec_sa[i].atom), i);
	rec_donor_grid.clear(8.0);
	VINA_FOR_IN(i, rec_donors) rec_donor_grid.insert(m.atom_coords(rec_donors[i].atom), i);
}

// Lin_F9 counts AD-SA atoms as hydrogen-bond acceptors; Vina does not, and XS typing cannot express the
// difference (AD S and SA share XS_TYPE_S_P). These pairs are therefore added on top of the standard h-bond
// term, with the same form and Lin_F9's h-bond weight. Verified: on 1iep this is exactly the 0.70254 raw
// (-0.11946 kcal/mol) by which the Lin_F9 binary's h-bond slot exceeds the stock term.
fl linf9_grid::sa_hbond(const model& m, fl* raw, vecv* minus_forces) const {
	const fl cutoff = 8.0;
	fl e = 0;
	szv cand;
	for (int side = 0; side < 2; ++side) {
		const sz n_outer = side ? lig_sa.size() : lig_donors.size();
		for (sz oi = 0; oi < n_outer; ++oi) {
			const vec& query_pt = side ? m.atom_coords(lig_sa[oi].atom) : m.atom_coords(lig_donors[oi].atom);
			(side ? rec_donor_grid : rec_sa_grid).query(query_pt, cand);
			for (sz ci = 0; ci < cand.size(); ++ci) {
				const linf9_polar_atom& sa_atom = side ? lig_sa[oi] : rec_sa[cand[ci]];
				const linf9_polar_atom& don_atom = side ? rec_donors[cand[ci]] : lig_donors[oi];
				const vec& S = m.atom_coords(sa_atom.atom);
				const vec& D = m.atom_coords(don_atom.atom);
				const vec w = S - D;
				const fl r2 = sqr(w);
				if (r2 >= cutoff * cutoff) continue;
				const fl r = std::sqrt(r2);
				const fl d = r - (sa_atom.radius + don_atom.radius);
				const fl st = slope_step(hbond_bad, hbond_good, d);
				if (st == 0) continue;
				if (raw) *raw += st;
				e += hbond_weight * st;
				if (minus_forces && d > hbond_good && d < hbond_bad) {
					const fl dE_dr = hbond_weight / (hbond_good - hbond_bad);
					const vec dr_dS = (1 / r) * w;
					if (!sa_atom.atom.in_grid) (*minus_forces)[sa_atom.atom.i] += dE_dr * dr_dS;
					if (!don_atom.atom.in_grid) (*minus_forces)[don_atom.atom.i] += (-dE_dr) * dr_dS;
				}
			}
		}
	}
	return e;
}

// E = weight * slope_step(bad, good, d), d = r - (R_metal + R_polar), over both receptor-metal x ligand-polar
// and ligand-metal x receptor-polar. Grid atoms are fixed, so only movable atoms take a force.
fl linf9_grid::pairs(const model& m, fl* raw, vecv* minus_forces) const {
	if (raw) *raw = 0;
	fl e = 0;
	for (int side = 0; side < 2; ++side) {
		const std::vector<linf9_metal_atom>& metals = side ? lig_metals : rec_metals;
		const std::vector<linf9_polar_atom>& polars = side ? rec_polars : lig_polars;
		VINA_FOR_IN(i, metals) {
			const linf9_metal_atom& me = metals[i];
			const vec& M = m.atom_coords(me.atom);
			VINA_FOR_IN(j, polars) {
				const linf9_polar_atom& p = polars[j];
				const vec& P = m.atom_coords(p.atom);
				const vec w = M - P;
				const fl r2 = sqr(w);
				const fl sum = me.radius + p.radius;
				const fl reach = sum + bad;          // step is 0 at and beyond d = bad
				if (reach <= 0 || r2 >= reach * reach) continue;
				const fl r = std::sqrt(r2);
				const fl d = r - sum;
				const fl s = slope_step(bad, good, d);
				if (raw) *raw += s;
				e += weight * s;
				if (minus_forces && d > good && d < bad) { // inside the ramp; flat elsewhere, so no force
					const fl dE_dr = weight / (good - bad);
					const vec dr_dM = (1 / r) * w;            // d r / d M; d r / d P is its negation
					if (!me.atom.in_grid) (*minus_forces)[me.atom.i] += dE_dr * dr_dM;
					if (!p.atom.in_grid) (*minus_forces)[p.atom.i] += (-dE_dr) * dr_dM;
				}
			}
		}
	}
	return e;
}

fl linf9_grid::eval(const model& m, fl v) const {
	return base->eval(m, v) + pairs(m, NULL, NULL) + sa_hbond(m, NULL, NULL);
}

fl linf9_grid::eval_deriv(model& m, fl v) const {
	const fl e = base->eval_deriv(m, v);   // sets m.minus_forces for movable atoms
	return e + pairs(m, NULL, &m.minus_forces) + sa_hbond(m, NULL, &m.minus_forces);
}

fl linf9_grid::raw_term(const model& m) const {
	fl raw = 0;
	pairs(m, &raw, NULL);
	return raw;
}

fl linf9_grid::sa_hbond_raw(const model& m) const {
	fl raw = 0;
	sa_hbond(m, &raw, NULL);
	return raw;
}

fl linf9_grid::gradient_error(const model& m_in, fl h) const {
	model m = m_in;
	vecv analytic(m.num_movable_atoms(), zero_vec);
	pairs(m, NULL, &analytic);
	sa_hbond(m, NULL, &analytic);   // both contributions, so neither gradient goes unchecked
	fl worst = 0;
	VINA_FOR(i, m.num_movable_atoms()) {
		VINA_FOR(k, 3) {
			const fl saved = m.coords[i][k];
			m.coords[i][k] = saved + h;
			const fl plus = pairs(m, NULL, NULL) + sa_hbond(m, NULL, NULL);
			m.coords[i][k] = saved - h;
			const fl minus = pairs(m, NULL, NULL) + sa_hbond(m, NULL, NULL);
			m.coords[i][k] = saved;
			const fl numeric = (plus - minus) / (2 * h);
			worst = (std::max)(worst, std::abs(analytic[i][k] - numeric));
		}
	}
	return worst;
}
