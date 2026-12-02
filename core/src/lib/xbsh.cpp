/*

   vinaverse: halogen-bond (XBSF) and sulfur σ-hole terms — see xbsh.h and docs/engines/vina_xbsh.md.

*/

#include <cmath>

#include "xbsh.h"

namespace {

const fl cutoff_sqr = 8.0 * 8.0; // Vina's interaction cutoff
const fl deg = 180.0 / pi;

// vinaSH everything.cpp: angle factor (a, b, v), angle cutoff, distance "good" for θ > 165, > 150, else
struct halogen_params { fl a, b, v, theta_min, good[3]; };
const halogen_params halogen[3] = {
	{0.14, -0.016, 2.46, 140, {-0.25, -0.15, -0.15}}, // Cl
	{0.23,  0.15,  2.42, 120, {-0.45, -0.35, -0.25}}, // Br
	{0.46,  0.29,  2.23, 120, {-0.55, -0.45, -0.35}}, // I
};
const fl sulfur_good = -0.2, sulfur_theta_bad = 140, sulfur_theta_good = 165; // sulfur_bond(-0.2, 165, 0, 140)

bool is_acceptor(const atom& a) { return a.ad == AD_TYPE_OA || a.ad == AD_TYPE_NA || a.ad == AD_TYPE_SA; }

// donor rule shared with the reference: halogen bonded to a carbon (the last one, as upstream);
// sulfur with exactly two bonds and at least one aromatic-carbon neighbour. Otherwise θ is always 0.
bool make_donor(const model& m, const atom& a, const atom_index& idx, xbsh_donor& d) {
	d.atom = idx;
	d.ref.clear();
	if (a.el == EL_TYPE_Cl || a.el == EL_TYPE_Br || a.el == EL_TYPE_I) {
		d.radius = xs_radius(a.xs); // after the element check: hydrogens have no XS type
		d.kind = (a.el == EL_TYPE_Cl) ? XBSH_CL : (a.el == EL_TYPE_Br) ? XBSH_BR : XBSH_I;
		VINA_FOR_IN(k, a.bonds)
			if (m.get_atom(a.bonds[k].connected_atom_index).el == EL_TYPE_C) {
				d.ref.clear();
				d.ref.push_back(a.bonds[k].connected_atom_index);
			}
		return !d.ref.empty();
	}
	if (a.el == EL_TYPE_S && a.bonds.size() == 2) {
		d.kind = XBSH_S;
		d.radius = xs_radius(a.xs);
		VINA_FOR_IN(k, a.bonds)
			if (m.get_atom(a.bonds[k].connected_atom_index).ad == AD_TYPE_A)
				d.ref.push_back(a.bonds[k].connected_atom_index);
		return !d.ref.empty();
	}
	return false;
}

// θ (degrees) between u = X − C and w = X − A, and its gradients w.r.t. u and w
fl angle_and_grad(const vec& u, const vec& w, vec& dtheta_du, vec& dtheta_dw) {
	const fl nu = u.norm(), nw = w.norm();
	fl c = (u * w) / (nu * nw); // vec * vec is the dot product
	c = c > 1 ? 1 : (c < -1 ? -1 : c);
	const fl s = std::sqrt(1 - c * c);
	if (s < 1e-12) {
		dtheta_du = dtheta_dw = zero_vec;
	} else {
		dtheta_du = (-deg / s) * ((1 / (nu * nw)) * w - (c / (nu * nu)) * u);
		dtheta_dw = (-deg / s) * ((1 / (nu * nw)) * u - (c / (nw * nw)) * w);
	}
	return std::acos(c) * deg;
}

} // namespace

xbsh_grid::xbsh_grid() : base(NULL) {
	weights[XBSH_CL] = -0.265;
	weights[XBSH_BR] = -0.32;
	weights[XBSH_I] = -0.40;
	weights[XBSH_S] = -0.32;
	VINA_FOR(k, XBSH_NUM) kind_on[k] = true;
}

void xbsh_grid::setup(const model& m) {
	lig_donors.clear(); rec_donors.clear(); lig_acceptors.clear(); rec_acceptors.clear();
	xbsh_donor d;
	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms[i];
		if (make_donor(m, a, atom_index(i, false), d) && kind_on[d.kind]) lig_donors.push_back(d);
		if (is_acceptor(a)) { xbsh_acceptor acc = {atom_index(i, false), xs_radius(a.xs), a.el}; lig_acceptors.push_back(acc); }
	}
	rec_donor_grid.clear(std::sqrt(cutoff_sqr));
	rec_acceptor_grid.clear(std::sqrt(cutoff_sqr));
	VINA_FOR_IN(i, m.grid_atoms) {
		const atom& a = m.grid_atoms[i];
		if (make_donor(m, a, atom_index(i, true), d) && kind_on[d.kind]) {
			rec_donor_grid.insert(a.coords, rec_donors.size());
			rec_donors.push_back(d);
		}
		if (is_acceptor(a)) {
			xbsh_acceptor acc = {atom_index(i, true), xs_radius(a.xs), a.el};
			rec_acceptor_grid.insert(a.coords, rec_acceptors.size());
			rec_acceptors.push_back(acc);
		}
	}
}

fl xbsh_grid::pairs(const model& m, fl raw[XBSH_NUM], vecv* minus_forces) const {
	VINA_FOR(k, XBSH_NUM) raw[k] = 0;
	fl e = 0;
	szv cand;
	for (int side = 0; side < 2; ++side) { // 0: ligand donor · receptor acceptor, 1: receptor donor · ligand acceptor
		const sz n_outer = side ? lig_acceptors.size() : lig_donors.size();
		for (sz oi = 0; oi < n_outer; ++oi) {
			const vec& query_pt = side ? m.atom_coords(lig_acceptors[oi].atom) : m.atom_coords(lig_donors[oi].atom);
			(side ? rec_donor_grid : rec_acceptor_grid).query(query_pt, cand);
			for (sz ci = 0; ci < cand.size(); ++ci) {
				const xbsh_donor& dn = side ? rec_donors[cand[ci]] : lig_donors[oi];
				const xbsh_acceptor& ac = side ? lig_acceptors[oi] : rec_acceptors[cand[ci]];
				const vec& X = m.atom_coords(dn.atom);
				if (side && dn.kind == XBSH_S && ac.el == EL_TYPE_S) continue; // S···S: ligand S is the donor
				const vec& A = m.atom_coords(ac.atom);
				const vec w = X - A;
				const fl r2 = sqr(w);
				if (r2 >= cutoff_sqr) continue;
				const fl r = std::sqrt(r2);
				const fl d = r - (dn.radius + ac.radius);
				if (d >= 0) continue; // distance factor is 0

				// θ: halogen uses its carbon; sulfur takes the largest angle over its aromatic neighbours
				sz best = 0;
				vec dth_du, dth_dw, tu, tw;
				fl theta = -1;
				VINA_FOR_IN(k, dn.ref) {
					const fl t = angle_and_grad(X - m.atom_coords(dn.ref[k]), w, tu, tw);
					if (t > theta) { theta = t; best = k; dth_du = tu; dth_dw = tw; }
				}

				fl f, df, good; // angle factor, dF/dθ, distance "good"
				if (dn.kind == XBSH_S) {
					if (theta <= sulfur_theta_bad) continue;
					const bool ramp = theta < sulfur_theta_good;
					f = ramp ? (theta - sulfur_theta_bad) / (sulfur_theta_good - sulfur_theta_bad) : 1;
					df = ramp ? 1 / (sulfur_theta_good - sulfur_theta_bad) : 0;
					good = sulfur_good;
				} else {
					const halogen_params& h = halogen[dn.kind];
					if (theta < h.theta_min) continue;
					const fl kk = h.v * pi / 180;
					f = (h.a * std::cos(kk * (180 - theta)) + h.b) / (h.a + h.b);
					if (f <= 0) continue;
					df = h.a * kk * std::sin(kk * (180 - theta)) / (h.a + h.b);
					good = theta > 165 ? h.good[0] : theta > 150 ? h.good[1] : h.good[2]; // step in θ: d/dθ taken as 0
				}
				const bool linear = d > good;
				const fl D = linear ? d / good : 1;
				const fl dD = linear ? 1 / good : 0;

				raw[dn.kind] += D * f;
				const fl wt = weights[dn.kind];
				e += wt * D * f;
				if (minus_forces) {
					const fl dE_dr = wt * dD * f, dE_dth = wt * D * df;
					const vec dr_dX = (1 / r) * w;
					const vec gX = dE_dr * dr_dX + dE_dth * (dth_du + dth_dw);
					const vec gC = -dE_dth * dth_du;
					const vec gA = -dE_dr * dr_dX - dE_dth * dth_dw;
					if (!dn.atom.in_grid) (*minus_forces)[dn.atom.i] += gX;
					if (!dn.ref[best].in_grid) (*minus_forces)[dn.ref[best].i] += gC;
					if (!ac.atom.in_grid) (*minus_forces)[ac.atom.i] += gA;
				}
			}
		}
	}
	return e;
}

fl xbsh_grid::eval(const model& m, fl v) const {
	fl raw[XBSH_NUM];
	return base->eval(m, v) + pairs(m, raw, NULL);
}

fl xbsh_grid::eval_deriv(model& m, fl v) const {
	const fl e = base->eval_deriv(m, v); // sets m.minus_forces for movable atoms
	fl raw[XBSH_NUM];
	return e + pairs(m, raw, &m.minus_forces);
}

void xbsh_grid::raw_terms(const model& m, fl out[XBSH_NUM]) const {
	pairs(m, out, NULL);
}

fl xbsh_grid::gradient_error(const model& m_in, fl h) const {
	model m = m_in;
	fl raw[XBSH_NUM];
	vecv analytic(m.num_movable_atoms(), zero_vec);
	pairs(m, raw, &analytic);
	fl worst = 0;
	VINA_FOR(i, m.num_movable_atoms())
		VINA_FOR(k, 3) {
			const fl x0 = m.coords[i][k];
			m.coords[i][k] = x0 + h; const fl ep = pairs(m, raw, NULL);
			m.coords[i][k] = x0 - h; const fl em = pairs(m, raw, NULL);
			m.coords[i][k] = x0;
			const fl err = std::abs((ep - em) / (2 * h) - analytic[i][k]);
			if (err > worst) worst = err;
		}
	return worst;
}
