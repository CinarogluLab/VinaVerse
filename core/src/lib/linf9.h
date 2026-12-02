/*

   vinaverse: Lin_F9's unified metal bond term (Mbond), the 9th term of --scoring lin_f9.
   Yang & Zhang, J Chem Inf Model 61:4630 (2021), doi:10.1021/acs.jcim.1c00737 — Figure 3 (form and weight) and
   Supporting Information Table S7 (the per-metal radii). Design: docs/engines/lin_f9.md.

   E = w * step(d), over pairs of a receptor metal and a movable ligand N or O, where
   d = r - (R_metal + R_polar), w = -3.356, and step is Vina's slope_step with good = g = -2.7, bad = b = -1.3:
   1 for d <= g, (d - b) / (g - b) on (g, b), 0 for d >= b.

   The metal radii are Lin_F9's own (Zn 3.2, Ca 3.3, Fe 2.8, Mn 3.4 A), not Vina's 1.2 for every metal, so this
   cannot be a Potential: those are indexed by XS type, which collapses every metal to XS_TYPE_Met_D. Hence an
   igrid wrapper over explicit receptor atoms, as xbsh_grid and dkoes_grid do for the same reason.

*/

#ifndef VINA_LINF9_H
#define VINA_LINF9_H

#include <vector>

#include "igrid.h"
#include "model.h"
#include "spatial_hash.h"

// Lin_F9 metal radii, SI Table S7 (A). A metal outside this list has no published radius: Vina::check_lin_f9
// refuses such a complex rather than guessing one.
fl linf9_metal_radius(sz ad_type);   // < 0 when the AD type is not one of Lin_F9's four metals
bool linf9_is_known_metal(sz ad_type);
bool linf9_is_mbond_polar(sz el_type);  // N, O or S — the binary includes S, the paper says only N/O

struct linf9_metal_atom {
	atom_index atom;
	fl radius;
};

struct linf9_polar_atom {
	atom_index atom;
	fl radius;
};

// Wraps an igrid (receptor cache or non_cache) and adds Lin_F9's metal bond energy and its gradient.
struct linf9_grid : public igrid {
	const igrid* base;
	fl weight;        // Figure 3B
	fl good, bad;     // step function inflexion points g, b
	// Lin_F9 also types AD "SA" (sulfur acceptor) as a hydrogen-bond acceptor, which stock Vina/smina does not.
	// XS typing maps AD S and SA to the same XS_TYPE_S_P, so the standard h-bond Potential cannot see the
	// difference; the extra SA-acceptor pairs are added here, with Lin_F9's h-bond weight.
	fl hbond_weight, hbond_good, hbond_bad;

	linf9_grid();
	// Receptor metals and movable ligand N/O atoms. Pairs that can never contribute are dropped here.
	void setup(const model& m);
	void set_base(const igrid* b) { base = b; }

	fl eval(const model& m, fl v) const;
	fl eval_intra(model& m, fl v) const { return base->eval_intra(m, v); }
	fl eval_deriv(model& m, fl v) const;
	fl raw_term(const model& m) const;      // unweighted sum of step(d), for --score_only and parity tests
	fl sa_hbond_raw(const model& m) const;  // unweighted sum of the extra SA-acceptor h-bond pairs
	// test hook: max |analytic - central difference| of the Mbond gradient over movable atoms
	fl gradient_error(const model& m, fl h = 1e-5) const;

private:
	// Both orientations: a receptor metal with a ligand N/O, and a ligand metal with a receptor N/O. smina's
	// pair terms run over the whole receptor x ligand product, so the oracle counts both.
	std::vector<linf9_metal_atom> rec_metals, lig_metals;
	std::vector<linf9_polar_atom> rec_polars, lig_polars;
	// AD-SA atoms and hydrogen-bond donors, for the SA-acceptor correction
	std::vector<linf9_polar_atom> rec_sa, lig_sa, rec_donors, lig_donors;
	spatial_hash rec_sa_grid, rec_donor_grid;
	fl sa_hbond(const model& m, fl* raw, vecv* minus_forces) const;
	fl pairs(const model& m, fl* raw, vecv* minus_forces) const;
};

#endif
