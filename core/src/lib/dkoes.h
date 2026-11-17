/*

   vinaverse: receptor-ligand desolvation of --scoring dkoes_scoring (smina; form and constants in potentials.h,
   design in docs/engines/dkoes.md), added on top of the igrid that holds the other (per-XS-type) terms.
   Search: two maps over the box, GV(x) = Σ_b V_b g, GS(x) = Σ_b S_b g (receptor heavy atoms, r < 8 Å, g = exp(-(r/2σ)²),
   S = s + k|q|), so E = w Σ_a (S_a GV + V_a GS). Refinement and scoring: the same sum over explicit receptor atoms.
   Added outside the base grid's per-atom curl (only matters for positive per-atom energies under a small cap).

*/

#ifndef VINA_DKOES_H
#define VINA_DKOES_H

#include "igrid.h"
#include "grid.h"
#include "szv_grid.h"
#include "model.h"

struct dkoes_grid : public igrid {
	friend struct gpu_export; // vinaverse GPU core: the desolvation maps
	const igrid* base = NULL;
	fl weight = 0;

	void build_maps(const model& m, const grid_dims& gd);  // search
	void build_exact(const model& m, const grid_dims& gd); // refinement, scoring
	void set_base(const igrid* b) { base = b; }

	fl eval(const model& m, fl v) const;
	fl eval_intra(model& m, fl v) const { return base->eval_intra(m, v); }
	fl eval_deriv(model& m, fl v) const;
	// test hook: max |analytic − central-difference| gradient of the desolvation over movable atom coordinates,
	// skipping (and counting) coordinates whose ±h step crosses a discontinuity
	fl gradient_error(const model& m, fl h = 1e-5, sz* skipped = NULL) const;
	fl energy(const model& m) const; // unweighted desolvation of the movable atoms, for tests

private:
	bool exact = false;
	grid gv, gs;
	szv_grid sgrid;
	grid_dims gd;
	flv rec_s, rec_v; // per receptor (grid) atom; 0 for atoms the term skips
	void receptor_params(const model& m);
	fl atom_energy(const model& m, sz i, vec* deriv) const; // unweighted
};

#endif
