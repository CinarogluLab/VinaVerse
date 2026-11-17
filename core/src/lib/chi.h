/*

   vinaverse: carbohydrate torsion (CHI) energies added on top of the Vina terms: GlycoTorch-Vina (glycotorch.h) and
   Vina-Carb (vinacarb.h). As upstream eval_deriv, the energy is added but no forces.

*/

#ifndef VINA_CHI_H
#define VINA_CHI_H

#include "igrid.h"
#include "model.h"

struct chi_term {
	virtual ~chi_term() {}
	virtual fl energy(const vecv& coords) const = 0; // all movable atoms, model order
};

// Adds a CHI energy to a base grid's energy (search and refinement); forces are left to the base grid.
struct chi_grid : public igrid {
	const igrid* base = NULL;
	const chi_term* chi = NULL;
	void set(const igrid* b, const chi_term* c) { base = b; chi = c; }
	fl eval(const model& m, fl v) const { return base->eval(m, v) + chi->energy(m.coords_for_glycotorch()); }
	fl eval_intra(model& m, fl v) const { return base->eval_intra(m, v); }
	fl eval_deriv(model& m, fl v) const { return base->eval_deriv(m, v) + chi->energy(m.coords_for_glycotorch()); }
};

#endif
