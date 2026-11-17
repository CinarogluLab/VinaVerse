/*

   vinaverse: halogen-bond (XBSF) and sulfur σ-hole terms for --scoring vina_xbsh.
   Design: docs/engines/vina_xbsh.md. Forms/constants: vinaSH everything.cpp (ssirimulla/vinaSH @ dfbfc19,
   Apache-2.0), angle computed correctly (docs/engines/vina_xb.md). Reference: src/vinaverse/reference/xbsh.py.
   Validated against the patched vinaSH oracle (recipes/vinaSH/fix-xbsh-angle.patch).

*/

#ifndef VINA_XBSH_H
#define VINA_XBSH_H

#include <vector>

#include "igrid.h"
#include "model.h"

enum xbsh_kind { XBSH_CL = 0, XBSH_BR = 1, XBSH_I = 2, XBSH_S = 3, XBSH_NUM = 4 };

struct xbsh_donor {
	atom_index atom;              // halogen or sulfur
	std::vector<atom_index> ref;  // halogen: its carbon; sulfur: its aromatic-carbon neighbours (θ = max)
	xbsh_kind kind;
	fl radius;
};

struct xbsh_acceptor {
	atom_index atom;
	fl radius;
	sz el;
};

// Wraps an igrid (receptor cache or non_cache) and adds the XB/SH energy and its gradient.
struct xbsh_grid : public igrid {
	friend struct gpu_export; // vinaverse GPU core: the donor / acceptor lists
	const igrid* base;
	fl weights[XBSH_NUM]; // vinaSH main.cpp defaults: Cl -0.265, Br -0.32, I -0.40, S -0.32
	// vinaverse: which donor kinds take part. All four = --scoring vina_xbsh (vinaSH's own term set); halogens
	// only = --scoring vina_xb (vinaXB); sulfur only = --scoring vinaSH. A disabled kind's donors are dropped at
	// setup(), so it contributes neither energy nor gradient and its raw term is 0.
	bool kind_on[XBSH_NUM];

	xbsh_grid();
	// Builds the donor/acceptor pair lists from m (receptor + ligand set, no flexible residues).
	void setup(const model& m);
	void set_base(const igrid* b) { base = b; }

	fl eval(const model& m, fl v) const;
	fl eval_intra(model& m, fl v) const { return base->eval_intra(m, v); }
	fl eval_deriv(model& m, fl v) const;
	// raw (unweighted) term values, for --score_only reporting and parity tests
	void raw_terms(const model& m, fl out[XBSH_NUM]) const;
	// test hook: max |analytic − central-difference| gradient of the XB/SH energy over movable atoms
	fl gradient_error(const model& m, fl h = 1e-5) const;

private:
	std::vector<xbsh_donor> lig_donors, rec_donors;
	std::vector<xbsh_acceptor> lig_acceptors, rec_acceptors;
	fl pairs(const model& m, fl raw[XBSH_NUM], vecv* minus_forces) const;
};

#endif
