/*

   Vina-Carb CHI energy (--scoring vina_carb): Vina scoring plus fitted energies on the φ / ψ (and ω for 1→6)
   torsions of glycosidic linkages. Re-implemented against the Vina 1.2.7 API to reproduce the behaviour of
   github.com/Alicecomma/VinaCarb @ baf0759
   (Apache-2.0; parse_pdbqt.cpp 253-982 BFMP and 1150-1470 perception, model.cpp 666-1010 eval_chi). Nivedha et al.,
   J Chem Theory Comput 12:892 (2016), doi:10.1021/acs.jctc.5b00834. Upstream behaviour, kept quirks and the two port
   policies for upstream's undefined cases: docs/engines/vina_carb.md. glylib (no licence) is not used: its three
   geometry helpers are re-derived from their definitions.

   As glycotorch.h: perception once on the ligand PDBQT text (file order, input coordinates), file-order atoms mapped
   to model atoms through the parse context, energy only (no forces).
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_VINACARB_H
#define VINA_VINACARB_H

#include <string>
#include <vector>

#include "chi.h"

struct vc_linkage {
	sz atom[6]; // file-order indices: S1_O5, S1_C1, S2_Ox, S2_Cx, S2_Cxm1, S2_O5 (φ 0-1-2-3, ψ 1-2-3-4, ω 2-3-4-5)
	sz anomer, ae, link, six_ae; // upstream glyco_info 5-8 (anomer and 6AE may be sz(-1), "unset")
	int ring1, ring2;            // BFMP: 1 = 4C1 (D), 2 = 1C4 (L), 0 = no CHI on that side's torsions
	std::string label;
};

int vinacarb_bfmp(const vec ring[6]); // ring order C1 C2 C3 C4 C5 O5; exposed for tests

struct vinacarb : public chi_term {
	std::vector<vc_linkage> linkages;
	std::vector<sz> coord_index; // file-order ATOM line -> model atom
	fl coeff = 1;  // --chi_coeff
	fl cutoff = 0; // --chi_cutoff

	void perceive(const std::string& ligand_pdbqt, bool verbose);
	void set_coord_index(const model& m);
	fl energy(const vecv& coords) const override;
};

#endif
