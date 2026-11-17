/*

   GlycoTorch-Vina CHI energy (--scoring glycotorch): Vina scoring plus DFT-fitted energies on the
   φ/ψ torsions of glycosaminoglycan linkages. Re-implemented against the Vina 1.2.7 API to reproduce the
   behaviour of github.com/EricBoittier/GlycoTorch-Vina
   @ cc4f486 (Apache-2.0; parse_pdbqt.cpp 734-1095 perception and Cremer-Pople classifier, model.cpp eval_chi and the
   energy_* functions). Boittier et al., J Chem Inf Model 60:6328 (2020), doi:10.1021/acs.jcim.0c00373.
   Mapping and the upstream bug: docs/engines/glycotorchvina.md.

   Perception runs once on the ligand PDBQT text, in file order, with the input coordinates, as upstream. Upstream
   main.cpp (685-730) then remaps each file-order index to a model atom index by exact coordinate equality with the
   model's initial coordinates; the core maps each file-order ATOM line to its model atom through the parse context,
   which is the same whenever that coordinate match is one-to-one (2axm: identical φ/ψ to 9 digits). Upstream's
   fragile spots, not reproduced: duplicate or rounding-mismatched coordinates shift its remap; BRANCH atoms are
   looked up as file position = serial - 1 (kept: perception follows upstream). The CHI energy is added to the
   energy only, never to the forces, as upstream eval_deriv.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_GLYCOTORCH_H
#define VINA_GLYCOTORCH_H

#include <string>
#include <vector>

#include "chi.h"

struct glyco_linkage {
	sz atom[5];  // file-order indices: S1_O5, S1_C1, S2_Ox, S2_Cx, S2_Cxm1 (φ = 0-1-2-3, ψ = 1-2-3-4)
	int type;    // row of glycotorch_params
	std::string label;
};

struct glycotorch : public chi_term {
	std::vector<glyco_linkage> linkages;
	std::vector<sz> coord_index; // file-order ATOM line -> m.coords index (model atom), used by energy()
	fl coeff = 1;  // --chi_coeff
	fl cutoff = 0; // --chi_cutoff

	// Perceives the linkages of a single-ligand PDBQT (file order, input coordinates); prints one line per
	// candidate linkage as upstream does.
	void perceive(const std::string& ligand_pdbqt, bool verbose);
	// j-th ATOM line of the ligand -> its model atom, through the ligand's parse context
	void set_coord_index(const model& m);
	fl energy(const vecv& coords) const override;
	fl energy(const model& m) const { return energy(m.coords); }
	// φ and ψ of linkage i in degrees [0, 360), for tests
	void angles(const vecv& coords, sz i, fl& phi, fl& psi) const;
};

#endif
