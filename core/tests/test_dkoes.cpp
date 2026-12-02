// vinaverse: dkoes_scoring desolvation gradient check. usage: test_dkoes receptor.pdbqt ligand.pdbqt cx cy cz sx sy sz
// prints the max |analytic − central difference| gradient error (kcal/mol/Å, unweighted) of the maps, then of the
// explicit-atom path; the number of coordinates skipped for a step across a discontinuity (maps, explicit); then the unweighted desolvation energy of the input pose from the maps and from explicit atoms; 1 if set_dkoes refused
// SFV_DEFAULT.
#include <cstdlib>
#include <iostream>

#include "vina.h"

int main(int argc, char* argv[]) {
	if (argc != 9) { std::cerr << "usage: test_dkoes receptor ligand cx cy cz sx sy sz\n"; return 2; }
	bool rejected = false; // set_dkoes must refuse non-dkoes variants (would leave 5 or 6 weights for Vina's 7)
	try { Vina w("vina", 1, 42, 0); w.set_dkoes(SFV_DEFAULT); } catch (const vina_runtime_error&) { rejected = true; }
	Vina v("vina", 1, 42, 0);
	v.set_dkoes(SFV_DKOES_SCORING);
	v.set_receptor(argv[1]);
	v.set_ligand_from_file(argv[2]);
	v.compute_vina_maps(atof(argv[3]), atof(argv[4]), atof(argv[5]), atof(argv[6]), atof(argv[7]), atof(argv[8]));
	sz skip_maps = 0, skip_exact = 0;
	const double err_maps = v.dkoes_gradient_error(false, &skip_maps);
	const double err_exact = v.dkoes_gradient_error(true, &skip_exact);
	const double e_maps = v.dkoes_energy(false);
	const double e_exact = v.dkoes_energy(true);
	std::cout << err_maps << " " << err_exact << "\n";
	std::cout << skip_maps << " " << skip_exact << "\n";
	std::cout << e_maps << " " << e_exact << "\n";
	std::cout << rejected << "\n";
	if (!rejected || !std::isfinite(err_maps) || !std::isfinite(err_exact) || err_maps > 1e-3 || err_exact > 1e-3)
		return 1;
	return 0;
}
