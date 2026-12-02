// vinaverse: Lin_F9 metal bond (Mbond) gradient check. usage: test_linf9 receptor.pdbqt ligand.pdbqt cx cy cz sx sy sz
// prints "<raw Mbond> <max |analytic − central difference| gradient error (kcal/mol/Å)>".
#include <cstdlib>
#include <iostream>

#include "vina.h"

int main(int argc, char* argv[]) {
	if (argc != 9) { std::cerr << "usage: test_linf9 receptor ligand cx cy cz sx sy sz\n"; return 2; }
	Vina v("vina", 1, 42, 0);
	v.set_lin_f9();
	v.set_receptor(argv[1]);
	v.set_ligand_from_file(argv[2]);
	v.compute_vina_maps(atof(argv[3]), atof(argv[4]), atof(argv[5]), atof(argv[6]), atof(argv[7]), atof(argv[8]));
	v.score(); // builds the Mbond pair lists (prepare_lin_f9), as score_only / docking do
	const double raw = v.lin_f9_mbond_raw();
	const double err = v.lin_f9_mbond_gradient_error();
	std::cout << raw << " " << err << "\n";
	if (!std::isfinite(raw) || !std::isfinite(err) || err > 1e-3)
		return 1;
	return 0;
}
