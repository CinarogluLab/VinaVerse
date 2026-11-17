// vinaverse: Vina-Carb BFMP ring classifier. usage: test_vinacarb < rings
// stdin: rings of 18 numbers (C1 C2 C3 C4 C5 O5, x y z each); prints one class per ring (0, 1 = 4C1, 2 = 1C4).
#include <iostream>

#include "vinacarb.h"

int main() {
	double v[18];
	while (true) {
		for (int i = 0; i < 18; ++i)
			if (!(std::cin >> v[i])) return 0;
		vec r[6];
		for (int a = 0; a < 6; ++a) r[a] = vec(v[3 * a], v[3 * a + 1], v[3 * a + 2]);
		std::cout << vinacarb_bfmp(r) << "\n";
	}
}
