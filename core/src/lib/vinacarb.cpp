/*

   Vina-Carb CHI energy, see vinacarb.h. Perception follows upstream parse_pdbqt.cpp 1150-1470 for every value
   eval_chi reads, with upstream's defaults (atoms not found by name stay at file index 0; anomer and 6AE sz(-1)).
   Not ported because eval_chi never reads it: S2_O1 and its nearest-oxygen search.

*/

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <sstream>

#include "vinacarb.h"
#include "vinacarb_params.h"

namespace {

const double VC_PI = 3.1415926535897932384626433832795028; // glylib geometries.h PI

struct vc_atom {
	std::string resname, resnum, atomname;
	vec coords;
};

double dot(const vec& a, const vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

double torsion(const vec& A, const vec& B, const vec& C, const vec& D) { // upstream get_torsion_coords_vec(s)_list
	const vec AB = B - A, BC = C - B, CD = D - C;
	const vec n1 = cross_product(AB, BC), n2 = cross_product(BC, CD);
	return std::atan2(std::sqrt(dot(BC, BC)) * dot(AB, n2), dot(n1, n2)) * 57.2957795;
}

double angle_ABC(const vec& a, const vec& b, const vec& c) { // upstream common.h get_angle_ABC
	vec ab = b - a, cb = b - c;
	const double mab = std::sqrt(dot(ab, ab)), mcb = std::sqrt(dot(cb, cb));
	ab = mab != 0.0 ? vec(ab[0] / mab, ab[1] / mab, ab[2] / mab) : vec(0, 0, 0);
	cb = mcb != 0.0 ? vec(cb[0] / mcb, cb[1] / mcb, cb[2] / mcb) : vec(0, 0, 0);
	return std::acos(dot(ab, cb)) * 57.2957795;
}

// glylib-equivalent geometry, from the definitions (radians)
double dihedral(const vec& a, const vec& b, const vec& c, const vec& d) {
	const vec b1 = b - a, b2 = c - b, b3 = d - c;
	const double m2 = std::sqrt(dot(b2, b2));
	return std::atan2(dot(vec(b1[0] * m2, b1[1] * m2, b1[2] * m2), cross_product(b2, b3)), dot(cross_product(b1, b2), cross_product(b2, b3)));
}

struct plane { double A, B, C, D; };

plane mean_plane(const vec* const* p, int n) { // Cremer-Pople mean plane through the centroid
	vec R1(0, 0, 0), R2(0, 0, 0), avg(0, 0, 0);
	for (int l = 0; l < n; ++l) {
		const double s = std::sin(2 * VC_PI * l / n), c = std::cos(2 * VC_PI * l / n);
		R1 += vec((*p[l])[0] * s, (*p[l])[1] * s, (*p[l])[2] * s);
		R2 += vec((*p[l])[0] * c, (*p[l])[1] * c, (*p[l])[2] * c);
		avg += *p[l];
	}
	const vec x = cross_product(R1, R2);
	const double m = std::sqrt(dot(x, x));
	plane pl = {x[0] / m, x[1] / m, x[2] / m, 0};
	pl.D = -(pl.A * avg[0] / n + pl.B * avg[1] / n + pl.C * avg[2] / n);
	return pl;
}

double signed_distance(const plane& p, const vec& x) {
	return (p.A * x[0] + p.B * x[1] + p.C * x[2] + p.D) / std::sqrt(p.A * p.A + p.B * p.B + p.C * p.C);
}

// BFMP tables, ring order C1 C2 C3 C4 C5 O5 (upstream list / secondlist / conformers)
const int PLANES[15][4] = {{0, 1, 2, 3}, {0, 1, 2, 4}, {0, 1, 2, 5}, {0, 1, 3, 4}, {0, 1, 3, 5}, {0, 1, 4, 5}, {0, 2, 3, 4},
                           {0, 2, 3, 5}, {0, 2, 4, 5}, {0, 3, 4, 5}, {1, 2, 3, 4}, {1, 2, 3, 5}, {1, 2, 4, 5}, {1, 3, 4, 5}, {2, 3, 4, 5}};
const int OTHERS[15][2] = {{4, 5}, {3, 5}, {3, 4}, {2, 5}, {2, 4}, {2, 3}, {1, 5}, {1, 4}, {1, 3}, {1, 2}, {0, 5}, {0, 4},
                           {0, 3}, {0, 2}, {0, 1}};
const char KIND[] = "qtqdtqtdtqqtdtq";
const int ENVELOPE[6][3][2] = {{{0, 3}, {1, 2}, {4, 5}}, {{1, 4}, {2, 3}, {5, 0}}, {{2, 5}, {3, 4}, {0, 1}},
                               {{0, 3}, {4, 5}, {1, 2}}, {{1, 4}, {5, 0}, {2, 3}}, {{2, 5}, {0, 1}, {3, 4}}};

double gauss_sum(const vc_function& f, double x) {
	double e = 0;
	for (int k = 0; k < f.n; ++k) e += f.t[k].H * std::exp(-std::pow(x - f.t[k].c, 2.0) / f.t[k].W);
	return e + f.off;
}

double psi_fn(int i, double x) { return gauss_sum(vinacarb_functions[i], x < 0 ? x + 360 : x); }

double omega_fn(bool equatorial, double angle) { // upstream omega_6A_energy / omega_6E_energy
	const double x = angle < 0 ? 360 + angle : angle, k = 0.0025;
	const double b[3] = {equatorial ? 0.21 : 0.0, equatorial ? 1.39 : 0.3, equatorial ? 0.0 : 1.0};
	if (x >= 0.0 && x < 120.0) return k * std::pow(x - 60, 2) + b[0];
	if (x >= 120.0 && x < 240.0) return k * std::pow(x - 180, 2) + b[1];
	return k * std::pow(x - 300, 2) + b[2]; // x in [240, 360): angles are in (-180, 180]
}

enum { PHI_ALPHA, PHI_BETA, PSI_2A3E, PSI_2E3A, PSI_6A, PSI_6E };

} // namespace

int vinacarb_bfmp(const vec r[6]) {
	double flat[15];
	for (int i = 0; i < 15; ++i) {
		const vec* q[4] = {&r[PLANES[i][0]], &r[PLANES[i][1]], &r[PLANES[i][2]], &r[PLANES[i][3]]};
		double s = 0;
		for (int k = 0; k < 4; ++k) s += std::fabs(dihedral(*q[k], *q[(k + 1) % 4], *q[(k + 2) % 4], *q[(k + 3) % 4]));
		flat[i] = s / 4 * (180 / VC_PI);
	}
	std::vector<int> best;
	std::vector<double> vals;
	for (int i = 0; i < 15; ++i)
		if (flat[i] <= 10 && flat[i] >= -10) { best.push_back(i); vals.push_back(flat[i]); }
	// upstream maps each sorted value back to every plane of equal flatness: k tied planes appear k² times
	std::vector<double> sorted = vals;
	std::sort(sorted.begin(), sorted.end(), [](double a, double b) { return std::fabs(a) < std::fabs(b); });
	std::vector<int> planes;
	for (double v : sorted)
		for (sz j = 0; j < vals.size(); ++j)
			if (v == vals[j]) planes.push_back(best[j]);

	double six[6];
	for (int s = 0; s < 6; ++s) six[s] = dihedral(r[s], r[(s + 1) % 6], r[(s + 2) % 6], r[(s + 3) % 6]) * (180 / VC_PI);
	bool envelope = false;
	for (int k = 0; k < 6 && !envelope; ++k) {
		const double lim[3] = {6.0, 5.0, 9.0};
		int n = 0;
		for (int t = 0; t < 3; ++t) n += std::fabs(std::fabs(six[ENVELOPE[k][t][0]]) - std::fabs(six[ENVELOPE[k][t][1]])) <= lim[t];
		envelope = n == 3;
	}
	if (envelope)
		for (int s = 0; s < 6; ++s)
			if (six[s] <= 12.0 && six[s] >= -12.0 && six[(s + 1) % 6] <= 12.0 && six[(s + 1) % 6] >= -12.0) return 0; // fivecheck2
	if (best.empty()) return 0;

	auto dist = [&](int p, int atom) {
		const vec* q[4] = {&r[PLANES[p][0]], &r[PLANES[p][1]], &r[PLANES[p][2]], &r[PLANES[p][3]]};
		return signed_distance(mean_plane(q, 4), r[atom]);
	};
	int ring = 0;
	// canonical chair: the three flattest planes are {C2 C3 C5 O5}, {C1 C3 C4 O5}, {C1 C2 C4 C5}; port policy for
	// 0 < entries < 3 (upstream reads past its array): no chair match
	auto chair_plane = [](int p) { return p == 3 || p == 7 || p == 12; };
	if (planes.size() >= 3 && chair_plane(planes[0]) && chair_plane(planes[1]) && chair_plane(planes[2])) {
		const double d4 = dist(12, 3), d1 = dist(12, 0);
		if (d4 < 0.0 && d1 > 0.0) ring = 2;
		if (d4 > 0.0 && d1 < 0.0) ring = 1;
	}
	// BFMP descriptors of the flat planes; a zero distance keeps the previous descriptor (port policy: none at first)
	int n4c1 = 0, n1c4 = 0;
	std::string out;
	for (sz i = 0; i < best.size(); ++i) {
		const int p = planes[i], a = OTHERS[p][0], b = OTHERS[p][1];
		const double da = dist(p, a), db = dist(p, b);
		const std::string A = std::to_string(a + 1), B = std::to_string(b + 1), K(1, KIND[p]);
		if (da < 0.0 && db > 0.0) out = B + K + A;
		if (da > 0.0 && db < 0.0) out = A + K + B;
		if (da > 0.0 && db > 0.0) out = A + B + K;
		if (da < 0.0 && db < 0.0) out = K + A + B;
		if (out.find("2d5") != std::string::npos || out.find("4d1") != std::string::npos || out.find("6d3") != std::string::npos) ++n4c1;
		if (out.find("5d2") != std::string::npos || out.find("1d4") != std::string::npos || out.find("3d6") != std::string::npos) ++n1c4;
	}
	if (ring == 0 && n1c4 >= 2) return 2;
	if (ring == 0 && n4c1 >= 2) return 1;
	return ring;
}

void vinacarb::perceive(const std::string& ligand_pdbqt, bool verbose) {
	std::vector<vc_atom> li; // upstream ligand_info: every ATOM/HETATM line, file order
	std::vector<unsigned> branch_atom1, branch_atom2;
	bool serial_mismatch = false;
	std::istringstream in(ligand_pdbqt);
	std::string str;
	while (std::getline(in, str)) {
		if (str.compare(0, 6, "ATOM  ") == 0 || str.compare(0, 6, "HETATM") == 0) {
			if (str.size() < 54) throw std::runtime_error("vina_carb: ATOM line too short: " + str);
			vc_atom a;
			a.resname = str.substr(17, 3);
			a.resnum = str.substr(23, 4);
			a.atomname = str.substr(13, 3);
			if (a.atomname.find(" ") < 3) a.atomname.erase(a.atomname.find(" "), 1); // upstream: the first space only
			a.coords = vec(std::stod(str.substr(30, 8)), std::stod(str.substr(38, 8)), std::stod(str.substr(46, 8)));
			li.push_back(a);
			if (!serial_mismatch && std::atoi(str.substr(6, 5).c_str()) != int(li.size())) serial_mismatch = true;
		} else if (str.compare(0, 6, "BRANCH") == 0) {
			std::istringstream b(str.substr(6));
			unsigned first = 0, second = 0;
			b >> first >> second;
			branch_atom1.push_back(first);
			branch_atom2.push_back(second);
		}
	}
	// upstream resolves BRANCH serials as file positions (serial - 1); kept, but not silently
	if (serial_mismatch)
		std::cerr << "WARNING: vina_carb: atom serials differ from their file positions; as upstream, BRANCH serials are read as "
		             "file positions, so linkages may be missed or misread (renumber the ligand from 1)\n";
	linkages.clear();
	VINA_FOR_IN(h, branch_atom1) {
		// upstream indexes ligand_info by BRANCH serial - 1; out of range there is undefined behaviour
		if (branch_atom1[h] < 1 || branch_atom2[h] < 1 || branch_atom1[h] > li.size() || branch_atom2[h] > li.size()) continue;
		const vc_atom& b1 = li[branch_atom1[h] - 1];
		const vc_atom& b2 = li[branch_atom2[h] - 1];
		if (b1.resnum == b2.resnum || b1.resname == "OME" || b1.resname == "ROH" || b2.resname == "OME" || b2.resname == "ROH") continue;
		sz S1_C1 = 0, S1_O5 = 0, S1_C5 = 0, S1_C2 = 0, S1_C3 = 0, S1_C4 = 0;
		sz S2_C1 = 0, S2_C2 = 0, S2_C3 = 0, S2_C4 = 0, S2_C5 = 0, S2_O5 = 0, S2_O4 = 0, S2_Ox = 0, S2_Cx = 0, S2_Cxm1 = 0, S2_Link = 0;
		VINA_FOR(i, 2) {
			const sz branch = (i == 0) ? branch_atom1[h] : branch_atom2[h];
			const vc_atom& ba = li[branch - 1];
			if (ba.atomname.compare("C1") == 0) {
				S1_C1 = branch - 1;
				VINA_FOR_IN(j, li)
					if (li[j].resnum == ba.resnum) {
						if (li[j].atomname.compare("C2") == 0) S1_C2 = j;
						if (li[j].atomname.compare("O5") == 0) S1_O5 = j;
						if (li[j].atomname.compare("C5") == 0) S1_C5 = j;
						if (li[j].atomname.compare("C4") == 0) S1_C4 = j;
						if (li[j].atomname.compare("C3") == 0) S1_C3 = j;
					}
			} else if (ba.atomname[0] == 'O') {
				S2_Ox = branch - 1;
				VINA_FOR_IN(j, li)
					if (li[j].resnum == ba.resnum && li[j].atomname[0] == 'C') {
						if (li[j].atomname[1] == ba.atomname[1]) {
							S2_Cx = j;
							if (li[j].atomname[1] == '2') S2_Link = 2;
							if (li[j].atomname[1] == '3') S2_Link = 3;
							if (li[j].atomname[1] == '4') S2_Link = 4;
							if (li[j].atomname[1] == '6') S2_Link = 6;
						}
						if (li[j].atomname.compare("C2") == 0) S2_C2 = j;
						if (li[j].atomname.compare("C5") == 0) S2_C5 = j;
						if (li[j].atomname.compare("C1") == 0) S2_C1 = j;
					}
				// Cx-1: the nearest carbon of the residue whose name sorts before Cx's, within 100 (float distances)
				float distance_1down = 100.0;
				VINA_FOR_IN(j, li)
					if (li[j].resnum == ba.resnum && li[j].atomname[0] == 'C') {
						const vec d = li[j].coords - li[S2_Cx].coords;
						const float distance = std::sqrt(std::pow(d[0], 2) + std::pow(d[1], 2) + std::pow(d[2], 2));
						if (distance < distance_1down && li[j].atomname.compare(li[S2_Cx].atomname) < 0) {
							distance_1down = distance;
							S2_Cxm1 = j;
						}
					}
				VINA_FOR_IN(j, li)
					if (li[j].resnum == ba.resnum) {
						if (li[j].atomname.compare("O5") == 0) S2_O5 = j;
						if (li[j].atomname.compare("O4") == 0) S2_O4 = j;
						if (li[j].atomname.compare("C4") == 0) S2_C4 = j;
						if (li[j].atomname.compare("C3") == 0) S2_C3 = j;
					}
			}
		}
		const double ab = torsion(li[S1_C5].coords, li[S1_O5].coords, li[S1_C1].coords, li[S2_Ox].coords);
		const double om = torsion(li[S2_O4].coords, li[S2_C4].coords, li[S2_C3].coords, li[S2_C5].coords);
		const double ae = angle_ABC(li[S2_Ox].coords, li[S2_Cx].coords, li[S2_O5].coords);
		const vec ring1[6] = {li[S1_C1].coords, li[S1_C2].coords, li[S1_C3].coords, li[S1_C4].coords, li[S1_C5].coords, li[S1_O5].coords};
		const vec ring2[6] = {li[S2_C1].coords, li[S2_C2].coords, li[S2_C3].coords, li[S2_C4].coords, li[S2_C5].coords, li[S2_O5].coords};
		vc_linkage L;
		const sz atoms[6] = {S1_O5, S1_C1, S2_Ox, S2_Cx, S2_Cxm1, S2_O5};
		std::copy(atoms, atoms + 6, L.atom);
		L.anomer = (std::fabs(ab) > 40 && std::fabs(ab) < 80) ? 0 : (std::fabs(ab) > 160 && std::fabs(ab) < 200) ? 1 : sz(-1);
		L.ae = (ae < 120 && ae > 80) ? 0 : (ae > 130 && ae < 170) ? 1 : 0;
		L.link = S2_Link;
		L.six_ae = om > 0 ? 1 : om < 0 ? 0 : sz(-1);
		L.ring1 = vinacarb_bfmp(ring1);
		L.ring2 = vinacarb_bfmp(ring2);
		std::ostringstream label;
		label << b1.resname << " " << b1.resnum << " - " << b2.resname << " " << b2.resnum << " | ring1 " << L.ring1
		      << " ring2 " << L.ring2 << " anomer " << (L.anomer == 0 ? "a" : L.anomer == 1 ? "b" : "?") << " link "
		      << L.link << (L.ae == 0 ? "a" : "e");
		L.label = label.str();
		if (verbose) std::cout << "CHI linkage " << L.label << "\n";
		linkages.push_back(L);
	}
}

void vinacarb::set_coord_index(const model& m) {
	const context& cont = m.get_ligand(0).cont;
	coord_index.clear();
	VINA_FOR_IN(i, cont) {
		const std::string& s = cont[i].first;
		if (s.compare(0, 6, "ATOM  ") != 0 && s.compare(0, 6, "HETATM") != 0) continue;
		if (!cont[i].second) throw std::runtime_error("vina_carb: a ligand atom line has no model atom");
		coord_index.push_back(cont[i].second.get());
	}
	VINA_FOR_IN(l, linkages)
		VINA_FOR(k, 6)
			if (linkages[l].atom[k] >= coord_index.size() || coord_index[linkages[l].atom[k]] >= m.num_movable_atoms())
				throw std::runtime_error("vina_carb: linkage atom index beyond the ligand's atoms");
}

fl vinacarb::energy(const vecv& c) const { // upstream model::eval_chi
	if (coeff == 0) return 0;
	double phi_e = 0, psi_e = 0, omega_e = 0;
	auto add = [&](double& acc, double e) { if (e > cutoff) acc += e; };
	VINA_FOR_IN(i, linkages) {
		const vc_linkage& L = linkages[i];
		const vec* x[6];
		VINA_FOR(k, 6) x[k] = &c[coord_index[L.atom[k]]];
		if (L.ring1 != 0) {
			const double phi = torsion(*x[0], *x[1], *x[2], *x[3]);
			add(phi_e, gauss_sum(vinacarb_functions[L.anomer == 0 ? PHI_ALPHA : PHI_BETA], L.ring1 == 1 ? phi : -phi));
		}
		if (L.ring2 != 0) {
			const double psi = torsion(*x[1], *x[2], *x[3], *x[4]), omega = torsion(*x[2], *x[3], *x[4], *x[5]);
			const double arg = L.ring2 == 1 ? psi : -psi;
			if (L.link == 2 || L.link == 4) add(psi_e, psi_fn(L.ae == 0 ? PSI_2A3E : PSI_2E3A, arg));
			else if (L.link == 3) add(psi_e, psi_fn(L.ae == 0 ? PSI_2E3A : PSI_2A3E, arg));
			else if (L.link == 6 && L.six_ae == 0) { add(psi_e, psi_fn(PSI_6A, psi)); add(omega_e, omega_fn(false, omega)); }
			else if (L.link == 6 && L.six_ae == 1) { add(psi_e, psi_fn(PSI_6E, psi)); add(omega_e, omega_fn(true, omega)); }
		}
	}
	return (phi_e + psi_e + omega_e) * coeff;
}
