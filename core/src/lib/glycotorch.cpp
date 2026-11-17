/*

   GlycoTorch-Vina CHI energy, see glycotorch.h. The perception below follows upstream parse_pdbqt.cpp 811-1094 line
   by line for every value eval_chi reads (indices S1_O5 S1_C1 S2_Ox S2_Cx S2_Cxm1; anomer, axial/equatorial,
   linkage position, both ring conformations), with upstream's defaults where an atom or a range is not found
   (calloc'd zeros; anomer and ω flag -1). Not ported because eval_chi never reads them: S2_O1 (its nearest-oxygen
   search), S2_O4 and the ω flag (index 8), and S2_O5 as an index (index 9; it is used for the ring and the angle).

*/

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>

#include "glycotorch.h"
#include "glycotorch_params.h"

namespace {

const double GT_PI = 3.1415926535897932384626433832795028; // upstream geometries.h PI

struct gt_atom {
	std::string resname, resnum, atomname;
	vec coords;
};

double torsion(const vec& A, const vec& B, const vec& C, const vec& D) { // upstream get_torsion_coords_vec(s)_list
	const vec AB = B - A, BC = C - B, CD = D - C;
	const vec ABCcross = cross_product(AB, BC), BCDcross = cross_product(BC, CD);
	const double ABC_BCD_dot = ABCcross[0] * BCDcross[0] + ABCcross[1] * BCDcross[1] + ABCcross[2] * BCDcross[2];
	const double AB_BCD_dot = AB[0] * BCDcross[0] + AB[1] * BCDcross[1] + AB[2] * BCDcross[2];
	const double BCmag = std::sqrt(BC[0] * BC[0] + BC[1] * BC[1] + BC[2] * BC[2]);
	return std::atan2(BCmag * AB_BCD_dot, ABC_BCD_dot) * 57.2957795;
}

vec normalized(const vec& a) { // upstream common.h normalize_vec: zero vector stays zero
	const double mag = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
	return mag != 0.0 ? vec(a[0] / mag, a[1] / mag, a[2] / mag) : vec(0, 0, 0);
}

double angle_ABC(const vec& a, const vec& b, const vec& c) { // upstream common.h get_angle_ABC
	const vec ab = normalized(b - a), cb = normalized(b - c);
	return std::acos(ab[0] * cb[0] + ab[1] * cb[1] + ab[2] * cb[2]) * 57.2957795;
}

// upstream get_puckering_parm + classify_ring_using_cremer_pople; ring order O5 C1 C2 C3 C4 C5.
// 4C1 = 1, 1C4 = 2, 2SO = 3, else 0.
int classify_ring(const vec r[6]) {
	const int n = 6;
	double R1[3] = {0, 0, 0}, R2[3] = {0, 0, 0}, avg[3] = {0, 0, 0};
	for (int l = 0; l < n; l++) {
		const double j = l + 1;
		R1[0] += r[l][0] * sinf(2 * GT_PI * (j - 1) / n); // upstream: sinf (float) for x only
		R1[1] += r[l][1] * std::sin(2 * GT_PI * (j - 1) / n);
		R1[2] += r[l][2] * std::sin(2 * GT_PI * (j - 1) / n);
		R2[0] += r[l][0] * std::cos(2 * GT_PI * (j - 1) / n);
		R2[1] += r[l][1] * std::cos(2 * GT_PI * (j - 1) / n);
		R2[2] += r[l][2] * std::cos(2 * GT_PI * (j - 1) / n);
	}
	const double xi = R1[1] * R2[2] - R1[2] * R2[1], xj = -(R1[0] * R2[2] - R1[2] * R2[0]), xk = R1[0] * R2[1] - R1[1] * R2[0];
	const double xd = std::sqrt(xi * xi + xj * xj + xk * xk);
	const double A = xi / xd, B = xj / xd, C = xk / xd;
	for (int l = 0; l < n; l++) VINA_FOR(k, 3) avg[k] = avg[k] + r[l][k];
	VINA_FOR(k, 3) avg[k] = avg[k] / n;
	const double D = -(A * avg[0] + B * avg[1] + C * avg[2]);
	double m1 = 0, n1 = 0, q1 = 0;
	for (int l = 0; l < n; l++) {
		const double j = l + 1;
		const double z = (A * r[l][0] + B * r[l][1] + C * r[l][2] + D) / 1;
		m1 = m1 + z * std::cos(4 * GT_PI * (j - 1) / n);
		n1 = n1 + z * std::sin(4 * GT_PI * (j - 1) / n);
		q1 = q1 + z * std::pow(-1, j - 1);
	}
	const double M = m1 * std::sqrt(1.0 / 3.0), N = -(n1 * std::sqrt(1.0 / 3.0));
	double phi2 = std::atan(N / M);
	double q2 = N / std::sin(phi2);
	if (q2 < 0) { phi2 += GT_PI; q2 = -q2; }
	if (phi2 < 0) phi2 += 2 * GT_PI;
	const double q3 = q1 * std::sqrt(1.0 / 6.0);
	const double Q = std::sqrt(M * M + N * N + q3 * q3);
	const double phi = phi2 * 180 / GT_PI, theta = std::acos(q3 / Q) * 180 / GT_PI;
	if (theta < 40.00) return 1;
	if (theta > 140.00) return 2;
	if ((112.5 > theta) && (theta > 67.5) && (130 < phi) && (phi < 170)) return 3;
	return 0;
}

const char* ring_name(int r) { return r == 1 ? "4C1" : r == 2 ? "1C4" : r == 3 ? "2SO" : "???"; }

// upstream eval_chi's eight (ring1, ring2, anomer, axial/eq, position) conditions, in glycotorch_params row order
int linkage_type(sz ring1, sz ring2, sz ab, sz ae, sz link) {
	if (ring1 == 3 && ring2 == 1 && ae == 1 && link == 4) return 0;                // 2SO_1_e4_D
	if (ring1 == 1 && ring2 == 3 && ab == 0 && link == 4) return 1;                // D_a1_4_2SO
	if (ring1 == 2 && ring2 == 1 && ab == 0 && ae == 1 && link == 4) return 2;     // L_a1_e4_D
	if (ring1 == 1 && ring2 == 1 && ab == 0 && ae == 0 && link == 4) return 3;     // D_1a_4a_L
	if (ring1 == 1 && ring2 == 2 && ab == 0 && ae == 0 && link == 4) return 4;     // 4c1_a1_a4_4c1
	if (ring1 == 1 && ring2 == 1 && ab == 0 && ae == 1 && link == 4) return 5;     // D_1a_4e_D
	if (ring1 == 1 && ring2 == 1 && ab == 1 && ae == 1 && link == 3) return 6;     // 4c1_b1_e3_4c1
	if (ring1 == 1 && ring2 == 1 && ab == 1 && ae == 1 && link == 4) return 7;     // 4c1_b1_4e_4c1
	return -1;
}

double fitted(const double p[19], double x) { // upstream energy_*: Totx = Rightx + Leftx + ax + bx + cx + dx + c
	const double Leftx = p[0] * std::exp(-std::pow((x - (p[1])), 2.0) / p[2]);
	const double Rightx = p[3] * std::exp(-std::pow((x - (p[4])), 2.0) / p[5]);
	const double ax = p[6] * std::exp(-std::pow((x - (p[7])), 2.0) / p[8]);
	const double bx = p[9] * std::exp(-std::pow((x - (p[10])), 2.0) / p[11]);
	const double cx = p[12] * std::exp(-std::pow((x - (p[13])), 2.0) / p[14]);
	const double dx = p[15] * std::exp(-std::pow((x - (p[16])), 2.0) / p[17]);
	return Rightx + Leftx + ax + bx + cx + dx + p[18];
}

} // namespace

void glycotorch::perceive(const std::string& ligand_pdbqt, bool verbose) {
	std::vector<gt_atom> li; // upstream ligand_info: every ATOM/HETATM line, file order
	std::vector<unsigned> branch_atom1, branch_atom2;
	bool serial_mismatch = false;
	std::istringstream in(ligand_pdbqt);
	std::string str;
	while (std::getline(in, str)) {
		if (str.compare(0, 6, "ATOM  ") == 0 || str.compare(0, 6, "HETATM") == 0) {
			if (str.size() < 54) throw std::runtime_error("glycotorch: ATOM line too short: " + str);
			gt_atom a;
			a.resname = str.substr(17, 3);
			a.resnum = str.substr(23, 4);
			a.atomname = str.substr(13, 3);
			if (a.atomname.find(" ") < 3) a.atomname.erase(a.atomname.find(" "), 1); // upstream: the first space only
			a.coords = vec(std::stod(str.substr(30, 8)), std::stod(str.substr(38, 8)), std::stod(str.substr(46, 8)));
			li.push_back(a);
			if (!serial_mismatch && std::atoi(str.substr(6, 5).c_str()) != int(li.size())) serial_mismatch = true;
		} else if (str.compare(0, 6, "BRANCH") == 0) {
			std::istringstream b(str.substr(6));
			unsigned first, second;
			b >> first >> second;
			branch_atom1.push_back(first);
			branch_atom2.push_back(second);
		} else if (str.compare(0, 6, "FFDIST") == 0) {
			throw std::runtime_error("glycotorch: FFDIST distance force fields are not ported (docs/engines/glycotorchvina.md)");
		}
	}
	// upstream resolves BRANCH serials as file positions (serial - 1); kept, but not silently
	if (serial_mismatch)
		std::cerr << "WARNING: glycotorch: atom serials differ from their file positions; as upstream, BRANCH serials are read as "
		             "file positions, so linkages may be missed or misread (renumber the ligand from 1)\n";
	linkages.clear();
	VINA_FOR_IN(h, branch_atom1) {
		// upstream indexes ligand_info by BRANCH serial - 1 (serial assumed = file position + 1); out of range there is UB
		if (branch_atom1[h] < 1 || branch_atom2[h] < 1 || branch_atom1[h] > li.size() || branch_atom2[h] > li.size())
			continue;
		const gt_atom& b1 = li[branch_atom1[h] - 1];
		const gt_atom& b2 = li[branch_atom2[h] - 1];
		sz S1_C1 = 0, S1_O5 = 0, S1_C5 = 0, S1_C2 = 0, S1_C3 = 0, S1_C4 = 0;
		sz S2_C2 = 0, S2_O5 = 0, S2_C5 = 0, S2_C1 = 0, S2_Ox = 0, S2_Cx = 0, S2_Cxm1 = 0, S2_C4 = 0, S2_C3 = 0;
		sz S1_AB = sz(-1), S2_AE = 0, S2_Link = 0;
		bool S1_C1_ = false, S1_C2_ = false, S1_C3_ = false, S1_C4_ = false, S1_C5_ = false, S1_O5_ = false, S2_Ox_ = false,
		     S2_C1_ = false, S2_C2_ = false, S2_C3_ = false, S2_C4_ = false, S2_C5_ = false, S2_O5_ = false;
		if (b1.resnum != b2.resnum && b1.resname != "OME" && b1.resname != "ROH" && b2.resname != "OME" && b2.resname != "ROH") {
			VINA_FOR(i, 2) {
				const sz branch = (i == 0) ? branch_atom1[h] : branch_atom2[h];
				const gt_atom& ba = li[branch - 1];
				if (ba.atomname.compare("C1") == 0) {
					S1_C1 = branch - 1; S1_C1_ = true;
					VINA_FOR_IN(j, li)
						if (li[j].resnum == ba.resnum) {
							if (li[j].atomname.compare("C2") == 0) { S1_C2 = j; S1_C2_ = true; }
							if (li[j].atomname.compare("O5") == 0) { S1_O5 = j; S1_O5_ = true; }
							if (li[j].atomname.compare("C5") == 0) { S1_C5 = j; S1_C5_ = true; }
							if (li[j].atomname.compare("C4") == 0) { S1_C4 = j; S1_C4_ = true; }
							if (li[j].atomname.compare("C3") == 0) { S1_C3 = j; S1_C3_ = true; }
						}
				} else if (ba.atomname[0] == 'O') {
					S2_Ox = branch - 1; S2_Ox_ = true;
					VINA_FOR_IN(j, li)
						if (li[j].resnum == ba.resnum) {
							if (li[j].atomname[0] == 'C') {
								if (li[j].atomname[1] == ba.atomname[1]) {
									S2_Cx = j;
									if (li[j].atomname[1] == '2') S2_Link = 2;
									if (li[j].atomname[1] == '3') S2_Link = 3;
									if (li[j].atomname[1] == '4') S2_Link = 4;
									if (li[j].atomname[1] == '6') S2_Link = 6;
								}
								if (li[j].atomname.compare("C2") == 0) { S2_C2 = j; S2_C2_ = true; }
								if (li[j].atomname.compare("C5") == 0) { S2_C5 = j; S2_C5_ = true; }
								if (li[j].atomname.compare("C4") == 0) { S2_C4 = j; S2_C4_ = true; }
								if (li[j].atomname.compare("C3") == 0) { S2_C3 = j; S2_C3_ = true; }
								if (li[j].atomname.compare("C1") == 0) { S2_C1 = j; S2_C1_ = true; }
							}
							if (li[j].atomname.compare("O5") == 0) { S2_O5 = j; S2_O5_ = true; }
						}
					// Cx-1: the nearest carbon of the residue whose name sorts before Cx's (upstream uses float distances)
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
				}
			}
			if (S1_C1_ && S1_C2_ && S1_C3_ && S1_C4_ && S1_C5_ && S1_O5_ && S2_Ox_ && S2_C1_ && S2_C2_ && S2_C3_ && S2_C4_ && S2_C5_ && S2_O5_) {
				const double S1_AB_angle = torsion(li[S1_C5].coords, li[S1_O5].coords, li[S1_C1].coords, li[S2_Ox].coords);
				const double S2_AE_angle = angle_ABC(li[S2_Ox].coords, li[S2_Cx].coords, li[S2_O5].coords);
				const vec ring1[6] = {li[S1_O5].coords, li[S1_C1].coords, li[S1_C2].coords, li[S1_C3].coords, li[S1_C4].coords, li[S1_C5].coords};
				const vec ring2[6] = {li[S2_O5].coords, li[S2_C1].coords, li[S2_C2].coords, li[S2_C3].coords, li[S2_C4].coords, li[S2_C5].coords};
				const int ring1_conf = classify_ring(ring1), ring2_conf = classify_ring(ring2);
				if (((S1_AB_angle < -40) && (S1_AB_angle > -80)) || ((S1_AB_angle > 40) && (S1_AB_angle < 80))) S1_AB = 0;
				else if (((S1_AB_angle < -160) && (S1_AB_angle > -200)) || ((S1_AB_angle > 160) && (S1_AB_angle < 200))) S1_AB = 1;
				if (S2_AE_angle < 120 && S2_AE_angle > 80) S2_AE = 0;
				else if (S2_AE_angle > 130 && S2_AE_angle < 170) S2_AE = 1;

				const int type = linkage_type(sz(ring1_conf), sz(ring2_conf), S1_AB, S2_AE, S2_Link);
				std::ostringstream label;
				label << "linkage b/w " << b1.resname << " " << b1.resnum << " and " << b2.resname << " " << b2.resnum << " | "
				      << ring_name(ring1_conf) << " (" << (S1_AB == 0 ? "a" : S1_AB == 1 ? "b" : "?") << "1 - " << S2_Link
				      << (S2_AE == 0 ? "a" : "e") << ") " << ring_name(ring2_conf);
				if (verbose)
					std::cout << "CHI energy penalties " << (type < 0 ? "NOT " : "") << "applied to torsion in " << label.str() << "\n";
				if (type >= 0) {
					glyco_linkage g = {{S1_O5, S1_C1, S2_Ox, S2_Cx, S2_Cxm1}, type, label.str()};
					linkages.push_back(g);
				}
			}
		}
	}
}

void glycotorch::set_coord_index(const model& m) {
	const context& cont = m.get_ligand(0).cont;
	coord_index.clear();
	VINA_FOR_IN(i, cont) {
		const std::string& s = cont[i].first;
		if (s.compare(0, 6, "ATOM  ") != 0 && s.compare(0, 6, "HETATM") != 0) continue;
		if (!cont[i].second) throw std::runtime_error("glycotorch: a ligand atom line has no model atom");
		coord_index.push_back(cont[i].second.get());
	}
	VINA_FOR_IN(l, linkages)
		VINA_FOR(k, 5)
			if (linkages[l].atom[k] >= coord_index.size() || coord_index[linkages[l].atom[k]] >= m.num_movable_atoms())
				throw std::runtime_error("glycotorch: linkage atom index beyond the ligand's atoms");
}

void glycotorch::angles(const vecv& c, sz i, fl& phi, fl& psi) const {
	const sz* a = linkages[i].atom;
	phi = torsion(c[coord_index[a[0]]], c[coord_index[a[1]]], c[coord_index[a[2]]], c[coord_index[a[3]]]);
	if (phi < 0) phi = 360 + phi;
	psi = torsion(c[coord_index[a[1]]], c[coord_index[a[2]]], c[coord_index[a[3]]], c[coord_index[a[4]]]);
	if (psi < 0) psi = 360 + psi;
}

fl glycotorch::energy(const vecv& coords) const { // upstream model::eval_chi
	if (coeff == 0) return 0;
	double phi_energy = 0.0, psi_energy = 0.0;
	VINA_FOR_IN(i, linkages) {
		fl phi, psi;
		angles(coords, i, phi, psi);
		double e = fitted(glycotorch_params[linkages[i].type][0], phi);
		if (e > cutoff) phi_energy += e;
		e = fitted(glycotorch_params[linkages[i].type][1], psi);
		if (e > cutoff) psi_energy += e;
	}
	return (phi_energy + psi_energy) * coeff;
}
