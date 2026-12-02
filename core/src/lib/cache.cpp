/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

	   http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
		   The Olson Lab,
		   The Scripps Research Institute

*/

#include <algorithm>
#include <unordered_map>
#include <boost/thread/thread.hpp>
#include "cache.h"
#include "model.h"
#include "precalculate.h"


namespace fs = boost::filesystem;

std::string convert_XS_to_string(sz t) {
	switch(t) {
		case XS_TYPE_C_H     : return "C_H";
		case XS_TYPE_C_P     : return "C_P";
		case XS_TYPE_N_P     : return "N_P";
		case XS_TYPE_N_D     : return "N_D";
		case XS_TYPE_N_A     : return "N_A";
		case XS_TYPE_N_DA    : return "N_DA";
		case XS_TYPE_O_P     : return "O_P";
		case XS_TYPE_O_D     : return "O_D";
		case XS_TYPE_O_A     : return "O_A";
		case XS_TYPE_O_DA    : return "O_DA";
		case XS_TYPE_S_P     : return "S_P";
		case XS_TYPE_P_P     : return "P_P";
		case XS_TYPE_F_H     : return "F_H";
		case XS_TYPE_Cl_H    : return "Cl_H";
		case XS_TYPE_Br_H    : return "Br_H";
		case XS_TYPE_I_H     : return "I_H";
		case XS_TYPE_Si      : return "Si";
		case XS_TYPE_At      : return "At";
		case XS_TYPE_Met_D   : return "Met_D";
		case XS_TYPE_W       : return "W";
		case XS_TYPE_C_A     : return "C_A"; // vinaverse: vinardo_smina
		case XS_TYPE_S_A     : return "S_A";
		default: VINA_CHECK(false);
	}
}

fl cache::eval(const model& m, fl v) const { // needs m.coords
	fl e = 0;
	sz nat = num_atom_types(atom_type::XS);

	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms[i];
		sz t = a.get(atom_type::XS);

		if (t >= nat) { continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				t = XS_TYPE_C_H;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				t = XS_TYPE_C_P;
				break;
		}

		const grid& g = m_grids[t];
		e += g.evaluate(m.coords[i], m_slope, v);
	}
	return e;
}

fl cache::eval_intra(model& m, fl v) const {
	fl e = 0;
	sz nat = num_atom_types(atom_type::XS);

	VINA_FOR(i, m.num_movable_atoms()) {
		if(m.is_atom_in_ligand(i)) continue; // we only want flex-rigid interaction
		const atom& a = m.atoms[i];
		sz t = a.get(atom_type::XS);

		if (t >= nat) { continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				t = XS_TYPE_C_H;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				t = XS_TYPE_C_P;
				break;
		}

		const grid& g = m_grids[t];
		e += g.evaluate(m.coords[i], m_slope, v);
	}
	return e;
}

fl cache::eval_deriv(model& m, fl v) const { // needs m.coords, sets m.minus_forces
	fl e = 0;
	sz nat = num_atom_types(atom_type::XS);

	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms[i];
		sz t = a.get(atom_type::XS);

		if (t >= nat) { m.minus_forces[i].assign(0); continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				m.minus_forces[i].assign(0);
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				t = XS_TYPE_C_H;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				t = XS_TYPE_C_P;
				break;
		}

		vec deriv;
		const grid& g = m_grids[t];
		e += g.evaluate(m.coords[i], m_slope, v, deriv);
		m.minus_forces[i] = deriv;
	}
	return e;
}

bool cache::is_in_grid(const model& m, fl margin) const {
	VINA_FOR(i, m.num_movable_atoms()) {
		if (m.atoms[i].is_hydrogen()) continue;

		const vec& a_coords = m.coords[i];

		VINA_FOR_IN(j, m_gd) {
			if (m_gd[j].n_voxels > 0) {
				if (a_coords[j] < m_gd[j].begin - margin || a_coords[j] > m_gd[j].end + margin) {
					return false;
				}
			}
		}
	}

	return true;
}

bool cache::are_atom_types_grid_initialized(szv atom_types) const {
	sz nat = num_atom_types(atom_type::XS);

	VINA_FOR_IN(i, atom_types) {
		sz t = atom_types[i];

		if (t >= nat) { continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				t = XS_TYPE_C_H;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				t = XS_TYPE_C_P;
				break;
		}
		if (!is_atom_type_grid_initialized(t)) {
			std::cerr << "ERROR: Affinity map for atom type " <<  convert_XS_to_string(t) << " is not present.\n";
			return false;
		}
	}

	return true;
}

std::vector<std::string> vina_split(std::string str) {
	std::vector<std::string> fields;
	std::string field;
	std::istringstream iss(str);
	while (std::getline(iss, field, ' '))
	{
		fields.push_back(field);
	};
	return fields;
}

void read_vina_map(path &filename, std::vector<grid_dims> &gds, grid &g) {
	sz line_counter = 0;
	sz pt_counter = 0;
	sz x = 0;
	sz y = 0;
	sz z = 0;
	grid_dims gd;
	std::string line;
	fl spacing, center, halfspan;

	ifile in(filename);

	sz expected_pts = 0;
	while (std::getline(in, line))
	{
		line_counter++;
		if (line_counter == 4)
		{
			std::vector<std::string> fields = vina_split(line);
			if (fields.size() < 2) {
				std::cerr << "ERROR: Malformed SPACING header in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
			spacing = std::atof(fields[1].c_str());
			if (!std::isfinite(spacing) || spacing <= 0) {
				std::cerr << "ERROR: Invalid SPACING in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
		}
		if (line_counter == 5)
		{
			std::vector<std::string> fields = vina_split(line);
			if (fields.size() < 4) {
				std::cerr << "ERROR: Malformed NELEMENTS header in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
			VINA_FOR(i, 3) {
				int nv = std::atoi(fields[i + 1].c_str());
				if (nv <= 0 || nv % 2 == 1) {
					std::cerr << "ERROR: number of voxels (NELEMENTS) must be positive and even\n";
					exit(EXIT_FAILURE);
				}
				gd[i].n_voxels = sz(nv);
			}
		}
		if (line_counter == 6)
		{
			std::vector<std::string> fields = vina_split(line);
			if (fields.size() < 4) {
				std::cerr << "ERROR: Malformed CENTER header in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
			VINA_FOR(i, 3)
			{
				center = std::atof(fields[i + 1].c_str());
				if (!std::isfinite(center)) {
					std::cerr << "ERROR: Non-finite CENTER in map file " << filename << "\n";
					exit(EXIT_FAILURE);
				}
				halfspan = (gd[i].n_voxels) * spacing / 2.0;
				gd[i].begin = center - halfspan;
				gd[i].end = center + halfspan;
			}
			gds.push_back(gd);
			g.init(gd);
			expected_pts = (gd[0].n_voxels + 1) * (gd[1].n_voxels + 1) * (gd[2].n_voxels + 1);
		}
		if (line_counter > 6)
		{
			if (pt_counter >= expected_pts) {
				std::cerr << "ERROR: Too many data points in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
			const fl val = std::atof(line.c_str());
			if (!std::isfinite(val)) {
				std::cerr << "ERROR: Non-finite grid value in map file " << filename << "\n";
				exit(EXIT_FAILURE);
			}
			g.m_data(x, y, z) = val;
			y += sz(x == (gd[0].n_voxels + 1));
			z += sz(y == (gd[1].n_voxels + 1));
			x = x % (gd[0].n_voxels + 1);
			y = y % (gd[1].n_voxels + 1);
			pt_counter++;
			x++;
		}
	} // line loop
	if (line_counter < 6 || pt_counter != expected_pts) {
		std::cerr << "ERROR: Truncated map file " << filename << " (got " << pt_counter << " of " << expected_pts << " points)\n";
		exit(EXIT_FAILURE);
	}
}

void cache::read(const std::string &map_prefix) {
	sz nat = num_atom_types(atom_type::XS);
	std::string type, filename;
	std::vector<grid_dims> gds; // to check all maps have same dims (TODO)

	bool got_C_H_already = false;
	bool got_C_P_already = false;
	bool found_at_least_1_map = false;

	VINA_FOR(atom_type, XS_TYPE_SIZE)
	{
		sz t = atom_type;

		if (t >= nat) { continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				if (got_C_H_already) continue;
				t = XS_TYPE_C_H;
				got_C_H_already = true;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				if (got_C_P_already) continue;
				t = XS_TYPE_C_P;
				got_C_P_already = true;
				break;
		}
		type = convert_XS_to_string(t);
		filename = map_prefix + "." + type + ".map";
		path p(filename);
		if (fs::exists(p)) {
			read_vina_map(p, gds, m_grids[t]);
			found_at_least_1_map = true;
		}
	} // map loop

	if (!found_at_least_1_map){
		std::cerr << "\nERROR: No *.map files with prefix \"" << map_prefix << "\"\n";
		exit(EXIT_FAILURE) ;
	}

	for (sz i = 1; i < gds.size(); ++i) {
		VINA_FOR(k, 3) {
			if (gds[i][k].n_voxels != gds[0][k].n_voxels
			    || std::abs(gds[i][k].begin - gds[0][k].begin) > 1e-4
			    || std::abs(gds[i][k].end - gds[0][k].end) > 1e-4) {
				std::cerr << "\nERROR: Affinity maps with prefix \"" << map_prefix << "\" have mismatched grid dimensions.\n";
				exit(EXIT_FAILURE);
			}
		}
	}

	// Store in Cache object
	m_gd = gds[0];
}

void cache::write(const std::string& out_prefix, const szv& atom_types, const std::string& gpf_filename,
				      const std::string& fld_filename, const std::string& receptor_filename) {
	sz nat = num_atom_types(atom_type::XS);
	std::string atom_type;
	std::string filename;
	bool got_C_H_already = false;
	bool got_C_P_already = false;

	VINA_FOR_IN(i, atom_types) {
		sz t = atom_types[i];

		if (t >= nat) { continue; }
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				if (got_C_H_already) continue;
				t = XS_TYPE_C_H;
				got_C_H_already = true;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				if (got_C_P_already) continue;
				t = XS_TYPE_C_P;
				got_C_P_already = true;
				break;
		}
		if (m_grids[t].initialized()) {
			int nx = m_grids[t].m_data.dim0() - 1;
			int ny = m_grids[t].m_data.dim1() - 1;
			int nz = m_grids[t].m_data.dim2() - 1;
			atom_type = convert_XS_to_string(t);

			// For writing a .map, the number of points in the grid must be odd, which means that the number
			// of voxels (NELEMENTS) must be even... n_voxels = n_grid_points - 1
			if (nx % 2 == 1 || ny % 2 == 1 || nz % 2 == 1){
				std::cerr << "ERROR: Can't write maps. Number of voxels (NELEMENTS) is odd. Use --force_even_voxels.\n";
				exit(EXIT_FAILURE);
			} else {

				filename = out_prefix + "." + atom_type + ".map";
				path p(filename);
				ofile out(p);

				// write header
				out << "GRID_PARAMETER_FILE " << gpf_filename << "\n";
				out << "GRID_DATA_FILE " << fld_filename << "\n";
				out << "MACROMOLECULE " << receptor_filename << "\n";
				out << "SPACING " << m_grids[t].m_factor_inv[0] << "\n";
				
				out << "NELEMENTS " << nx << " " << ny << " " << nz << "\n";

				// center
				fl cx = m_grids[t].m_init[0] + m_grids[t].m_range[0] * 0.5;
				fl cy = m_grids[t].m_init[1] + m_grids[t].m_range[1] * 0.5;
				fl cz = m_grids[t].m_init[2] + m_grids[t].m_range[2] * 0.5;
				out << "CENTER " << cx << " " << cy << " " << cz << "\n";

				// write data
				VINA_FOR(z, m_grids[t].m_data.dim2())
				{
					VINA_FOR(y, m_grids[t].m_data.dim1())
					{
						VINA_FOR(x, m_grids[t].m_data.dim0())
						{
							out << std::setprecision(4) << m_grids[t].m_data(x, y, z) << "\n"; // slow?
						} // x
					} // y
				} // z
			} // even voxels
		} // map initialized
	} // map atom type
} // cache::write

void cache::populate(const model &m, const precalculate &p, const szv &atom_types_needed, int num_threads) {
	szv needed;
	bool got_C_H_already = false;
	bool got_C_P_already = false;

	VINA_FOR_IN(i, atom_types_needed) {
		sz t = atom_types_needed[i];
		switch (t)
		{
			case XS_TYPE_G0:
			case XS_TYPE_G1:
			case XS_TYPE_G2:
			case XS_TYPE_G3:
				continue;
			case XS_TYPE_C_H_CG0:
			case XS_TYPE_C_H_CG1:
			case XS_TYPE_C_H_CG2:
			case XS_TYPE_C_H_CG3:
				if (got_C_H_already) continue;
				t = XS_TYPE_C_H;
				got_C_H_already = true;
				break;
			case XS_TYPE_C_P_CG0:
			case XS_TYPE_C_P_CG1:
			case XS_TYPE_C_P_CG2:
			case XS_TYPE_C_P_CG3:
				if (got_C_P_already) continue;
				t = XS_TYPE_C_P;
				got_C_P_already = true;
				break;
		}
		if(!m_grids[t].initialized()) {
			needed.push_back(t);
			m_grids[t].init(m_gd);
		}
	}
	if(needed.empty())
		return;
	flv affinities(needed.size());

	sz nat = num_atom_types(atom_type::XS);

	grid& g = m_grids[needed.front()];

	const fl cutoff_sqr = p.cutoff_sqr();

	grid_dims gd_reduced = szv_grid_dims(m_gd);
	szv_grid ig(m, gd_reduced, cutoff_sqr);

	// Vina-ACO / VinaVerse: same arithmetic and summation order as the original loop (so the maps are
	// bit-identical), with contiguous per-cell atom arrays and parallel disjoint z-slabs when num_threads > 1.
	struct cell_atoms { flv x, y, z; szv type; };
	const sz n_needed = needed.size();
	std::vector<const fl*> tables(nat * n_needed, NULL);
	fl factor = 0;
	VINA_FOR(t1, nat)
		VINA_FOR(j, n_needed) {
			const precalculate_element& el = p.element(triangular_matrix_index_permissive(nat, t1, needed[j]));
			tables[t1 * n_needed + j] = el.fast_data();
			factor = el.get_factor();
		}

	const sz dim0 = g.m_data.dim0(), dim1 = g.m_data.dim1(), dim2 = g.m_data.dim2();
	auto populate_slab = [&](sz z_begin, sz z_end) {
		flv local_aff(n_needed);
		flv r2s;
		std::unordered_map<const szv*, cell_atoms> cells;
		for (sz z = z_begin; z < z_end; ++z) {
			for (sz y = 0; y < dim1; ++y) {
				for (sz x = 0; x < dim0; ++x) {
					std::fill(local_aff.begin(), local_aff.end(), 0);
					vec probe_coords; probe_coords = g.index_to_argument(x, y, z);
					const szv& possibilities = ig.possibilities(probe_coords);
					auto it = cells.find(&possibilities);
					if (it == cells.end()) {
						cell_atoms ca;
						VINA_FOR_IN(possibilities_i, possibilities) {
							const atom& a = m.grid_atoms[possibilities[possibilities_i]];
							const sz t1 = a.get(atom_type::XS);
							if (t1 >= nat) continue;
							ca.x.push_back(a.coords[0]); ca.y.push_back(a.coords[1]); ca.z.push_back(a.coords[2]);
							ca.type.push_back(t1);
						}
						it = cells.emplace(&possibilities, std::move(ca)).first;
					}
					const cell_atoms& ca = it->second;
					const sz n = ca.x.size();
					r2s.resize(n);
					const fl px = probe_coords[0], py = probe_coords[1], pz = probe_coords[2];
					const fl* ax = ca.x.data(); const fl* ay = ca.y.data(); const fl* az = ca.z.data();
					fl* r2p = r2s.data();
					for (sz i = 0; i < n; ++i) { // same expression as vec_distance_sqr(a.coords, probe_coords)
						const fl dx = ax[i] - px, dy = ay[i] - py, dz = az[i] - pz;
						r2p[i] = dx * dx + dy * dy + dz * dz;
					}
					for (sz i = 0; i < n; ++i) {
						const fl r2 = r2p[i];
						if (r2 <= cutoff_sqr) {
							const sz bin = sz(factor * r2);
							const fl* const* row = &tables[ca.type[i] * n_needed];
							VINA_FOR(j, n_needed)
								local_aff[j] += row[j][bin];
						}
					}
					VINA_FOR(j, n_needed) {
						sz t = needed[j];
						assert(t < nat);
						m_grids[t].m_data(x, y, z) = local_aff[j];
					}
				}
			}
		}
	};

	const sz n_workers = (num_threads > 1 && dim2 >= 4) ? std::min(sz(num_threads), dim2) : 1;
	if (n_workers <= 1) {
		populate_slab(0, dim2);
	} else {
		boost::thread_group threads;
		for (sz w = 0; w < n_workers; ++w) {
			const sz z0 = (w * dim2) / n_workers;
			const sz z1 = ((w + 1) * dim2) / n_workers;
			threads.create_thread([&, z0, z1]() { populate_slab(z0, z1); });
		}
		threads.join_all();
	}
}
