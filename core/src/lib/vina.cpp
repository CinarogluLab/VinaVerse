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

#include <cstdlib>

#include "vina.h"
#include "glycotorch_params.h"
#include "vinacarb_params.h"
#include "scoring_function.h"
#include "precalculate.h"


void Vina::cite() {
	const std::string cite_message = "\
#################################################################\n\
# If you used AutoDock Vina in your work, please cite:          #\n\
#                                                               #\n\
# J. Eberhardt, D. Santos-Martins, A. F. Tillack, and S. Forli  #\n\
# AutoDock Vina 1.2.0: New Docking Methods, Expanded Force      #\n\
# Field, and Python Bindings, J. Chem. Inf. Model. (2021)       #\n\
# DOI 10.1021/acs.jcim.1c00203                                  #\n\
#                                                               #\n\
# O. Trott, A. J. Olson,                                        #\n\
# AutoDock Vina: improving the speed and accuracy of docking    #\n\
# with a new scoring function, efficient optimization and       #\n\
# multithreading, J. Comp. Chem. (2010)                         #\n\
# DOI 10.1002/jcc.21334                                         #\n\
#                                                               #\n\
# Please see https://github.com/ccsb-scripps/AutoDock-Vina for  #\n\
# more information.                                             #\n\
#################################################################\n";

	std::cout << cite_message << '\n';
}

int Vina::generate_seed(const int seed) {
	// Seed generator, if the global seed (m_seed) was defined to 0
	// it seems that we want to generate random seed, otherwise it means
	// that we want to use a particular seed.
	if (seed == 0) {
		return auto_seed();
	} else {
		return seed;
	}
}

void Vina::set_receptor(const std::string& rigid_name, const std::string& flex_name) {
	m_non_cache_initialized = false; // vinaverse: Koto's explicit-receptor evaluator is per receptor + box
	// Read the receptor PDBQT file
	/* CONDITIONS:
		- 1. AD4/Vina rigid  NO, flex  NO: FAIL
		- 2. AD4      rigid YES, flex YES: FAIL
		- 3. AD4      rigid YES, flex  NO: FAIL
		- 4. AD4      rigid  NO, flex YES: SUCCESS (need to read maps later)
		- 5. Vina     rigid YES, flex YES: SUCCESS
		- 6. Vina     rigid YES, flex  NO: SUCCESS
		- 7. Vina     rigid  NO, flex YES: SUCCESS (need to read maps later)
	*/
	if (rigid_name.empty() && flex_name.empty() && m_sf_choice == SF_VINA) {
		// CONDITION 1
		std::cerr << "ERROR: No (rigid) receptor or flexible residues were specified. (vina.cpp)\n";
		exit(EXIT_FAILURE);
	} else if (m_sf_choice == SF_AD42 && !rigid_name.empty()) {
		// CONDITIONS 2, 3
		std::cerr << "ERROR: Only flexible residues allowed with the AD4 scoring function. No (rigid) receptor.\n";
		exit(EXIT_FAILURE);
	}

	// CONDITIONS 4, 5, 6, 7 (rigid_name and flex_name are empty strings per default)
	m_receptor = parse_receptor_pdbqt(rigid_name, flex_name, m_scoring_function->get_atom_typing());
	if (m_vinardo_smina) m_receptor.retype_vinardo_smina();

	m_model = m_receptor;
	m_receptor_initialized = true;
	// If we are reading another receptor we should not consider the ligand and the map as initialized anymore
	m_ligand_initialized = false;
	m_map_initialized = false;
}

void Vina::set_ligand_from_string(const std::string& ligand_string) {
	// Read ligand PDBQT string and add it to the model
	if (ligand_string.empty()) {
		std::cerr << "ERROR: Cannot read ligand file. Ligand string is empty.\n";
		exit(EXIT_FAILURE);
	}

	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (!m_receptor_initialized) {
		// This situation will happen if we don't need a receptor and we are using affinity maps
		model m(atom_typing);
		m_model = m;
		m_receptor = m;
	} else {
		// Replace current model with receptor and reinitialize poses
		m_model = m_receptor;
	}

	// ... and add ligand to the model
	m_model.append(parse_ligand_pdbqt_from_string(ligand_string, atom_typing));
	if (m_vinardo_smina) m_model.retype_vinardo_smina();
	if (m_glyco) prepare_glycotorch(ligand_string);
	if (m_vc) prepare_vinacarb(ligand_string);

	// Because we precalculate ligand atoms interactions
	precalculate_byatom precalculated_byatom(*m_scoring_function, m_model);

	// Check that all atom types are in the grid (if initialized)
	if (m_map_initialized) {
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	output_container poses;
	m_poses = poses;
	m_precalculated_byatom = precalculated_byatom;
	m_ligand_initialized = true;
}

void Vina::set_ligand_from_string(const std::vector<std::string>& ligand_string) {
	// Read ligand PDBQT strings and add them to the model
	if (ligand_string.empty()) {
		std::cerr << "ERROR: Cannot read ligand list. Ligands list is empty.\n";
		exit(EXIT_FAILURE);
	}

	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (!m_receptor_initialized) {
		// This situation will happen if we don't need a receptor and we are using affinity maps
		model m(atom_typing);
		m_model = m;
		m_receptor = m;
	} else {
		// Replace current model with receptor and reinitialize poses
		m_model = m_receptor;
	}

	VINA_RANGE(i, 0, ligand_string.size())
		m_model.append(parse_ligand_pdbqt_from_string(ligand_string[i], atom_typing));
	if (m_vinardo_smina) m_model.retype_vinardo_smina();
	if (m_glyco) {
		if (ligand_string.size() != 1)
			throw vina_runtime_error("--scoring glycotorch docks exactly one ligand at a time");
		prepare_glycotorch(ligand_string[0]);
	}
	if (m_vc) {
		if (ligand_string.size() != 1)
			throw vina_runtime_error("--scoring vina_carb docks exactly one ligand at a time");
		prepare_vinacarb(ligand_string[0]);
	}

	// Because we precalculate ligand atoms interactions
	precalculate_byatom precalculated_byatom(*m_scoring_function, m_model);

	// Check that all atom types are in the grid (if initialized)
	if (m_map_initialized) {
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	output_container poses;
	m_poses = poses;
	m_precalculated_byatom = precalculated_byatom;
	m_ligand_initialized = true;
}

void Vina::set_ligand_from_file(const std::string& ligand_name) {
	set_ligand_from_string(get_file_contents(ligand_name));
}

void Vina::set_ligand_from_file(const std::vector<std::string>& ligand_name) {
	std::vector<std::string> ligand_string;

	VINA_RANGE(i, 0, ligand_name.size())
		ligand_string.push_back(get_file_contents(ligand_name[i]));

	set_ligand_from_string(ligand_string);
}

/*
void Vina::set_ligand(OpenBabel::OBMol* mol) {
	// Add OBMol to the model
	OpenBabel::OBConversion conv;
	conv.SetOutFormat("PDBQT");
	set_ligand_from_string(conv.WriteString(mol));
}

void Vina::set_ligand(std::vector<OpenBabel::OBMol*> mol) {
	// Add OBMols to the model
	std::vector<std::string> ligand_string;

	OpenBabel::OBConversion conv;
	conv.SetOutFormat("PDBQT");

	VINA_RANGE(i, 0, ligand_name.size())
		ligand_string.push_back(conv.WriteString(mol[i]));

	set_ligand_from_string(ligand_string);
}
*/

void Vina::set_vina_weights(double weight_gauss1, double weight_gauss2, double weight_repulsion,
							double weight_hydrophobic, double weight_hydrogen, double weight_glue,
							double weight_rot) {
	flv weights;

	if (m_dkoes != SFV_DEFAULT) return; // vinaverse: dkoes keeps smina's trained weights (set_dkoes)
	if (m_lin_f9) return;               // vinaverse: Lin_F9 keeps its published weights (set_lin_f9)
	if (m_sf_choice == SF_VINA) {
		weights.push_back(weight_gauss1);
		weights.push_back(weight_gauss2);
		weights.push_back(weight_repulsion);
		weights.push_back(weight_hydrophobic);
		weights.push_back(weight_hydrogen);
		weights.push_back(weight_glue);
		weights.push_back(5 * weight_rot / 0.1 - 1);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_vinardo_weights(double weight_gauss1, double weight_repulsion,
							   double weight_hydrophobic, double weight_hydrogen, double weight_glue,
							   double weight_rot) {
	flv weights;

	if (m_sf_choice == SF_VINARDO) {
		weights.push_back(weight_gauss1);
		weights.push_back(weight_repulsion);
		weights.push_back(weight_hydrophobic);
		weights.push_back(weight_hydrogen);
		weights.push_back(weight_glue);
		weights.push_back(5 * weight_rot / 0.1 - 1);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_ad4_weights(double weight_ad4_vdw , double weight_ad4_hb,
						   double weight_ad4_elec, double weight_ad4_dsolv,
						   double weight_glue, double weight_ad4_rot) {
	flv weights;

	if (m_sf_choice == SF_AD42) {
		weights.push_back(weight_ad4_vdw);
		weights.push_back(weight_ad4_hb);
		weights.push_back(weight_ad4_elec);
		weights.push_back(weight_ad4_dsolv);
		weights.push_back(weight_glue);
		weights.push_back(weight_ad4_rot);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_forcefield() {
    // Store in Vina object
    m_scoring_function = std::make_shared<ScoringFunction>(m_sf_choice, m_weights,
                             m_lin_f9 ? SFV_LIN_F9 : m_vinardo_smina ? SFV_VINARDO_SMINA : m_dkoes);
}

std::vector<double> Vina::grid_dimensions_from_ligand(double buffer_size) {
	std::vector<double> box_dimensions(6, 0);
	std::vector<double> box_center(3, 0);
	std::vector<double> max_distance(3, 0);

	// The center of the ligand will be the center of the box
	box_center = m_model.center();

	// Get the furthest atom coordinates from the center in each dimensions
	VINA_FOR(i, m_model.num_movable_atoms()) {
		const vec& atom_coords = m_model.get_coords(i);

		VINA_FOR_IN(j, atom_coords) {
			double distance = std::fabs(box_center[j] - atom_coords[j]);

			if (max_distance[j] < distance)
				max_distance[j] = distance;
		}
	}

	// Get the final dimensions of the box
	box_dimensions[0] = box_center[0];
	box_dimensions[1] = box_center[1];
	box_dimensions[2] = box_center[2];
	box_dimensions[3] = std::ceil((max_distance[0] + buffer_size) * 2);
	box_dimensions[4] = std::ceil((max_distance[1] + buffer_size) * 2);
	box_dimensions[5] = std::ceil((max_distance[2] + buffer_size) * 2);

	return box_dimensions;
}

void Vina::compute_vina_maps(double center_x, double center_y, double center_z, double size_x, double size_y, double size_z, double granularity, bool force_even_voxels) {
	// Setup the search box
	// Check first that the receptor was added
	if (m_sf_choice == SF_AD42) {
		throw vina_runtime_error("Cannot compute Vina affinity maps using the AD4 scoring function.");
	} else if (!m_receptor_initialized) {
		// m_model
		throw vina_runtime_error("Cannot compute Vina or Vinardo affinity maps. The (rigid) receptor was not initialized.");
	} else if (!std::isfinite(center_x) || !std::isfinite(center_y) || !std::isfinite(center_z)
	           || !std::isfinite(size_x) || !std::isfinite(size_y) || !std::isfinite(size_z)
	           || !std::isfinite(granularity)) {
		throw vina_runtime_error("Grid box center, dimensions, and spacing must be finite numbers.");
	} else if (granularity <= 0) {
		throw vina_runtime_error("Grid spacing must be greater than 0 Angstrom.");
	} else if (size_x <= 0 || size_y <= 0 || size_z <= 0) {
		throw vina_runtime_error("Grid box dimensions must be greater than 0 Angstrom");
	} else if (size_x * size_y * size_z > 27e3) {
		std::cerr << "WARNING: Search space volume is greater than 27000 Angstrom^3 (See FAQ)\n";
	}

	grid_dims gd;
	vec span(size_x, size_y, size_z);
	vec center(center_x, center_y, center_z);
	m_non_cache_initialized = false; // set again below once non_cache is rebuilt for this box
	m_box_center = center;
	m_box_size = span;
	const fl slope = 1e6; // FIXME: too large? used to be 100
	szv atom_types;
	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	/* Atom types initialization
	If a ligand was defined before, we only use those present in the ligand
	otherwise we use all the atom types present in the forcefield
	*/
	if (m_ligand_initialized)
		atom_types = m_model.get_movable_atom_types(atom_typing);
	else
		atom_types = m_scoring_function->get_atom_types();

	// Grid dimensions
	double total_pts = 1.0;
	VINA_FOR_IN(i, gd) {
		const double nv = std::ceil(span[i] / granularity);
		if (!std::isfinite(nv) || nv < 1.0 || nv > 1e5)
			throw vina_runtime_error("Grid box voxel count out of valid range.");
		gd[i].n_voxels = sz(nv);

		// If odd n_voxels increment by 1
		if (force_even_voxels && (gd[i].n_voxels % 2 == 1))
			// because sample points (npts) == n_voxels + 1
			gd[i].n_voxels += 1;

		total_pts *= double(gd[i].n_voxels + 1);
		if (total_pts > 2e8)
			throw vina_runtime_error("Grid box has too many voxels (> 2e8 points).");

		fl real_span = granularity * gd[i].n_voxels;
		gd[i].begin = center[i] - real_span / 2;
		gd[i].end = gd[i].begin + real_span;
	}

	// Initialize the scoring function; with a known ligand only the pairs with its types are needed
	// (plus the C_H / C_P rows that the grids use for the CG macrocycle carbon types)
	szv sf_types(atom_types);
	VINA_FOR_IN(i, atom_types) {
		const sz t = atom_types[i];
		if (t == XS_TYPE_C_H_CG0 || t == XS_TYPE_C_H_CG1 || t == XS_TYPE_C_H_CG2 || t == XS_TYPE_C_H_CG3) sf_types.push_back(XS_TYPE_C_H);
		if (t == XS_TYPE_C_P_CG0 || t == XS_TYPE_C_P_CG1 || t == XS_TYPE_C_P_CG2 || t == XS_TYPE_C_P_CG3) sf_types.push_back(XS_TYPE_C_P);
	}
	m_precalculated_sf = precalculate(*m_scoring_function, max_fl, 32, m_ligand_initialized ? &sf_types : NULL);

	if (m_sf_choice == SF_VINA)
		doing("Computing Vina grid", m_verbosity, 0);
	else
		doing("Computing Vinardo grid", m_verbosity, 0);

	// Compute the Vina grids
	cache grid(gd, slope);
	grid.populate(m_model, m_precalculated_sf, atom_types);
	check_lin_f9();
	if (m_dkoes == SFV_DKOES_SCORING) { // vinaverse: desolvation maps (dkoes.h)
		check_dkoes();
		m_dkoes_grid.build_maps(m_model, gd);
	}

	done(m_verbosity, 0);

	// create non_cache for scoring with explicit receptor atoms (instead of grids)
	if (!m_no_refine || m_use_koto) { // vinaverse: --search koto searches on explicit receptor atoms
		non_cache nc(m_model, gd, &m_precalculated_sf, slope);
		m_non_cache = nc;
		m_non_cache_initialized = true;
		if (m_dkoes == SFV_DKOES_SCORING) m_dkoes_nc.build_exact(m_model, gd);
	}

	// Store in Vina object
	m_grid = grid;
	m_map_initialized = true;
}

void Vina::load_maps(std::string maps) {
	if (m_dkoes == SFV_DKOES_SCORING) throw vina_runtime_error("dkoes_scoring computes its maps from the receptor; --maps is not supported");
	m_non_cache_initialized = false; // vinaverse: loaded maps do not rebuild non_cache
	const fl slope = 1e6; // FIXME: too large? used to be 100
	grid_dims gd;

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		doing("Reading Vina maps", m_verbosity, 0);
		cache grid(slope);
		grid.read(maps);
		done(m_verbosity, 0);
		m_grid = grid;
	} else {
		doing("Reading AD4.2 maps", m_verbosity, 0);
		ad4cache grid(slope);
		grid.read(maps);
		done(m_verbosity, 0);
		m_ad4grid = grid;
	}
	// vinaverse: the QuickVina-W octree needs a box; with loaded maps it is the maps' extent
	const vec c1 = (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) ? m_grid.corner1() : m_ad4grid.corner1();
	const vec c2 = (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) ? m_grid.corner2() : m_ad4grid.corner2();
	m_box_center = 0.5 * (c1 + c2);
	m_box_size = c2 - c1;

	// Check that all the affinity map are present for ligands/flex residues (if initialized already)
	if (m_ligand_initialized) {
		atom_type::t atom_typing = m_scoring_function->get_atom_typing();
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	m_map_initialized = true;
}

void Vina::write_maps(const std::string& map_prefix, const std::string& gpf_filename,
					  const std::string& fld_filename, const std::string& receptor_filename) {
	if (m_dkoes == SFV_DKOES_SCORING) // vinaverse: the maps would lack the desolvation term (dkoes_grid)
		throw vina_runtime_error("dkoes_scoring can't write affinity maps: its desolvation term is not in them");
	if (!m_map_initialized) {
		throw vina_runtime_error("Cannot write affinity maps. Affinity maps were not initialized.");
	}

	szv atom_types;
	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (m_ligand_initialized)
		atom_types = m_model.get_movable_atom_types(atom_typing);
	else
		atom_types = m_scoring_function->get_atom_types();

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		doing("Writing Vina maps", m_verbosity, 0);
		m_grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename);
		done(m_verbosity, 0);
	} else {
		// Add electrostatics and desolvation maps
		atom_types.push_back(AD_TYPE_SIZE);
		atom_types.push_back(AD_TYPE_SIZE + 1);
		doing("Writing AD4.2 maps", m_verbosity, 0);
		m_ad4grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename);
		done(m_verbosity, 0);
	}
}

std::vector< std::vector<double> > Vina::get_poses_coordinates(int how_many, double energy_range) {
	int n = 0;
	double best_energy = 0;
	std::vector< std::vector<double> > coordinates;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses asked must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		// Get energy from the best conf
		best_energy = m_poses[0].e;

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many || !not_max(m_poses[i].e) || m_poses[i].e > best_energy + energy_range)
				break; // check energy_range sanity FIXME

			// Push the current pose to model
			m_model.set(m_poses[i].c);
			coordinates.push_back(m_model.get_ligand_coords());

			n++;
		}

		// Push back the best conf in model
		m_model.set(m_poses[0].c);
	} else {
		std::cerr << "WARNING: Could not find any pose coordinaates.\n";
	}

	return coordinates;
}

std::vector< std::vector<double> > Vina::get_poses_energies(int how_many, double energy_range) {
	int n = 0;
	double best_energy = 0;
	std::vector< std::vector<double> > energies;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses asked must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		// Get energy from the best conf
		best_energy = m_poses[0].e;

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many || !not_max(m_poses[i].e) || m_poses[i].e > best_energy + energy_range)
				break; // check energy_range sanity FIXME

			// Push the current pose to model
			energies.push_back({m_poses[i].e,
								m_poses[i].inter, m_poses[i].intra,
								m_poses[i].conf_independent, m_poses[i].unbound});

			n++;
		}
	} else {
		std::cerr << "WARNING: Could not find any pose energies.\n";
	}

	return energies;
}

std::string Vina::vina_remarks(output_type &pose, fl lb, fl ub) {
	std::ostringstream remark;

	remark.setf(std::ios::fixed, std::ios::floatfield);
	remark.setf(std::ios::showpoint);

	remark << "REMARK VINA RESULT: "
		   << std::setw(9) << std::setprecision(3) << pose.e
		   << "  " << std::setw(9) << std::setprecision(3) << lb
		   << "  " << std::setw(9) << std::setprecision(3) << ub
		   << '\n';

	remark << "REMARK INTER + INTRA:    " << std::setw(12) << std::setprecision(3) << pose.total << "\n";
	remark << "REMARK INTER:            " << std::setw(12) << std::setprecision(3) << pose.inter << "\n";
	remark << "REMARK INTRA:            " << std::setw(12) << std::setprecision(3) << pose.intra << "\n";
	if (m_sf_choice == SF_AD42)
		remark << "REMARK CONF_INDEPENDENT: " << std::setw(12) << std::setprecision(3) << pose.conf_independent << "\n";
	remark << "REMARK UNBOUND:          " << std::setw(12) << std::setprecision(3) << pose.unbound << "\n";

	return remark.str();
}

std::string Vina::get_poses(int how_many, double energy_range) {
	int n = 0;
	double best_energy = 0;
	std::ostringstream out;
	std::string remarks;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses written must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		// Get energy from the best conf
		best_energy = m_poses[0].e;

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many || !not_max(m_poses[i].e) || m_poses[i].e > best_energy + energy_range)
				break; // check energy_range sanity FIXME

			// Push the current pose to model
			m_model.set(m_poses[i].c);

			// Write conf
			remarks = vina_remarks(m_poses[i], m_poses[i].lb, m_poses[i].ub);
			out << m_model.write_model(n + 1, remarks);

			n++;
		}

		// Push back the best conf in model
		m_model.set(m_poses[0].c);

	} else {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
	}

	return out.str();
}

void Vina::write_poses(const std::string& output_name, int how_many, double energy_range) {
	std::string out;

	if (!m_poses.empty()) {
		// Open output file
		ofile f(make_path(output_name));
		out = get_poses(how_many, energy_range);
		f << out;
	} else {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
	}
}

void Vina::write_pose(const std::string& output_name, const std::string& remark) {
	std::ostringstream format_remark;
	format_remark.setf(std::ios::fixed, std::ios::floatfield);
	format_remark.setf(std::ios::showpoint);

	// Add REMARK keyword to be PDB valid
	if(!remark.empty()){
		format_remark << "REMARK " << remark << " \n";
	}

	ofile f(make_path(output_name));
	m_model.write_structure(f, format_remark.str());
}

void Vina::randomize(const int max_steps) {
	// Randomize ligand/flex residues conformation
	// Check the box was defined
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Affinity maps were not initialized.");
	}

	conf c;
	int seed = generate_seed();
	double penalty = 0;
	double best_clash_penalty = 0;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(seed));

	// It's okay to take the initial conf since we will randomize it
	conf init_conf = m_model.get_initial_conf();
	conf best_conf = init_conf;

	sstm << "Randomize conformation (random seed: " << seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	VINA_FOR(i, max_steps) {
		c = init_conf;
		c.randomize(m_grid.corner1(), m_grid.corner2(), generator);
		m_model.set(c);
		penalty = m_model.clash_penalty();

		if (i == 0 || penalty < best_clash_penalty) {
			best_conf = c;
			best_clash_penalty = penalty;
		}
	}
	done(m_verbosity, 0);

	m_model.set(best_conf);

	if (m_verbosity > 1) {
		std::cout << "Clash penalty: " << best_clash_penalty << "\n";
	}
}

void Vina::show_score(const std::vector<double> energies) {
	std::cout << "Estimated Free Energy of Binding   : " << std::fixed << std::setprecision(3) << energies[0] << " (kcal/mol) [=(1)+(2)+(3)-(4)]\n";
	std::cout << "(1) Final Intermolecular Energy    : " << std::fixed << std::setprecision(3) << energies[1] + energies[2] << " (kcal/mol)\n";
	std::cout << "    Ligand - Receptor              : " << std::fixed << std::setprecision(3) << energies[1] << " (kcal/mol)\n";
	std::cout << "    Ligand - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[2] << " (kcal/mol)\n";
	std::cout << "(2) Final Total Internal Energy    : " << std::fixed << std::setprecision(3) << energies[3] + energies[4] + energies[5] << " (kcal/mol)\n";
	std::cout << "    Ligand                         : " << std::fixed << std::setprecision(3) << energies[5] << " (kcal/mol)\n";
	std::cout << "    Flex   - Receptor              : " << std::fixed << std::setprecision(3) << energies[3] << " (kcal/mol)\n";
	std::cout << "    Flex   - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[4] << " (kcal/mol)\n";
	std::cout << "(3) Torsional Free Energy          : " << std::fixed << std::setprecision(3) << energies[6] << " (kcal/mol)\n";
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		std::cout << "(4) Unbound System's Energy        : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	} else {
		std::cout << "(4) Unbound System's Energy [=(2)] : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	}
}

std::vector<double> Vina::score(double intramolecular_energy) {
	// Score the current conf in the model
	double total = 0;
	double inter = 0;
	double intra = 0;
	double all_grids = 0; // ligand & flex
	double lig_grids = 0;
	double flex_grids = 0;
	double lig_intra = 0;
	double conf_independent = 0;
	double inter_pairs = 0;
	double intra_pairs = 0;
	const vec authentic_v(1000, 1000, 1000);
	std::vector<double> energies;

	prepare_lin_f9();
	prepare_xbsh();
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		// Inter
		if (m_no_refine || !m_receptor_initialized)
			all_grids = search_grid_base().eval(m_model, authentic_v[1]); // [1] ligand & flex -- grid
		else
			all_grids = refine_grid_base().eval(m_model, authentic_v[1]); // [1] ligand & flex -- grid
		inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // [1] ligand -- flex
		// Intra
		if (m_no_refine || !m_receptor_initialized)
			flex_grids = m_grid.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		else
			flex_grids = m_non_cache.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // [1] flex_i -- flex_i and flex_i -- flex_j
		lig_grids = all_grids - flex_grids;
		inter = lig_grids + inter_pairs;
		lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // [2] ligand_i -- ligand_i
		intra = flex_grids + intra_pairs + lig_intra;
		// Total
		total = m_scoring_function->conf_independent(m_model, inter + intra - intramolecular_energy); // we pass intermolecular energy from the best pose
		// Torsion, we want to know how much torsion penalty was added to the total energy
		conf_independent = total - (inter + intra - intramolecular_energy);
	} else {
		// Inter
		lig_grids = m_ad4grid.eval(m_model, authentic_v[1]); // [1] ligand -- grid
		inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // [1] ligand -- flex
		inter = lig_grids + inter_pairs;
		// Intra
		flex_grids = m_ad4grid.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // [1] flex_i -- flex_i and flex_i -- flex_j
		lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // [2] ligand_i -- ligand_i
		intra = flex_grids + intra_pairs + lig_intra;
		// Torsion
		conf_independent = m_scoring_function->conf_independent(m_model, 0); // [3] we can pass e=0 because we do not modify the energy like in vina
		// Total
		total = inter + conf_independent; // (+ intra - intra)
	}

	energies.push_back(total);
	energies.push_back(lig_grids);
	energies.push_back(inter_pairs);
	energies.push_back(flex_grids);
	energies.push_back(intra_pairs);
	energies.push_back(lig_intra);
	energies.push_back(conf_independent);

	if (m_sf_choice == SF_VINA  || m_sf_choice == SF_VINARDO) {
		energies.push_back(intramolecular_energy);
	} else {
		energies.push_back(intra);
	}

	return energies;
}

std::vector<double> Vina::score() {
	// Score the current conf in the model
	// Check if ff and ligand were initialized
	// Check if the ligand is not outside the box
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot score the pose. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot score the pose. Affinity maps were not initialized.");
	} else if (!m_grid.is_in_grid(m_model)) {
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	}

	double intramolecular_energy = 0;
	const vec authentic_v(1000, 1000, 1000);

	if(m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_grid, authentic_v);
	}

	std::vector<double> energies = score(intramolecular_energy);
	return energies;
}

std::vector<double> Vina::optimize(output_type& out, int max_steps) {
	// Local optimization of the ligand conf
	change g(m_model.get_size());
	quasi_newton quasi_newton_par;
	const fl slope = 1e6;
	const vec authentic_v(1000, 1000, 1000);
	std::vector<double> energies_before_opt;
	std::vector<double> energies_after_opt;
	int evalcount = 0;

	// Define the number minimization steps based on the number moving atoms
	if (max_steps == 0) {
		max_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
		if (m_verbosity > 1)
			std::cout << "Number of local optimization steps: " << max_steps << "\n";
	}
	quasi_newton_par.max_steps = max_steps;

	if (m_verbosity > 1) {
		std::cout << "Before local optimization:\n";
		energies_before_opt = score();
		show_score(energies_before_opt);
	}

	doing("Performing local search", m_verbosity, 0);
	// Try 5 five times to optimize locally the conformation
	VINA_FOR(p, 5) {
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			prepare_lin_f9();
	prepare_xbsh();
			quasi_newton_par(m_model, m_precalculated_byatom, search_grid(), out, g, authentic_v, evalcount);
			// Break if we succeed to bring (back) the ligand within the grid
			if (m_grid.is_in_grid(m_model))
				break;
		} else {
			quasi_newton_par(m_model, m_precalculated_byatom, m_ad4grid, out, g, authentic_v, evalcount);
			if (m_ad4grid.is_in_grid(m_model))
				break;
		}
	}
	done(m_verbosity, 0);

	energies_after_opt = score();

	return energies_after_opt;
}

std::vector<double> Vina::optimize(int max_steps) {
	// Local optimization of the ligand conf
	// Check if ff, box and ligand were initialized
	// Check if the ligand is not outside the box
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Affinity maps were not initialized.");
	} else if (!m_grid.is_in_grid(m_model)) {
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	}

	double e = 0;
	conf c;

	if (!m_poses.empty()) {
		// if m_poses is not empty, it means that we did a docking before
		// But it is really that useful to minimize after docking?
		e = m_poses[0].e;
		c = m_poses[0].c;
	} else {
		c = m_model.get_initial_conf();
	}

	output_type out(c, e);

	std::vector<double> energies = optimize(out, max_steps);

	return energies;
}

output_container Vina::remove_redundant(const output_container &in, fl min_rmsd) {
	output_container tmp;
	VINA_FOR_IN(i, in)
	add_to_output_container(tmp, in[i], min_rmsd, in.size());
	return tmp;
}

void Vina::set_search(const std::string& method, const ant_colony& aco_params) {
	if (method == "mc" || method == "qvina2" || method == "qvinaw") {
		reset_search();
		m_use_qvina2 = (method == "qvina2" || method == "qvinaw");
		m_use_qvinaw = (method == "qvinaw");
	} else if (method == "aco") {
		const std::string problem = aco_params.validate();
		if (!problem.empty())
			throw vina_runtime_error("Invalid ACO parameters: " + problem);
		reset_search();
		m_use_aco = true;
		m_aco = aco_params;
	} else {
		throw vina_runtime_error("Unknown search method: " + method + " (choices: mc, qvina2, aco; gwo via set_search_gwo)");
	}
}

void Vina::prepare_xbsh() {
	if (!m_xbsh) return;
	if (m_sf_choice != SF_VINA)
		throw vina_runtime_error("vina_xbsh adds its terms to the Vina scoring function only");
	if (m_model.num_flex() > 0)
		throw vina_runtime_error("vina_xbsh does not support flexible side chains yet");
	if (!m_receptor_initialized)
		throw vina_runtime_error("vina_xbsh needs explicit receptor atoms (set_receptor); affinity maps alone can't give XB/SH geometry");
	for (xbsh_grid* g : {&m_xbsh_grid, &m_xbsh_nc}) {
		g->kind_on[XBSH_CL] = g->kind_on[XBSH_BR] = g->kind_on[XBSH_I] = m_xbsh_halogen;
		g->kind_on[XBSH_S] = m_xbsh_sulfur;
	}
	m_xbsh_grid.setup(m_model);
	m_xbsh_nc.setup(m_model);
}

// Base pointers are set on every call so a copied Vina object never points into another one.
const igrid& Vina::search_grid_base() {
	if (m_dkoes == SFV_DKOES_SCORING) {
		m_dkoes_grid.set_base(&m_grid);
		m_dkoes_grid.weight = m_scoring_function->dkoes_desolvation_weight();
		return m_dkoes_grid;
	}
	if (m_lin_f9) { // vinaverse: Lin_F9's metal bond term wraps the Vina grid
		m_linf9_grid.set_base(&m_grid);
		return m_linf9_grid;
	}
	if (!m_xbsh) return m_grid;
	m_xbsh_grid.set_base(&m_grid);
	return m_xbsh_grid;
}

const igrid& Vina::refine_grid_base() {
	if (m_dkoes == SFV_DKOES_SCORING) {
		m_dkoes_nc.set_base(&m_non_cache);
		m_dkoes_nc.weight = m_scoring_function->dkoes_desolvation_weight();
		return m_dkoes_nc;
	}
	if (m_lin_f9) {
		m_linf9_nc.set_base(&m_non_cache);
		return m_linf9_nc;
	}
	if (!m_xbsh) return m_non_cache;
	m_xbsh_nc.set_base(&m_non_cache);
	return m_xbsh_nc;
}

// vinaverse: smina builtinscoring.cpp weights (numbers only); glue 50 as Vina's, for macrocycle G atoms
// vinaverse: Lin_F9's nine published weights (Yang & Zhang 2021, Figure 3B; docs/engines/lin_f9.md). The affinity
// is a plain linear sum, with no N_rot division. The metal bond term is not implemented yet, so a complex with a
// metal near the ligand is rejected rather than silently scored without it (check_lin_f9).
void Vina::set_lin_f9() {
	if (m_sf_choice != SF_VINA)
		throw vina_runtime_error("lin_f9 runs on the Vina code paths (construct Vina with \"vina\")");
	m_lin_f9 = true;
	// gauss1, gauss61, gauss62, repulsion, hydrophobic, hbond, glue, N_tor, N_tor*log(N_tor+1)
	m_weights = {-0.032879, -0.000896, -0.006915, 0.244318, -0.007459, -0.170027, 50, 0.240385, 0.02};
	set_forcefield();
}

// Mbond (the 9th term) needs per-element metal radii (Zn 3.2, Ca 3.3, Fe 2.8, Mn 3.4 A; SI Table S7), which XS
// typing cannot carry, so it needs an explicit-receptor pair term like xbsh_grid. Until that exists, refuse any
// complex where a receptor metal is close enough to the ligand for Mbond to be non-zero: with the largest radius
// (Mn 3.4) and an O acceptor (1.7), the term reaches 0 at d = b = -1.3, i.e. r = 3.8 A.
void Vina::prepare_lin_f9() {
	if (!m_lin_f9) return;
	if (m_model.num_flex() > 0)
		throw vina_runtime_error("lin_f9 does not support flexible side chains yet");
	if (!m_receptor_initialized)
		throw vina_runtime_error("lin_f9 needs explicit receptor atoms (set_receptor); its metal bond term cannot be read off affinity maps");
	m_linf9_grid.setup(m_model);
	m_linf9_nc.setup(m_model);
}

// Lin_F9 changes metals far more deeply than the metal bond term alone. Measured against the oracle on 3hs4
// (carbonic anhydrase II + acetazolamide + Zn), builtin vs its own nine printed terms:
//   repulsion 21.32282 vs 3.55613, h-bond 3.80616 vs 4.80616 (exactly one donor pair less), gauss terms shifted.
// That is the Lin_F9 metal radius (Zn 3.2 A, not Vina's 1.2) applied to EVERY pair term, plus metals no longer
// counting as hydrogen-bond donors. Both are per-element properties, and the pair potentials are indexed by XS
// type, which gives every metal one radius and donor = true — so neither is expressible without per-atom radii
// in the precalculated tables and grids. Until that exists, a complex with any metal in range is refused rather
// than scored with the other eight terms wrong: Mbond itself is exact (verified on 3hs4), the rest are not.
// VV_LINF9_METAL_UNVALIDATED=1 lifts the refusal for the tests that exercise Mbond in isolation.
// Lin_F9's longest cutoff (gauss(o=5, c=12)), so the furthest a metal's wrong radius can still change a term.
static const fl LIN_F9_METAL_REACH = 12.0;

void Vina::check_lin_f9() const {
	if (!m_lin_f9 || !m_receptor_initialized) return;
	if (std::getenv("VV_LINF9_METAL_UNVALIDATED")) return;
	if (m_model.metal_in_range_of_ligand(LIN_F9_METAL_REACH))
		throw vina_runtime_error("--scoring lin_f9: a metal is within 12 A of the ligand (or in it). Lin_F9 "
			"rescales every metal radius and drops metals as hydrogen-bond donors, which this port does not "
			"implement yet, so a metalloprotein would be scored with eight of its nine terms wrong "
			"(docs/engines/lin_f9.md). Set VV_LINF9_METAL_UNVALIDATED=1 to override.");
}

void Vina::check_lin_f9_box(const vec& c1, const vec& c2) const {
	if (!m_lin_f9 || !m_receptor_initialized) return;
	if (std::getenv("VV_LINF9_METAL_UNVALIDATED")) return;
	if (m_model.metal_in_range_of_box(c1, c2, LIN_F9_METAL_REACH))
		throw vina_runtime_error("--scoring lin_f9: a metal lies within 12 A of the search box (or in the ligand); see "
			"docs/engines/lin_f9.md. Set VV_LINF9_METAL_UNVALIDATED=1 to override.");
}

void Vina::set_dkoes(sf_variant variant) {
	if (m_sf_choice != SF_VINA)
		throw vina_runtime_error("dkoes scoring runs on the Vina code paths (construct Vina with \"vina\")");
	if (variant != SFV_DKOES_SCORING && variant != SFV_DKOES_FAST)
		throw vina_runtime_error("set_dkoes takes SFV_DKOES_SCORING or SFV_DKOES_FAST");
	m_dkoes = variant;
	if (variant == SFV_DKOES_SCORING)
		m_weights = {0.009900, -0.153055, 0.048934, 50, 0.317267, -2.469020};
	else if (variant == SFV_DKOES_FAST)
		m_weights = {0.008962, 0.387739, 50, 0.285035, -2.467357};
	set_forcefield();
}

// the receptor-ligand desolvation needs explicit receptor atoms and has no flexible-residue part yet
void Vina::check_dkoes() const {
	if (!m_receptor_initialized)
		throw vina_runtime_error("dkoes_scoring needs explicit receptor atoms (set_receptor); its desolvation is not in affinity maps");
	if (m_model.num_flex() > 0)
		throw vina_runtime_error("dkoes_scoring does not support flexible side chains yet");
}

// vinaverse: searches and refinement see the GlycoTorch / Vina-Carb CHI energy (energy only, as upstream eval_deriv);
// score() uses the *_base grids, so final energies get CHI after the N_rot normalisation and --score_only reports none
const igrid& Vina::search_grid() {
	if (!active_chi()) return search_grid_base();
	m_chi_search.set(&search_grid_base(), active_chi());
	return m_chi_search;
}

const igrid& Vina::refine_grid() {
	if (!active_chi()) return refine_grid_base();
	m_chi_refine.set(&refine_grid_base(), active_chi());
	return m_chi_refine;
}

void Vina::prepare_vinacarb(const std::string& ligand_string) {
	if (m_model.num_flex() > 0)
		throw vina_runtime_error("--scoring vina_carb does not support flexible side chains (upstream indexes ligand atoms from 0)");
	m_vcchi.perceive(ligand_string, m_verbosity > 0);
	m_vcchi.set_coord_index(m_model);
}

std::vector<std::string> Vina::vinacarb_linkages() const {
	std::vector<std::string> out;
	VINA_FOR_IN(i, m_vcchi.linkages) out.push_back(m_vcchi.linkages[i].label);
	return out;
}

void Vina::prepare_glycotorch(const std::string& ligand_string) {
	if (m_model.num_flex() > 0)
		throw vina_runtime_error("--scoring glycotorch does not support flexible side chains (upstream indexes ligand atoms from 0)");
	m_chi.perceive(ligand_string, m_verbosity > 0);
	m_chi.set_coord_index(m_model);
}

std::vector<std::string> Vina::glycotorch_linkages() const {
	std::vector<std::string> out;
	VINA_FOR_IN(i, m_chi.linkages) {
		fl phi, psi;
		m_chi.angles(m_model.coords_for_glycotorch(), i, phi, psi);
		std::ostringstream s;
		s << std::fixed << std::setprecision(5) << m_chi.linkages[i].label << " | phi " << phi << " psi " << psi;
		out.push_back(s.str());
	}
	return out;
}

std::vector<double> Vina::xbsh_raw_terms() {
	prepare_lin_f9();
	prepare_xbsh();
	fl raw[XBSH_NUM] = {0, 0, 0, 0};
	if (m_xbsh) m_xbsh_nc.raw_terms(m_model, raw);
	return std::vector<double>(raw, raw + XBSH_NUM);
}

double Vina::xbsh_gradient_error() {
	prepare_lin_f9();
	prepare_xbsh();
	return m_xbsh ? m_xbsh_nc.gradient_error(m_model) : 0;
}

void Vina::set_search_gwo(const grey_wolf_optimizer& gwo_params) {
	if (gwo_params.num_wolves < 1 || gwo_params.num_saved_mins < 1)
		throw vina_runtime_error("Invalid GWO parameters: num_wolves and num_saved_mins must be >= 1");
	reset_search();
	m_use_gwo = true;
	m_gwo = gwo_params;
}

void Vina::set_search_empso(const multi_species_pso& empso_params) {
	const unsigned n = empso_params.num_particles;
	const int sl = int(std::floor(8 / 12.0 * n)) - int(std::ceil(6 / 12.0 * n)) + 1; // social-learning species size
	if (n < 1 || n > 100)
		throw vina_runtime_error("Invalid EMPSO parameters: num_particles must be 1..100 (EMPSOVina's PersonalBest[100])");
	if (sl > 8) // learning rate < 1 leaves EMPSOVina's learning target unset (undefined behaviour)
		throw vina_runtime_error("Invalid EMPSO parameters: num_particles gives a social-learning species of more than 8");
	if (empso_params.struggle < 0)
		throw vina_runtime_error("Invalid EMPSO parameters: struggle must be >= 0");
	reset_search();
	m_use_empso = true;
	m_empso = empso_params;
}

void Vina::set_search_idock(const idock_mc& idock_params) {
	if (idock_params.num_generations < 1)
		throw vina_runtime_error("Invalid idock parameters: num_generations must be >= 1");
	reset_search();
	m_use_idock = true;
	m_idock = idock_params;
}

void Vina::set_search_firefly(const firefly_search& firefly_params) {
	if (firefly_params.num_fireflies < 3 || firefly_params.num_fireflies > 1000) // 3 k-means clusters; PersonalBest[1000]
		throw vina_runtime_error("Invalid firefly parameters: num_fireflies must be 3..1000");
	reset_search();
	m_use_firefly = true;
	m_firefly = firefly_params;
}

void Vina::set_search_koto(const koto_lshade& koto_params) {
	if (koto_params.num_steps < 1 || koto_params.num_steps > 800) // more generations can shrink L-SHADE's population below 3 and hang its mutation
		throw vina_runtime_error("Invalid Koto parameters: num_steps must be 1..800 (Koto's generation schedule)");
	reset_search();
	m_use_koto = true;
	m_koto = koto_params;
}

void Vina::set_search_fwa(const fireworks& fwa_params) {
	if (fwa_params.num_fireworks != 9)
		throw vina_runtime_error("--search fwa supports exactly 9 fireworks (FWAVina hard-codes 54 sparks)");
	reset_search();
	m_use_fwa = true;
	m_fwa = fwa_params;
}

void Vina::set_search_mpso(const multi_swarm_pso& mpso_params) {
	if (mpso_params.num_particles < 1)
		throw vina_runtime_error("Invalid MPSO parameters: num_particles must be >= 1");
	reset_search();
	m_use_mpso = true;
	m_mpso = mpso_params;
}

void Vina::set_search_rdpso(const random_drift_pso& rdpso_params) {
	if (rdpso_params.num_particles < 3)
		throw vina_runtime_error("Invalid RDPSO parameters: num_particles must be >= 3 (phase 2 refines the best 3)");
	reset_search();
	m_use_rdpso = true;
	m_rdpso = rdpso_params;
}

void Vina::set_search_pso(const particle_swarm& pso_params) {
	if (pso_params.num_particles < 1)
		throw vina_runtime_error("Invalid PSO parameters: num_particles must be >= 1");
	if (pso_params.two_stage && pso_params.num_particles > 100)
		throw vina_runtime_error("pso2ls supports at most 100 particles (PSOVina2LS's PersonalBest[100])");
	reset_search();
	m_use_pso = true;
	m_pso = pso_params;
}

void Vina::global_search(const int exhaustiveness, const int n_poses, const double min_rmsd, const int max_evals) {
	// Vina search (Monte-carlo and local optimization)
	// Check if ff, box and ligand were initialized
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the global search. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the global search. Affinity maps were not initialized.");
	} else if (exhaustiveness < 1) {
		throw vina_runtime_error("Exhaustiveness must be 1 or greater");
	} else if (n_poses < 1) {
		throw vina_runtime_error("Number of poses must be 1 or greater");
	} else if (!(std::isfinite(min_rmsd) && min_rmsd >= 0)) {
		throw vina_runtime_error("min_rmsd must be finite and non-negative");
	} else if (max_evals < 0) {
		throw vina_runtime_error("max_evals must be non-negative");
	}

	if (exhaustiveness < m_cpu) {
		std::cerr << "WARNING: At low exhaustiveness, it may be impossible to utilize all CPUs.\n";
	}

	double e = 0;
	double intramolecular_energy = 0;
	const vec authentic_v(1000, 1000, 1000);
	model best_model;
	boost::optional<model> ref;
	output_container poses;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(m_seed));
	const long long audit_before = g_eval_deriv_calls.load(); // evaluation-counter audit

	check_lin_f9();
	prepare_lin_f9();
	if (m_lin_f9 && (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO))
		check_lin_f9_box(m_grid.corner1(), m_grid.corner2());
	prepare_xbsh(); // vinaverse: XB/SH pair lists for this ligand + receptor

	// Setup Monte-Carlo search
	parallel_mc parallelmc;
	sz heuristic = m_model.num_movable_atoms() + 10 * m_model.get_size().num_degrees_of_freedom();
	parallelmc.mc.global_steps = m_mc_steps > 0 ? m_mc_steps : unsigned(70 * 3 * (50 + heuristic) / 2); // 2 * 70 -> 8 * 20 // FIXME
	parallelmc.mc.local_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
	parallelmc.mc.max_evals = max_evals;
	parallelmc.mc.min_rmsd = min_rmsd;
	parallelmc.mc.num_saved_mins = m_use_qvina2 ? 20 : n_poses; // QV2 / QVina-W main.cpp: 20, whatever num_modes
	parallelmc.mc.hunt_cap = vec(10, 10, 10);
	parallelmc.mc.use_qvina2 = m_use_qvina2;
	std::unique_ptr<qvinaw_octree> octree; // QuickVina-W: one per docking run, shared by all chains
	if (m_use_qvinaw) {
		if (m_box_size[0] <= 0)
			throw vina_runtime_error("--search qvinaw needs a box (its history is box-shaped): compute or load maps first");
		octree.reset(new qvinaw_octree(m_box_center, m_box_size));
		parallelmc.mc.octree = octree.get();
	}
	parallelmc.num_tasks = exhaustiveness;
	parallelmc.num_threads = m_cpu;
	parallelmc.display_progress = (m_verbosity > 0);

	// Docking search
	sstm << "Performing docking (random seed: " << m_seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	output_container aco_phases; // best pose of every ACO restart phase (basin-population ranking)
	if (m_gpu_search) { // vinaverse: the lanes' containers, merged as merge_output_containers (min_rmsd 2) or the search's own merge
		gpu_search_request rq;
		rq.lanes = unsigned(exhaustiveness);
		rq.depth = parallelmc.mc.global_steps;
		rq.local_steps = parallelmc.mc.local_steps;
		rq.num_saved_mins = unsigned(parallelmc.mc.num_saved_mins);
		rq.max_evals = max_evals;
		rq.seed = m_seed;
		rq.min_rmsd = min_rmsd;
		const gpu_search_result res = m_gpu_search(rq);
		const sz cap = res.num_saved_mins ? res.num_saved_mins : rq.num_saved_mins; // merge_output_containers' max_size
		std::vector<output_type> all; // idock: every lane's pose, for idock_cluster
		for (const auto& lane : res.lanes)
			for (const gpu_lane_pose& lp : lane) {
				output_type t(flat_conf(lp.conf), lp.e);
				m_model.set(t.c);
				t.coords = m_model.get_heavy_atom_movable_coords();
				if (res.idock_cluster) all.push_back(t);
				else add_to_output_container(poses, t, res.merge_min_rmsd, cap);
			}
		if (res.idock_cluster && !all.empty()) {
			std::vector<const output_type*> ptr;
			for (const output_type& t : all) ptr.push_back(&t);
			idock_cluster(ptr, poses, cap);
		}
		poses.sort();
		if (m_verbosity > 0) {
			std::cout << "\nGPU search: " << res.lanes.size() << " lanes";
			if (res.steps_used) std::cout << " x " << rq.depth << " steps";
			std::cout << ", " << res.evaluations << " evaluations";
			if (res.discarded_evaluations) std::cout << " (+" << res.discarded_evaluations << " searched ahead and discarded)";
			std::cout << "\n";
		}
	} else if (m_use_aco) {
		parallel_aco parallelaco;
		parallelaco.aco = m_aco;
		parallelaco.aco.max_evals = max_evals;
		if (max_evals == 0 && m_aco.budget_scale > 0) {
			// same size heuristic as the Monte Carlo step count
			const sz heuristic_aco = m_model.num_movable_atoms() + 10 * m_model.get_size().num_degrees_of_freedom();
			parallelaco.aco.max_evals = unsigned(m_aco.budget_scale * (50 + heuristic_aco));
		}
		parallelaco.aco.min_rmsd = min_rmsd;
		parallelaco.aco.num_saved_mins = n_poses;
		parallelaco.num_tasks = exhaustiveness;
		parallelaco.num_threads = m_cpu;
		parallelaco.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			parallelaco(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback, &aco_phases);
		} else {
			parallelaco(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback, &aco_phases);
		}
	} else if (m_use_empso) {
		if (m_model.num_ligands() != 1)
			throw vina_runtime_error("--search empso docks exactly one ligand at a time");
		parallel_empso parallelempso;
		parallelempso.empso = m_empso;
		parallelempso.empso.num_steps = parallelmc.mc.global_steps;   // Vina's step heuristic, as EMPSOVina main.cpp
		parallelempso.empso.local_steps = parallelmc.mc.local_steps;
		parallelempso.empso.min_rmsd = min_rmsd;
		parallelempso.empso.num_saved_mins = n_poses;                  // EMPSOVina: num_modes
		parallelempso.num_tasks = exhaustiveness;
		parallelempso.num_threads = m_cpu;
		parallelempso.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelempso(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelempso(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_firefly) {
		if (m_model.num_ligands() != 1 || !m_model.get_size().flex.empty()) // FireflyVina's swarm models ligands[0] only
			throw vina_runtime_error("--search firefly docks exactly one ligand into a rigid receptor");
		parallel_firefly parallelfirefly;
		parallelfirefly.firefly = m_firefly;
		parallelfirefly.firefly.num_steps = parallelmc.mc.global_steps;   // Vina's step heuristic, as FireflyVina main.cpp
		parallelfirefly.firefly.local_steps = parallelmc.mc.local_steps; // (25 + movable atoms) / 3
		parallelfirefly.num_tasks = exhaustiveness;
		parallelfirefly.num_threads = m_cpu;
		parallelfirefly.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelfirefly(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelfirefly(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_idock) {
		if (m_model.num_ligands() != 1 || !m_model.get_size().flex.empty()) // idock: one rigid receptor, one ligand
			throw vina_runtime_error("--search idock docks exactly one ligand into a rigid receptor");
		parallel_idock parallelidock;
		parallelidock.mc = m_idock;
		parallelidock.num_tasks = exhaustiveness;   // idock --tasks
		parallelidock.num_threads = m_cpu;
		parallelidock.num_saved_mins = n_poses;     // idock --max_conformations
		parallelidock.seed = std::uint64_t(m_seed); // idock --seed
		parallelidock.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelidock(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), m_progress_callback);
		else
			parallelidock(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), m_progress_callback);
	} else if (m_use_koto) {
		if (m_model.num_ligands() != 1 || !m_model.get_size().flex.empty()) // Koto's individuals encode ligands[0] only
			throw vina_runtime_error("--search koto docks exactly one ligand into a rigid receptor");
		if (m_model.ligand_degrees_of_freedom(0) != m_model.get_size().ligands[0]) // Koto sizes torsion vectors by TORSDOF
			throw vina_runtime_error("--search koto needs TORSDOF equal to the ligand's number of torsions");
		parallel_koto parallelkoto;
		parallelkoto.ls = m_koto;
		parallelkoto.ls.min_rmsd = min_rmsd;
		parallelkoto.num_tasks = exhaustiveness;
		parallelkoto.num_threads = m_cpu;
		parallelkoto.display_progress = (m_verbosity > 0);
		// Koto main.cpp searches on non_cache (explicit receptor atoms, slope 1e6), not on the precomputed grid.
		// AD4 has no receptor atoms here (maps only), so koto x ad4 (experimental) searches on the AD4 grid.
		if (m_sf_choice != SF_VINA && m_sf_choice != SF_VINARDO)
			parallelkoto(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
		else {
			if (!m_receptor_initialized)
				throw vina_runtime_error("--search koto needs --receptor (it searches on explicit receptor atoms, as Koto)");
			if (!m_non_cache_initialized) // loaded maps, or the search selected after the maps were computed
				throw vina_runtime_error("--search koto needs Vina/Vinardo maps computed after selecting it (explicit receptor atoms)");
			m_non_cache.slope = 1e6;
			parallelkoto(m_model, poses, m_precalculated_byatom, refine_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		}
	} else if (m_use_fwa) {
		parallel_fwa parallelfwa;
		parallelfwa.fwa = m_fwa;
		parallelfwa.fwa.num_steps = parallelmc.mc.global_steps;   // Vina's step heuristic, as FWAVina main.cpp
		parallelfwa.fwa.local_steps = parallelmc.mc.local_steps;
		parallelfwa.fwa.min_rmsd = min_rmsd;
		parallelfwa.num_tasks = exhaustiveness;
		parallelfwa.num_threads = m_cpu;
		parallelfwa.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelfwa(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelfwa(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_mpso) {
		if (m_model.num_ligands() != 1)
			throw vina_runtime_error("--search mpso docks exactly one ligand at a time");
		if (exhaustiveness < 2) // MPSOVina: one master + slaves; one task divides by zero (y % 0)
			throw vina_runtime_error("--search mpso needs exhaustiveness >= 2 (1 master + slave swarms)");
		if (m_cpu > 1)
			std::cerr << "WARNING: --search mpso runs its swarms one after another (MPSOVina's exchange is only defined that way).\n";
		parallel_mpso parallelmpso;
		parallelmpso.mpso = m_mpso;
		parallelmpso.mpso.num_steps = unsigned(parallelmc.mc.global_steps * 0.06); // MPSOVina: × ratio_steps 0.06
		parallelmpso.mpso.local_steps = parallelmc.mc.local_steps;
		parallelmpso.mpso.min_rmsd = min_rmsd;
		parallelmpso.num_tasks = exhaustiveness;
		parallelmpso.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelmpso(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelmpso(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_rdpso) {
		if (m_model.num_ligands() != 1) // RDPSOVina's swarm models ligands[0] only
			throw vina_runtime_error("--search rdpso docks exactly one ligand at a time");
		parallel_rdpso parallelrdpso;
		parallelrdpso.rdpso = m_rdpso;
		parallelrdpso.rdpso.num_steps = unsigned(parallelmc.mc.global_steps * 0.06); // RDPSOVina: × ratio_steps 0.06
		parallelrdpso.rdpso.local_steps = parallelmc.mc.local_steps;
		parallelrdpso.rdpso.min_rmsd = min_rmsd;
		parallelrdpso.num_tasks = exhaustiveness;
		parallelrdpso.num_threads = m_cpu;
		parallelrdpso.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelrdpso(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelrdpso(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_pso) {
		if (m_model.num_ligands() != 1) // PSOVina's swarm models ligands[0] only
			throw vina_runtime_error("--search pso/pso2ls docks exactly one ligand at a time");
		parallel_pso parallelpso;
		parallelpso.pso = m_pso;
		parallelpso.pso.num_steps = parallelmc.mc.global_steps;   // Vina's step heuristic, as PSOVina main.cpp
		parallelpso.pso.local_steps = parallelmc.mc.local_steps; // (25 + movable atoms) / 3
		parallelpso.pso.min_rmsd = min_rmsd; // num_saved_mins stays at PSOVina's 20 (not n_poses)
		parallelpso.num_tasks = exhaustiveness;
		parallelpso.num_threads = m_cpu;
		parallelpso.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelpso(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelpso(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_use_gwo) {
		if (m_model.num_ligands() != 1) // GWOVina mutates ligands[0] only
			throw vina_runtime_error("--search gwo docks exactly one ligand at a time");
		parallel_gwo parallelgwo;
		parallelgwo.gwo = m_gwo;
		parallelgwo.gwo.local_steps = parallelmc.mc.local_steps; // (25 + movable atoms) / 3, as in GWOVina
		parallelgwo.num_tasks = exhaustiveness;
		parallelgwo.num_threads = m_cpu;
		parallelgwo.display_progress = (m_verbosity > 0);
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO)
			parallelgwo(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
		else
			parallelgwo(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	} else if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		parallelmc(m_model, poses, m_precalculated_byatom, search_grid(), m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
	} else {
		parallelmc(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	}
	done(m_verbosity, 1);
	if (std::getenv("VINA_EVAL_AUDIT") != NULL) // independent count of energy+gradient calls
		std::cerr << "EVAL AUDIT: eval_deriv calls during the search " << (g_eval_deriv_calls.load() - audit_before) << "\n";

	// Docking post-processing and rescoring
	poses = remove_redundant(poses, min_rmsd);

	const bool gpu_post = m_gpu_post && (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) && !m_no_refine
	                      && m_receptor_initialized && m_model.num_flex() == 0; // dkoes_scoring, vina_xbsh: their terms on the GPU too
	const bool gpu_post_ad4 = m_gpu_post && m_sf_choice == SF_AD42 && m_model.num_flex() == 0; // AD4: final scoring only
	if (!poses.empty()) {
		std::vector<std::vector<double>> confs; // the GPU post-processing's input: position, orientation, torsions
		if (gpu_post || gpu_post_ad4)
			for (const output_type& p : poses) {
				const ligand_conf& lc = p.c.ligands[0];
				std::vector<double> c = {lc.rigid.position[0], lc.rigid.position[1], lc.rigid.position[2],
				                         lc.rigid.orientation.R_component_1(), lc.rigid.orientation.R_component_2(),
				                         lc.rigid.orientation.R_component_3(), lc.rigid.orientation.R_component_4()};
				c.insert(c.end(), lc.torsions.begin(), lc.torsions.end());
				confs.push_back(c);
			}
		if (gpu_post_ad4) { // vinaverse: score(), AD4 branch, from the GPU's map and intramolecular energies
			const std::vector<gpu_post_pose> res = m_gpu_post(confs, 0); // no refinement for AD4 (as the CPU path)
			VINA_FOR_IN(i, poses) {
				m_model.set(poses[i].c);
				const double lig_grids = res[i].inter, lig_intra = res[i].lig_intra; // inter_pairs, flex terms 0
				const double conf_independent = m_scoring_function->conf_independent(m_model, 0);
				poses[i].e = lig_grids + conf_independent;
				poses[i].inter = lig_grids;
				poses[i].intra = lig_intra;
				poses[i].total = lig_grids + lig_intra;
				poses[i].conf_independent = conf_independent;
				poses[i].unbound = lig_intra;
			}
		} else if (gpu_post) { // vinaverse: refinement and the energy terms on the GPU, assembled as below
			const std::vector<gpu_post_pose> res = m_gpu_post(confs, unsigned((25 + m_model.num_movable_atoms()) / 3));
			VINA_FOR_IN(i, poses) {
				poses[i].c = flat_conf(res[i].conf);
				m_model.set(poses[i].c);
				poses[i].coords = m_model.get_heavy_atom_movable_coords();
				poses[i].inter = res[i].inter;   // lig_grids (inter_pairs 0: one ligand, rigid receptor)
				poses[i].intra = res[i].lig_intra; // flex_grids and intra_pairs 0
				poses[i].e = poses[i].inter + poses[i].intra; // as the CPU's post-refinement rescoring (refine_grid().eval:
			if (active_chi()) poses[i].e += active_chi()->energy(m_model.coords_for_glycotorch()); // CHI included there)
			}
			poses.sort();
			intramolecular_energy = poses[0].intra; // eval_intramolecular of the best pose = its ligand intra term here
			VINA_FOR_IN(i, poses) { // score(intramolecular_energy), assembled from the GPU's terms
				m_model.set(poses[i].c);
				const double inter = poses[i].inter, intra = poses[i].intra;
				const double total = m_scoring_function->conf_independent(m_model, inter + intra - intramolecular_energy);
				poses[i].e = total;
				poses[i].total = inter + intra;
				poses[i].conf_independent = total - (inter + intra - intramolecular_energy);
				poses[i].unbound = intramolecular_energy;
			}
		} else {
			// For the Vina scoring function, we take the intramolecular energy from the best pose
			// the order must not change because of non-decreasing g (see paper), but we'll re-sort in case g is non strictly increasing
			if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
				// Refine poses if no_refine is false and got receptor
				if (!m_no_refine & m_receptor_initialized) {
					change g(m_model.get_size());
					quasi_newton quasi_newton_par;
					//std::vector<double> energies_before_opt;
					//std::vector<double> energies_after_opt;
					int evalcount = 0;
					const fl slope = 1e6;
					m_non_cache.slope = slope;
					quasi_newton_par.max_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);

					VINA_FOR_IN(i, poses){
						VINA_FOR(p, 5){
							m_non_cache.slope = 100 * std::pow(10.0, 2.0*p);
							quasi_newton_par(m_model, m_precalculated_byatom, refine_grid(), poses[i], g, authentic_v, evalcount);
							if(m_non_cache.within(m_model))
								break;
						}
						poses[i].coords = m_model.get_heavy_atom_movable_coords();
						m_non_cache.slope = slope;
						// rescoring in case a ligand or flex sidechain atom is outside box
						// ensuring poses will be sorted with the same slope (a.k.a. out of
						// box penalty) that will be used to calculate final energies.
						m_model.set(poses[i].c);
						double all_grids = refine_grid().eval(m_model, authentic_v[1]);
						double inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // ligand -- flex
						double intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // flex_i -- flex_i and flex_i -- flex_j
						double lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // ligand_i -- ligand_i
						poses[i].e = all_grids + inter_pairs + intra_pairs + lig_intra;
					}
				}

				poses.sort(); // order often changes after non_cache refinement
				m_model.set(poses[0].c);
				if (m_no_refine || !m_receptor_initialized)
					intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_grid, authentic_v);
				else
					intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_non_cache, authentic_v);
			}

			VINA_FOR_IN(i, poses) {
				if (m_verbosity > 1)
					std::cout << "ENERGY FROM SEARCH: " << poses[i].e << "\n";

				m_model.set(poses[i].c);

				// For AD42 intramolecular_energy is equal to 0
				std::vector<double> energies = score(intramolecular_energy);
				// Store energy components in current pose
				poses[i].e = energies[0]; // specific to each scoring function
				poses[i].inter = energies[1] + energies[2];
				poses[i].intra = energies[3] + energies[4] + energies[5];
				poses[i].total = poses[i].inter + poses[i].intra; // cost function for optimization
				poses[i].conf_independent = energies[6]; // "torsion"
				poses[i].unbound = energies[7]; // specific to each scoring function

				if (m_verbosity > 1) {
					std::cout << "FINAL ENERGY: \n";
					show_score(energies);
				}
			}
		}

		// vinaverse: GlycoTorch-Vina / Vina-Carb main.cpp: e = eval_adjusted + CHI, then sort again
		if (active_chi())
			VINA_FOR_IN(i, poses) {
				m_model.set(poses[i].c);
				poses[i].e += active_chi()->energy(m_model.coords_for_glycotorch());
			}

		// In AD4, the unbound energy is intra for each pose, so order may have changed
		// The order does not change in Vina because unbound is intra of the 1st pose
		if (m_sf_choice == SF_AD42 || active_chi())
			poses.sort();

		// Vina-ACO basin-population ranking: support of a pose = number of independent restart phases
		// whose best pose lies within 2 A (heavy atoms, same atom order). Optional re-ranking by
		// energy + rank_lambda * -log((support + 1) / (phases + 1)); energies themselves are unchanged.
		if (m_use_aco && !aco_phases.empty()) {
			const fl n_phases = fl(aco_phases.size());
			std::vector<fl> support(poses.size(), 0), key(poses.size(), 0);
			VINA_FOR_IN(i, poses) {
				VINA_FOR_IN(j, aco_phases)
					if (aco_phases[j].coords.size() == poses[i].coords.size() &&
					    rmsd_upper_bound(poses[i].coords, aco_phases[j].coords) < 2.0)
						support[i] += 1;
				key[i] = poses[i].e + m_aco.rank_lambda * -std::log((support[i] + 1) / (n_phases + 1));
			}
			if (std::getenv("VINA_ACO_DUMP"))
				VINA_FOR_IN(i, poses)
					std::cerr << "ACO_POSE " << i << " " << poses[i].e << " " << support[i] << " " << n_phases << "\n";
			if (m_aco.rank_lambda > 0) {
				std::vector<sz> order(poses.size());
				VINA_FOR_IN(i, order) order[i] = i;
				std::stable_sort(order.begin(), order.end(), [&](sz a, sz b) { return key[a] < key[b]; });
				output_container reordered;
				VINA_FOR_IN(i, order)
					reordered.push_back(new output_type(poses[order[i]]));
				poses.swap(reordered);
			}
		}

		// Now compute RMSD from the best model
		// Necessary to do it in two pass for AD4 scoring function
		m_model.set(poses[0].c);
		best_model = m_model;

		if (m_verbosity > 0) {
			std::cout << '\n';
			std::cout << "mode |   affinity | dist from best mode\n";
			std::cout << "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n";
			std::cout << "-----+------------+----------+----------\n";
		}

		VINA_FOR_IN(i, poses) {
			m_model.set(poses[i].c);

			// Get RMSD between current pose and best_model
			const model &r = ref ? ref.get() : best_model;
			poses[i].lb = m_model.rmsd_lower_bound(r);
			poses[i].ub = m_model.rmsd_upper_bound(r);

			if (m_verbosity > 0) {
				std::cout << std::setw(4) << i + 1 << "    " << std::setw(9) << std::setprecision(4) << poses[i].e;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].lb;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].ub << "\n";
			}
		}

		// Clean up by putting back the best pose in model
		m_model.set(poses[0].c);
	} else {
		std::cerr << "WARNING: Zero poses in output container after global search. This should not be happening and is likely a bug.\n";
		std::cerr << "WARNING: If possible, please file a bug report with your input files and random seed on GitHub.\n";
	}

	// Store results in Vina object
	m_poses = poses;
}

Vina::~Vina() {
	//OpenBabel::OBMol m_mol;
	// model and poses
	model m_receptor;
	model m_model;
	output_container m_poses;
	bool m_receptor_initialized;
	bool m_ligand_initialized;
	// scoring function
	scoring_function_choice m_sf_choice;
	flv m_weights;
	precalculate_byatom m_precalculated_byatom;
	precalculate m_precalculated_sf;
	// maps
	cache m_grid;
	ad4cache m_ad4grid;
	non_cache m_non_cache;
	bool m_map_initialized;
	// global search
	int m_cpu;
	int m_seed;
	// others
	int m_verbosity;
}

double Vina::gpu_reference_eval(const std::vector<double>& c, std::vector<double>& grad, std::vector<double>& coords,
                                double v_pair, double v_grid, double slope) {
	check_lin_f9();
	prepare_lin_f9();
	prepare_xbsh(); // vina_xbsh: the pair lists, as score() / optimize() build them
	m_model.set(flat_conf(c));
	change g(m_model.get_size());
	if (slope >= 0) m_non_cache.slope = slope;
	// through the wrapper grids, as the searches see them (CHI for glycotorch / vina_carb)
	const igrid& sg = m_sf_choice == SF_AD42 ? static_cast<const igrid&>(m_ad4grid) : search_grid(); // the grid the searches use
	const double e = slope >= 0 ? m_model.eval_deriv(m_precalculated_byatom, refine_grid(), vec(v_pair, v_grid, v_pair), g)
	                            : m_model.eval_deriv(m_precalculated_byatom, sg, vec(v_pair, v_grid, v_pair), g);
	if (slope >= 0) m_non_cache.slope = 1e6;
	const ligand_change& lg = g.ligands[0];
	grad.assign({lg.rigid.position[0], lg.rigid.position[1], lg.rigid.position[2],
	             lg.rigid.orientation[0], lg.rigid.orientation[1], lg.rigid.orientation[2]});
	grad.insert(grad.end(), lg.torsions.begin(), lg.torsions.end());
	coords.clear();
	for (const vec& v : m_model.coords_for_glycotorch()) { coords.push_back(v[0]); coords.push_back(v[1]); coords.push_back(v[2]); }
	return e;
}

double Vina::gpu_reference_bfgs(std::vector<double>& c, unsigned max_steps, double v, int& evals, double slope) {
	output_type out(flat_conf(c), 0);
	change g(m_model.get_size());
	quasi_newton qn;
	qn.max_steps = max_steps;
	evals = 0;
	if (slope >= 0) { m_non_cache.slope = slope; qn(m_model, m_precalculated_byatom, refine_grid(), out, g, vec(v, v, v), evals); m_non_cache.slope = 1e6; }
	else qn(m_model, m_precalculated_byatom, search_grid(), out, g, vec(v, v, v), evals);
	const ligand_conf& r = out.c.ligands[0];
	c.assign({r.rigid.position[0], r.rigid.position[1], r.rigid.position[2], r.rigid.orientation.R_component_1(),
	          r.rigid.orientation.R_component_2(), r.rigid.orientation.R_component_3(), r.rigid.orientation.R_component_4()});
	c.insert(c.end(), r.torsions.begin(), r.torsions.end());
	return out.e;
}

std::vector<double> Vina::gpu_reference_increment(const std::vector<double>& c, const std::vector<double>& p, double alpha) const {
	conf x = flat_conf(c);
	change d(m_model.get_size());
	ligand_change& lg = d.ligands.at(0);
	if (p.size() != 6 + lg.torsions.size()) throw vina_runtime_error("GPU: flat change size");
	lg.rigid.position = vec(p[0], p[1], p[2]);
	lg.rigid.orientation = vec(p[3], p[4], p[5]);
	for (sz k = 0; k < lg.torsions.size(); ++k) lg.torsions[k] = p[6 + k];
	x.increment(d, alpha);
	const ligand_conf& r = x.ligands[0];
	std::vector<double> out = {r.rigid.position[0], r.rigid.position[1], r.rigid.position[2], r.rigid.orientation.R_component_1(),
	                           r.rigid.orientation.R_component_2(), r.rigid.orientation.R_component_3(), r.rigid.orientation.R_component_4()};
	out.insert(out.end(), r.torsions.begin(), r.torsions.end());
	return out;
}

conf Vina::flat_conf(const std::vector<double>& c) const {
	conf x = m_model.get_initial_conf();
	ligand_conf& lc = x.ligands.at(0);
	if (x.ligands.size() != 1 || c.size() != 7 + lc.torsions.size()) throw vina_runtime_error("GPU: flat conf size");
	lc.rigid.position = vec(c[0], c[1], c[2]);
	lc.rigid.orientation = qt(c[3], c[4], c[5], c[6]);
	for (sz k = 0; k < lc.torsions.size(); ++k) lc.torsions[k] = c[7 + k];
	return x;
}

void Vina::gpu_reference_score_terms(const std::vector<double>& c, double& inter, double& lig_intra) {
	const vec authentic_v(1000, 1000, 1000);
	m_model.set(flat_conf(c));
	m_non_cache.slope = 1e6;
	inter = m_sf_choice == SF_AD42 ? m_ad4grid.eval(m_model, authentic_v[1]) // score()'s lig_grids (AD4 maps)
	                               : m_non_cache.eval(m_model, authentic_v[1]);
	lig_intra = m_model.evali(m_precalculated_byatom, authentic_v);
}

bool Vina::gpu_reference_bfgs_qvina2(std::vector<double>& c, unsigned max_steps, double v, double& e, bool reset) {
	if (reset || !m_ref_history) m_ref_history.reset(new qvina2_history());
	output_type out(flat_conf(c), 0);
	change g(m_model.get_size());
	quasi_newton qn;
	qn.max_steps = max_steps;
	int evals = 0;
	qn(m_model, m_precalculated_byatom, m_grid, out, g, vec(v, v, v), evals, m_ref_history.get());
	const ligand_conf& r = out.c.ligands[0];
	c.assign({r.rigid.position[0], r.rigid.position[1], r.rigid.position[2], r.rigid.orientation.R_component_1(),
	          r.rigid.orientation.R_component_2(), r.rigid.orientation.R_component_3(), r.rigid.orientation.R_component_4()});
	c.insert(c.end(), r.torsions.begin(), r.torsions.end());
	e = out.e;
	return evals > 1; // a skipped search stops after its start evaluation
}

gpu_chi_data Vina::gpu_chi() const {
	gpu_chi_data out;
	auto gauss = [](gpu_chi_term& t, int n, const double* H, const double* c, const double* W, int stride, double off) {
		t.kind = 0; t.n = n; t.off = float(off);
		for (int k = 0; k < n; ++k) { t.H[k] = float(H[k * stride]); t.cc[k] = float(c[k * stride]); t.W[k] = float(W[k * stride]); }
	};
	if (m_glyco) { // glycotorch::energy: φ = 0-1-2-3, ψ = 1-2-3-4, each in [0, 360), fitted 6-Gaussian functions
		out.coeff = float(m_chi.coeff); out.cutoff = float(m_chi.cutoff);
		for (const glyco_linkage& l : m_chi.linkages) {
			const sz* a = l.atom;
			for (int part = 0; part < 2; ++part) {
				gpu_chi_term t;
				t.a = int(m_chi.coord_index[a[part]]); t.b = int(m_chi.coord_index[a[part + 1]]);
				t.c = int(m_chi.coord_index[a[part + 2]]); t.d = int(m_chi.coord_index[a[part + 3]]);
				t.sign = 1; t.map = 1;
				const double* p = glycotorch_params[l.type][part]; // LH Lc LW RH Rc RW aH ac aW bH bc bW cH cc cW dH dc dW c
				gauss(t, 6, p, p + 1, p + 2, 3, p[18]);
				out.terms.push_back(t);
			}
		}
	} else if (m_vc) { // vinacarb::energy branches, resolved per linkage
		out.coeff = float(m_vcchi.coeff); out.cutoff = float(m_vcchi.cutoff);
		for (const vc_linkage& l : m_vcchi.linkages) {
			int m[6];
			for (int k = 0; k < 6; ++k) m[k] = int(m_vcchi.coord_index[l.atom[k]]);
			auto fn = [&](int f, int a, int b, int c, int d, float sign, int map) {
				gpu_chi_term t;
				t.a = a; t.b = b; t.c = c; t.d = d; t.sign = sign; t.map = map;
				const vc_function& v = vinacarb_functions[f];
				gauss(t, v.n, &v.t[0].H, &v.t[0].c, &v.t[0].W, 3, v.off);
				out.terms.push_back(t);
			};
			auto omega = [&](int kind) {
				gpu_chi_term t = {};
				t.a = m[2]; t.b = m[3]; t.c = m[4]; t.d = m[5]; t.sign = 1; t.map = 0; t.kind = kind;
				out.terms.push_back(t);
			};
			if (l.ring1 != 0) fn(l.anomer == 0 ? 0 : 1, m[0], m[1], m[2], m[3], l.ring1 == 1 ? 1.f : -1.f, 0);
			if (l.ring2 != 0) {
				const float sg = l.ring2 == 1 ? 1.f : -1.f;
				if (l.link == 2 || l.link == 4) fn(l.ae == 0 ? 2 : 3, m[1], m[2], m[3], m[4], sg, 1);
				else if (l.link == 3) fn(l.ae == 0 ? 3 : 2, m[1], m[2], m[3], m[4], sg, 1);
				else if (l.link == 6 && l.six_ae == 0) { fn(4, m[1], m[2], m[3], m[4], 1, 1); omega(1); }
				else if (l.link == 6 && l.six_ae == 1) { fn(5, m[1], m[2], m[3], m[4], 1, 1); omega(2); }
			}
		}
	}
	return out;
}
