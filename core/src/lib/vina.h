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

#ifndef VINA_H
#define VINA_H

#include <iostream>
#include <string>
#include <stdlib.h>
#include <exception>
#include <vector> // ligand paths
#include <cmath> // for ceila
#include <boost/log/core.hpp>
#include <boost/log/trivial.hpp>
#include <boost/log/expressions.hpp>
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/thread/thread.hpp> // hardware_concurrency // FIXME rm ?
#include <boost/algorithm/string.hpp>
//#include <openbabel/mol.h>
#include "parse_pdbqt.h"
#include "parallel_mc.h"
#include "aco.h"
#include "gwo.h"
#include "pso.h"
#include "rdpso.h"
#include "mpso.h"
#include "fwa.h"
#include "koto.h"
#include "empso.h"
#include "idock.h"
#include "qvina2.h"
#include "firefly.h"
#include "linf9.h"
#include "xbsh.h"
#include "dkoes.h"
#include "file.h"
#include "conf.h"
#include "model.h"
#include "common.h"
#include "cache.h"
#include "non_cache.h"
#include "glycotorch.h"
#include "vinacarb.h"
#include <functional>
#include "ad4cache.h"
#include "quasi_newton.h"
#include "coords.h" // add_to_output_container
#include "utils.h"
#include "scoring_function.h"
#include "precalculate.h"
#include <memory>


class vina_runtime_error : public std::exception {
public:
    explicit vina_runtime_error(const std::string & message)
            : m_message("\n\nVina runtime error: " + message + "\n") {}

    virtual const char* what() const throw () {
        return m_message.c_str();
    }

private:
    const std::string m_message;
};

class Vina {
public:
	// Constructor
	Vina(const std::string &sf_name="vina", int cpu=0, int seed=0, int verbosity=1, bool no_refine=false, std::function<void(double)>* progress_callback = NULL) {
		m_verbosity = verbosity;
		m_receptor_initialized = false;
		m_ligand_initialized = false;
		m_map_initialized = false;
		m_seed = generate_seed(seed);
		m_no_refine = no_refine;
		m_progress_callback = progress_callback;

		// Look for the number of cpu
		if (cpu <= 0) {
			unsigned num_cpus = boost::thread::hardware_concurrency();

			if (num_cpus > 0) {
				m_cpu = num_cpus;
			} else {
				std::cerr << "WARNING: Could not determined the number of concurrent thread supported on this machine. ";
				std::cerr << "You might need to set it manually using cpu argument or fix the issue.\n";
				exit(EXIT_FAILURE);
			}
		} else {
			m_cpu = cpu;
		}

		if (sf_name.compare("vina") == 0) {
			m_sf_choice = SF_VINA;
			set_vina_weights();
		} else if (sf_name.compare("vinardo") == 0) {
			m_sf_choice = SF_VINARDO;
			set_vinardo_weights();
		} else if (sf_name.compare("ad4") == 0) {
			m_sf_choice = SF_AD42;
			set_ad4_weights();
		} else {
			std::cerr << "ERROR: Scoring function " << sf_name << " not implemented (choices: vina, vinardo or ad4)\n";
			exit (EXIT_FAILURE);
		}
	}
	// Destructor
	~Vina();

	void cite();
	int seed() { return m_seed; }
	void set_receptor(const std::string &rigid_name=std::string(), const std::string &flex_name=std::string());
	void set_ligand_from_string(const std::string &ligand_string);
	void set_ligand_from_string(const std::vector<std::string> &ligand_string);
	void set_ligand_from_file(const std::string& ligand_name);
	void set_ligand_from_file(const std::vector<std::string>& ligand_name);
	//void set_ligand(OpenBabel::OBMol* mol);
	//void set_ligand(std::vector<OpenBabel::OBMol*> mol);
	void set_vina_weights(double weight_gauss1=-0.035579, double weight_gauss2=-0.005156,
						       double weight_repulsion=0.840245, double weight_hydrophobic=-0.035069,
						       double weight_hydrogen=-0.587439, double weight_glue=50,
						       double weight_rot=0.05846);
	void set_vinardo_weights(double weight_gauss1=-0.045,
							       double weight_repulsion=0.8, double weight_hydrophobic=-0.035,
							       double weight_hydrogen=-0.600, double weight_glue=50,
							       double weight_rot=0.05846);
	void set_ad4_weights(double weight_ad4_vdw=0.1662, double weight_ad4_hb=0.1209,
						      double weight_ad4_elec=0.1406, double weight_ad4_dsolv=0.1322,
						      double weight_glue=50, double weight_ad4_rot=0.2983);
	std::vector<double> grid_dimensions_from_ligand(double buffer_size=4);
	void compute_vina_maps(double center_x, double center_y, double center_z,
								  double size_x, double size_y, double size_z,
								  double granularity=0.5, bool force_even_voxels=false);
	void load_maps(std::string maps);
	void randomize(const int max_steps=10000);
	std::vector<double> score();
	std::vector<double> score(double intramolecular_energy);
	std::vector<double> optimize(const int max_steps=0);
	void global_search(const int exhaustiveness=8, const int n_poses=20, const double min_rmsd=1.0, const int max_evals=0);
	// Search algorithm selection: "mc" (default, Vina Monte Carlo) or "aco" (ant colony optimization)
	void set_search(const std::string& method, const ant_colony& aco_params = ant_colony());
	// vinaverse: grey wolf optimizer (GWOVina), --search gwo
	void set_search_gwo(const grey_wolf_optimizer& gwo_params);
	// vinaverse: particle swarm (PSOVina / PSOVina2LS), --search pso | pso2ls
	void set_search_pso(const particle_swarm& pso_params);
	// vinaverse: random-drift particle swarm (RDPSOVina), --search rdpso
	void set_search_rdpso(const random_drift_pso& rdpso_params);
	// vinaverse: multi-swarm cooperative PSO (MPSOVina), --search mpso
	void set_search_mpso(const multi_swarm_pso& mpso_params);
	// vinaverse: fireworks algorithm (FWAVina), --search fwa
	void set_search_fwa(const fireworks& fwa_params);
	// vinaverse: L-SHADE + Adam (AutoDock Koto), --search koto
	void set_search_koto(const koto_lshade& koto_params);
	// vinaverse: multi-species PSO (EMPSOVina), --search empso
	void set_search_empso(const multi_species_pso& empso_params);
	// vinaverse: idock Monte Carlo + BFGS, --search idock (exhaustiveness = idock --tasks)
	void set_search_idock(const idock_mc& idock_params);
	// vinaverse: firefly algorithm (FireflyVina2LS), --search firefly
	void set_search_firefly(const firefly_search& firefly_params);
	// vinaverse: Vina + halogen-bond (XBSF) and/or sulfur σ-hole terms (docs/engines/vina_xbsh.md).
	// halogen + sulfur = --scoring vina_xbsh; halogen only = vina_xb; sulfur only = vinaSH.
	void set_xbsh(bool on, bool halogen = true, bool sulfur = true) {
		m_xbsh = on; m_xbsh_halogen = halogen; m_xbsh_sulfur = sulfur;
	}
	void set_vinardo_smina(bool on) { m_vinardo_smina = on; set_forcefield(); } // before set_receptor / set_ligand
	// vinaverse: smina's dkoes_scoring / dkoes_fast with its trained weights (docs/engines/dkoes.md). Before set_receptor.
	void set_dkoes(sf_variant variant);
	// vinaverse: Lin_F9 (--scoring lin_f9, docs/engines/lin_f9.md). Before set_receptor.
	void set_lin_f9();
	// vinaverse: GlycoTorch-Vina CHI energy (--scoring glycotorch). Before set_ligand.
	void set_glycotorch(bool on, double chi_coeff, double chi_cutoff) { m_glyco = on; m_chi.coeff = chi_coeff; m_chi.cutoff = chi_cutoff; }
	double glycotorch_energy() const { return m_glyco ? m_chi.energy(m_model) : 0; } // current conf, for --score_only
	std::vector<std::string> glycotorch_linkages() const; // label, φ, ψ of each linkage at the current conf
	// vinaverse: Vina-Carb CHI energy (--scoring vina_carb). Before set_ligand.
	void set_vinacarb(bool on, double chi_coeff, double chi_cutoff) { m_vc = on; m_vcchi.coeff = chi_coeff; m_vcchi.cutoff = chi_cutoff; }
	double vinacarb_energy() const { return m_vc ? m_vcchi.energy(m_model.coords_for_glycotorch()) : 0; } // current conf
	std::vector<std::string> vinacarb_linkages() const; // perceived linkage fields
	std::vector<double> xbsh_raw_terms(); // unweighted Cl, Br, I, S terms of the current pose
	double xbsh_gradient_error();          // test hook, see xbsh_grid::gradient_error
	double lin_f9_mbond_raw() const { return m_lin_f9 ? m_linf9_nc.raw_term(m_model) : 0; } // unweighted Mbond
	double lin_f9_mbond_gradient_error() const { return m_linf9_nc.gradient_error(m_model); } // test hook
	double dkoes_energy(bool exact) const { return (exact ? m_dkoes_nc : m_dkoes_grid).energy(m_model); } // test hook
	double dkoes_gradient_error(bool exact, sz* skipped) const { return (exact ? m_dkoes_nc : m_dkoes_grid).gradient_error(m_model, 1e-5, skipped); } // test hook
	// MC steps per chain; 0 = Vina's size heuristic. Lets the MC budget be matched by realised
	// evaluation count instead of by cutting local searches short with max_evals.
	void set_mc_steps(unsigned steps) { m_mc_steps = steps; }
	std::string get_poses(int how_many=9, double energy_range=3.0);
	std::vector< std::vector<double> > get_poses_coordinates(int how_many=9, double energy_range=3.0);
	std::vector< std::vector<double> > get_poses_energies(int how_many=9, double energy_range=3.0);
	void write_pose(const std::string &output_name, const std::string &remark = std::string());
	void write_poses(const std::string &output_name, int how_many=9, double energy_range=3.0);
	void write_maps(const std::string& map_prefix="receptor", const std::string& gpf_filename="NULL",
					    const std::string& fld_filename="NULL", const std::string& receptor_filename="NULL");
	void show_score(const std::vector<double> energies);

private:
	// model and poses
	model m_receptor;
	model m_model;
	output_container m_poses;
	//OpenBabel::OBMol m_mol;
	bool m_receptor_initialized;
	bool m_ligand_initialized;
	// scoring function
	scoring_function_choice m_sf_choice;
	flv m_weights;
	std::shared_ptr<ScoringFunction> m_scoring_function;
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
	bool m_no_refine;
	bool m_use_aco = false;
	bool m_use_gwo = false;
	bool m_use_qvina2 = false; // vinaverse: --search qvina2
	bool m_use_qvinaw = false; // vinaverse: --search qvinaw (with m_use_qvina2)
	vec m_box_center = vec(0, 0, 0), m_box_size = vec(0, 0, 0); // as given to compute_vina_maps (QVina-W octree)
	bool m_use_pso = false;
	particle_swarm m_pso;
	bool m_use_rdpso = false;
	random_drift_pso m_rdpso;
	bool m_use_mpso = false;
	multi_swarm_pso m_mpso;
	bool m_use_fwa = false;
	fireworks m_fwa;
	bool m_use_koto = false;
	bool m_non_cache_initialized = false; // vinaverse: m_non_cache built (Koto needs it even with no_refine)
	koto_lshade m_koto;
	bool m_use_empso = false;
	multi_species_pso m_empso;
	bool m_use_idock = false;
	idock_mc m_idock;
	bool m_use_firefly = false;
	firefly_search m_firefly;
	void reset_search() { m_use_aco = m_use_gwo = m_use_qvina2 = m_use_qvinaw = m_use_pso = m_use_rdpso = m_use_mpso = m_use_fwa = m_use_koto = m_use_empso = m_use_idock = m_use_firefly = false; }
	bool m_xbsh = false;
	bool m_xbsh_halogen = true, m_xbsh_sulfur = true; // which kinds take part (set_xbsh)
	bool m_vinardo_smina = false; // vinaverse: smina's vinardo atom typing (model::retype_vinardo_smina)
	bool m_glyco = false;         // vinaverse: --scoring glycotorch
	sf_variant m_dkoes = SFV_DEFAULT; // vinaverse: SFV_DKOES_SCORING / SFV_DKOES_FAST
	bool m_lin_f9 = false;       // vinaverse: --scoring lin_f9
	dkoes_grid m_dkoes_grid;     // dkoes_scoring desolvation: maps on m_grid (search)
	dkoes_grid m_dkoes_nc;       // explicit receptor atoms on m_non_cache (refinement, scoring)
	void check_dkoes() const;
	void check_lin_f9() const;
	void check_lin_f9_box(const vec& c1, const vec& c2) const;
	glycotorch m_chi;
	bool m_vc = false;            // vinaverse: --scoring vina_carb
	vinacarb m_vcchi;
	chi_grid m_chi_search, m_chi_refine; // CHI (glycotorch or vina_carb) on top of search_grid_base() / refine_grid_base()
	const chi_term* active_chi() const { return m_glyco ? static_cast<const chi_term*>(&m_chi) : m_vc ? &m_vcchi : NULL; }
	void prepare_glycotorch(const std::string& ligand_string);
	void prepare_vinacarb(const std::string& ligand_string);
	const igrid& search_grid_base();
	const igrid& refine_grid_base();
	linf9_grid m_linf9_grid; // vinaverse: Lin_F9 metal bond, wraps m_grid (search)
	linf9_grid m_linf9_nc;   // and m_non_cache (refinement, scoring)
	void prepare_lin_f9();
	xbsh_grid m_xbsh_grid; // wraps m_grid (search)
	xbsh_grid m_xbsh_nc;   // wraps m_non_cache (refinement, scoring)
	void prepare_xbsh();
	const igrid& search_grid();
	const igrid& refine_grid();
	grey_wolf_optimizer m_gwo;
	unsigned m_mc_steps = 0;
	ant_colony m_aco;
	std::function<void(double)>* m_progress_callback;

	std::string vina_remarks(output_type& pose, fl lb, fl ub);
	output_container remove_redundant(const output_container& in, fl min_rmsd);

	void set_forcefield();
	std::vector<double> optimize(output_type& out, const int max_steps=0);
	int generate_seed(const int seed=0);
};

#endif
