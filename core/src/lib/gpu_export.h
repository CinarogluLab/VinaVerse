/*

   vinaverse: plain-array export of what a GPU search needs from vv_core: the receptor
   grids of the ligand's XS types, the ligand tree, local coordinates and atom typing, the intramolecular pairs and
   their tables. Host code, no CUDA: the separate CUDA line of work uploads these. First scope: one ligand, rigid receptor, grids from
   compute_vina_maps (vina / vinardo scoring); anything else is rejected.

*/

#ifndef VINA_GPU_EXPORT_H
#define VINA_GPU_EXPORT_H

#include <vector>

#include "cache.h"
#include "model.h"
#include "precalculate.h"

struct gpu_grid { // as grid (grid.h): m_data(x, y, z) at data[x + dim0 * (y + dim1 * z)]
	float init[3], factor[3], factor_inv[3], dim_minus_1[3];
	double init_d[3], factor_d[3], factor_inv_d[3]; // the grid's own geometry, for the final scoring in double
	int dim[3];
	std::vector<float> data;
};

struct gpu_node {  // pre-order (the order set_conf and derivative consume torsions); node 0 = the rigid root
	int begin, end; // atom range
	int parent;     // -1 for the root
	float rel_origin[3], rel_axis[3]; // segment: origin and torsion axis in the parent frame (initial parent orientation is identity)
};

struct gpu_pair { int a, b, table; };

struct gpu_ligand_data {
	int n_atoms = 0;    // movable atoms (the ligand's, hydrogens included)
	int n_torsions = 0; // = nodes - 1
	int torsdof = 0;    // the ligand's TORSDOF (model::ligand_degrees_of_freedom)
	std::vector<float> local;        // 3 per atom: coordinates in the atom's node frame (model::atoms[i].coords)
	std::vector<double> local_d;     // the same in double (final scoring runs in double: the fast tables are step functions)
	std::vector<double> rel_d;       // 6 per node: rel_origin, rel_axis in double
	std::vector<float> start_coords; // 3 per atom: the model's current coordinates (the input pose; mutate's first gyration radius)
	float start_origin[3];           // the root frame's origin at that conf (model::gyration_radius measures from it)
	std::vector<int> atom_grid;      // grid index per atom, -1 = no grid term (hydrogens, glue atoms)
	std::vector<unsigned char> heavy; // 1 for heavy atoms (gyration radius, output RMSD)
	std::vector<gpu_node> nodes;
	std::vector<gpu_pair> pairs;     // ligand intramolecular pairs (model::ligands[0].pairs)
	std::vector<float> pair_desolv;  // dkoes_scoring: per pair S_a V_b + S_b V_a (weighted), added with exp(-r²/(2σ)²); empty otherwise
	std::vector<float> tables;       // per table: table_n (e, dor) pairs (precalculate_element::smooth)
	std::vector<float> tables_fast;  // per table: table_n fast values (precalculate_element::fast; final scoring)
	int table_n = 0;
	float table_factor = 0, cutoff_sqr = 0;
	std::vector<gpu_grid> grids;
	float slope = 0;                  // out-of-grid penalty (cache)
	float corner1[3], corner2[3];     // search box
	double corner1_d[3], corner2_d[3]; // the same in double
	int ad4 = 0;                      // --scoring ad4: atom_grid = the AD-type map, plus elec (x q) and desolv (x |q|) maps
	int ad4_elec = -1, ad4_desolv = -1;
	std::vector<float> charge;        // per atom (ad4)
	std::vector<double> charge_d;     // the same in double (final scoring: it multiplies the slope-1e6 penalty)
	int xbsh = 0;                     // vina_xbsh: XB / SH pairs (xbsh.cpp); ligand donors: atom, kind, radius, references
	std::vector<int> xd_atom, xd_kind, xd_ref_off, xd_refs; std::vector<float> xd_rad;
	std::vector<int> xa_atom, xa_s; std::vector<float> xa_rad;           // ligand acceptors (is_s: element S)
	std::vector<float> ra_xyz, ra_rad; std::vector<int> ra_s;           // receptor acceptors
	std::vector<float> rd_xyz, rd_rad, rd_refs; std::vector<int> rd_kind, rd_ref_off; // receptor donors (reference coordinates)
	std::vector<double> ra_xyz_d, rd_xyz_d, rd_refs_d; // the receptor coordinates in double (final scoring)
	float xw[4] = {0, 0, 0, 0};       // weights Cl, Br, I, S
	int dkoes = 0;                    // dkoes_scoring: receptor-ligand desolvation (dkoes.h), searched on two maps
	gpu_grid dk_gv, dk_gs;            // GV = sum V_b g, GS = sum S_b g
	std::vector<float> dk_s, dk_v;    // per ligand atom S_a, V_a (0 for atoms the term skips)
	float dk_w = 0;                   // the term's weight
};

// explicit receptor atoms for refinement and scoring (non_cache, precalculate by XS type pair)
struct gpu_receptor_data {
	std::vector<float> coords;     // 3 per receptor heavy atom with an XS type (non_cache's candidates)
	std::vector<double> coords_d;  // the same in double (final scoring)
	double box_begin_d[3], box_end_d[3];
	std::vector<int> type;         // its receptor-type index (into the table rows)
	int n_rec_types = 0;
	std::vector<int> lig_type;     // per ligand atom: ligand-type index, -1 = no term (as non_cache skips it)
	int n_lig_types = 0;
	std::vector<float> smooth;     // table (lig type, rec type) = lt * n_rec_types + rt: table_n (e, dor) pairs
	std::vector<float> fast;       // the same tables' fast values (table_n each)
	int table_n = 0;
	float table_factor = 0, cutoff_sqr = 0;
	float box_begin[3], box_end[3]; // grid dims (non_cache clamps ligand atoms into them)
	// cell list over the box: cell c holds the receptor atoms within cutoff of any point of cell c
	float cell_origin[3], cell_size = 0;
	int cell_dim[3];
	std::vector<int> cell_offset, cell_atoms;
	std::vector<float> dk_s, dk_v; // dkoes_scoring: per receptor atom (this order) S_b, V_b, 0 for atoms the term skips
};

struct gpu_export {
	// throws std::runtime_error for unsupported models (flexible residues, several ligands, glue pairs, dkoes)
	static gpu_ligand_data ligand(const model& m, const precalculate_byatom& p, const cache& g) { return ligand_impl(m, p, &g, nullptr); }
	static gpu_ligand_data ligand_ad4(const model& m, const precalculate_byatom& p, const struct ad4cache& a) { return ligand_impl(m, p, nullptr, &a); }
	static gpu_ligand_data ligand_impl(const model& m, const precalculate_byatom& p, const cache* g, const struct ad4cache* a);
	static void dkoes(gpu_ligand_data& d, const model& m, const struct dkoes_grid& g, fl weight); // dkoes_scoring
	static void xbsh(gpu_ligand_data& d, const model& m, const struct xbsh_grid& g); // vina_xbsh
	static void receptor_dkoes(gpu_receptor_data& r, const model& m); // dkoes_scoring: explicit desolvation parameters
	static gpu_receptor_data receptor(const model& m, const precalculate& psf, const cache& g);
private:
	static void walk(const branches& bs, int parent, std::vector<gpu_node>& out); // pre-order, as branches_set_conf
	static void rel_double(const branches& bs, std::vector<double>& out);
};

#endif
