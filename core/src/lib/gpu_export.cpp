/*

   vinaverse: GPU data export, see gpu_export.h.

*/

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

#include "gpu_export.h"
#include "ad4cache.h"
#include "dkoes.h"
#include "xbsh.h"
#include "potentials.h"

namespace {

void put3(float* out, const vec& v) { out[0] = float(v[0]); out[1] = float(v[1]); out[2] = float(v[2]); }

} // namespace

void gpu_export::rel_double(const branches& bs, std::vector<double>& out) { // same pre-order as walk
	for (const branch& b : bs) {
		for (int k = 0; k < 3; ++k) out.push_back(b.node.relative_origin[k]);
		for (int k = 0; k < 3; ++k) out.push_back(b.node.relative_axis[k]);
		rel_double(b.children, out);
	}
}

void gpu_export::walk(const branches& bs, int parent, std::vector<gpu_node>& out) {
	for (const branch& b : bs) {
		gpu_node n;
		n.begin = int(b.node.begin);
		n.end = int(b.node.end);
		n.parent = parent;
		put3(n.rel_origin, b.node.relative_origin);
		put3(n.rel_axis, b.node.relative_axis);
		out.push_back(n);
		walk(b.children, int(out.size()) - 1, out);
	}
}

static gpu_grid to_gpu_grid(const grid& src) {
	gpu_grid gg;
	for (int k = 0; k < 3; ++k) { // factor and dim - 1 as grid::init derives them
		const fl dm1 = fl(src.m_data.dim(k)) - 1;
		gg.init[k] = float(src.m_init[k]);
		gg.factor[k] = float(dm1 / src.m_range[k]);
		gg.factor_inv[k] = float(src.m_factor_inv[k]);
		gg.dim_minus_1[k] = float(dm1);
		gg.dim[k] = int(src.m_data.dim(k));
		gg.init_d[k] = src.m_init[k]; gg.factor_d[k] = dm1 / src.m_range[k]; gg.factor_inv_d[k] = src.m_factor_inv[k]; // bitwise grid::init
	}
	gg.data.resize(sz(gg.dim[0]) * gg.dim[1] * gg.dim[2]);
	for (int z = 0; z < gg.dim[2]; ++z)
		for (int y = 0; y < gg.dim[1]; ++y)
			for (int x = 0; x < gg.dim[0]; ++x)
				gg.data[x + sz(gg.dim[0]) * (y + sz(gg.dim[1]) * z)] = float(src.m_data(x, y, z));
	return gg;
}

// vina_xbsh: the donor / acceptor lists of xbsh_grid::setup for this model (built here: gpu_data may run before
// Vina::prepare_xbsh), the weights of the Vina object's grid
void gpu_export::xbsh(gpu_ligand_data& d, const model& m, const xbsh_grid& g) {
	xbsh_grid x;
	x.setup(m);
	d.xbsh = 1;
	for (int k = 0; k < 4; ++k) d.xw[k] = float(g.weights[k]);
	for (const xbsh_donor& dn : x.lig_donors) {
		d.xd_atom.push_back(int(dn.atom.i)); d.xd_kind.push_back(int(dn.kind)); d.xd_rad.push_back(float(dn.radius));
		d.xd_ref_off.push_back(int(d.xd_refs.size()));
		for (const atom_index& r : dn.ref) {
			if (r.in_grid) throw std::runtime_error("GPU search: a ligand XB/SH donor references a receptor atom");
			d.xd_refs.push_back(int(r.i));
		}
	}
	d.xd_ref_off.push_back(int(d.xd_refs.size()));
	for (const xbsh_acceptor& ac : x.lig_acceptors) {
		d.xa_atom.push_back(int(ac.atom.i)); d.xa_rad.push_back(float(ac.radius)); d.xa_s.push_back(ac.el == EL_TYPE_S);
	}
	for (const xbsh_acceptor& ac : x.rec_acceptors) {
		const vec& p = m.atom_coords(ac.atom);
		for (int k = 0; k < 3; ++k) { d.ra_xyz.push_back(float(p[k])); d.ra_xyz_d.push_back(p[k]); }
		d.ra_rad.push_back(float(ac.radius)); d.ra_s.push_back(ac.el == EL_TYPE_S);
	}
	for (const xbsh_donor& dn : x.rec_donors) {
		const vec& p = m.atom_coords(dn.atom);
		for (int k = 0; k < 3; ++k) { d.rd_xyz.push_back(float(p[k])); d.rd_xyz_d.push_back(p[k]); }
		d.rd_rad.push_back(float(dn.radius)); d.rd_kind.push_back(int(dn.kind));
		d.rd_ref_off.push_back(int(d.rd_refs.size() / 3));
		for (const atom_index& r : dn.ref) {
			if (!r.in_grid) throw std::runtime_error("GPU search: a receptor XB/SH donor references a ligand atom");
			const vec& q = m.atom_coords(r);
			for (int k = 0; k < 3; ++k) { d.rd_refs.push_back(float(q[k])); d.rd_refs_d.push_back(q[k]); }
		}
	}
	d.rd_ref_off.push_back(int(d.rd_refs.size() / 3));
}

// dkoes_scoring, explicit receptor atoms (dkoes_grid::build_exact / atom_energy): S_b, V_b per receptor atom in the
// order gpu_export::receptor keeps them (XS type < XS_TYPE_SIZE), 0 for atoms without the term
void gpu_export::receptor_dkoes(gpu_receptor_data& r, const model& m) {
	const sz nat = num_atom_types(atom_type::XS);
	r.dk_s.clear(); r.dk_v.clear();
	for (const atom& a : m.grid_atoms) {
		if (a.get(atom_type::XS) >= nat) continue;
		const bool on = dkoes_desolvation_atom(a);
		r.dk_s.push_back(on ? float(dkoes_solvation(a)) : 0.0f);
		r.dk_v.push_back(on ? float(dkoes_volume(a)) : 0.0f);
	}
	if (r.dk_s.size() * 3 != r.coords.size()) throw std::runtime_error("GPU: dkoes receptor parameters out of step with the receptor atoms");
}

// dkoes_scoring: the desolvation maps and per-atom parameters (dkoes_grid::atom_energy, map branch)
void gpu_export::dkoes(gpu_ligand_data& d, const model& m, const dkoes_grid& g, fl weight) {
	if (g.exact || !g.gv.initialized()) throw std::runtime_error("GPU search: dkoes_scoring desolvation maps not built (compute maps first)");
	d.dkoes = 1;
	d.dk_gv = to_gpu_grid(g.gv);
	d.dk_gs = to_gpu_grid(g.gs);
	d.dk_w = float(weight);
	d.dk_s.assign(d.n_atoms, 0);
	d.dk_v.assign(d.n_atoms, 0);
	for (int i = 0; i < d.n_atoms; ++i) {
		const atom& a = m.atoms[i];
		if (!dkoes_desolvation_atom(a)) continue;
		d.dk_s[i] = float(dkoes_solvation(a));
		d.dk_v[i] = float(dkoes_volume(a));
	}
}

gpu_ligand_data gpu_export::ligand_impl(const model& m, const precalculate_byatom& p, const cache* g, const ad4cache* a4) {
	if (m.num_ligands() != 1) throw std::runtime_error("GPU search: exactly one ligand per run");
	if (m.num_flex() > 0) throw std::runtime_error("GPU search: flexible residues are not supported yet");
	if (!m.glue_pairs.empty() || !m.inter_pairs.empty() || !m.other_pairs.empty())
		throw std::runtime_error("GPU search: glue (macrocycle) and inter-molecular pairs are not supported yet");
	const ::ligand& lig = m.ligands[0];
	if (lig.begin != 0 || lig.end != m.num_movable_atoms())
		throw std::runtime_error("GPU search: unexpected ligand atom range");

	gpu_ligand_data d;
	d.n_atoms = int(m.num_movable_atoms());
	gpu_node root;
	root.begin = int(lig.node.begin);
	root.end = int(lig.node.end);
	root.parent = -1;
	for (int k = 0; k < 3; ++k) root.rel_origin[k] = root.rel_axis[k] = 0;
	d.nodes.push_back(root);
	walk(lig.children, 0, d.nodes);
	d.n_torsions = int(d.nodes.size()) - 1;
	d.torsdof = int(m.ligand_degrees_of_freedom(0)); // TORSDOF (Koto sizes its vectors by it)
	d.rel_d.assign(6, 0.0); // root: unused
	rel_double(lig.children, d.rel_d);

	d.local.resize(3 * d.n_atoms);
	d.start_coords.resize(3 * d.n_atoms);
	d.atom_grid.assign(d.n_atoms, -1);
	d.heavy.assign(d.n_atoms, 0);
	std::map<sz, int> grid_of_type;
	const sz nat = num_atom_types(atom_type::XS);
	for (int i = 0; i < d.n_atoms; ++i) {
		const atom& a = m.atoms[i];
		put3(&d.local[3 * i], a.coords);
		for (int k = 0; k < 3; ++k) d.local_d.push_back(a.coords[k]);
		put3(&d.start_coords[3 * i], m.coords[i]);
		d.heavy[i] = a.el != EL_TYPE_H;
		d.charge.push_back(float(a.charge));
		d.charge_d.push_back(a.charge);
		sz t;
		if (a4) { // as ad4cache::eval_deriv: G0..G3 get nothing, CG0..CG3 are C
			t = a.get(atom_type::AD);
			if (t == AD_TYPE_G0 || t == AD_TYPE_G1 || t == AD_TYPE_G2 || t == AD_TYPE_G3) continue;
			if (t == AD_TYPE_CG0 || t == AD_TYPE_CG1 || t == AD_TYPE_CG2 || t == AD_TYPE_CG3) t = AD_TYPE_C;
		} else {
			t = a.get(atom_type::XS);
			if (t >= nat || t == XS_TYPE_G0 || t == XS_TYPE_G1 || t == XS_TYPE_G2 || t == XS_TYPE_G3) continue; // as cache::eval
			if (t == XS_TYPE_C_H_CG0 || t == XS_TYPE_C_H_CG1 || t == XS_TYPE_C_H_CG2 || t == XS_TYPE_C_H_CG3) t = XS_TYPE_C_H;
			if (t == XS_TYPE_C_P_CG0 || t == XS_TYPE_C_P_CG1 || t == XS_TYPE_C_P_CG2 || t == XS_TYPE_C_P_CG3) t = XS_TYPE_C_P;
		}
		auto it = grid_of_type.find(t);
		if (it == grid_of_type.end()) {
			const grid& src = a4 ? a4->m_grids[t] : g->m_grids[t];
			if (!src.initialized()) throw std::runtime_error("GPU search: no grid for a ligand atom type (compute maps first)");
			const gpu_grid gg = to_gpu_grid(src);
			it = grid_of_type.insert(std::make_pair(t, int(d.grids.size()))).first;
			d.grids.push_back(gg);
		}
		d.atom_grid[i] = it->second;
	}

	d.table_factor = float(p.m_factor);
	d.cutoff_sqr = float(p.m_cutoff_sqr);
	d.table_n = int(p.m_data(0).smooth.size());
	std::map<sz, int> table_of; // triangular index -> table
	for (const interacting_pair& ip : lig.pairs) {
		const sz idx = p.m_data.index_permissive(p.m_row[ip.a], p.m_row[ip.b]);
		auto it = table_of.find(idx);
		if (it == table_of.end()) {
			it = table_of.insert(std::make_pair(idx, int(table_of.size()))).first;
			for (const pr& q : p.m_data(idx).smooth) { d.tables.push_back(float(q.first)); d.tables.push_back(float(q.second)); }
			for (fl q : p.m_data(idx).fast) d.tables_fast.push_back(float(q));
		}
		d.pairs.push_back({int(ip.a), int(ip.b), it->second});
		if (p.m_desolv) d.pair_desolv.push_back(float(p.desolv(ip.a, ip.b))); // dkoes_scoring: per atom pair, outside the tables
	}
	put3(d.start_origin, lig.node.get_origin());
	if (a4) { // the electrostatics and desolvation maps (ad4cache: AD_TYPE_SIZE, AD_TYPE_SIZE + 1)
		for (int k = 0; k < 2; ++k) {
			const grid& src = a4->m_grids[AD_TYPE_SIZE + k];
			if (!src.initialized()) throw std::runtime_error("GPU search: AD4 electrostatics / desolvation maps missing (--maps)");
			(k ? d.ad4_desolv : d.ad4_elec) = int(d.grids.size());
			d.grids.push_back(to_gpu_grid(src));
		}
		d.ad4 = 1;
	}
	const vec c1 = a4 ? a4->corner1() : g->corner1(), c2 = a4 ? a4->corner2() : g->corner2();
	d.slope = float(a4 ? a4->m_slope : g->m_slope);
	put3(d.corner1, c1);
	put3(d.corner2, c2);
	for (int k = 0; k < 3; ++k) { d.corner1_d[k] = c1[k]; d.corner2_d[k] = c2[k]; } // exact (ACO trail bins)
	return d;
}

gpu_receptor_data gpu_export::receptor(const model& m, const precalculate& psf, const cache& g) {
	gpu_receptor_data r;
	const sz nat = num_atom_types(atom_type::XS);
	std::map<sz, int> lig_types, rec_types;
	for (sz i = 0; i < m.num_movable_atoms(); ++i) { // non_cache: skip types >= nat and glue atoms; CG carbons map to C_H / C_P
		sz t = m.atoms[i].get(atom_type::XS);
		if (t >= nat || t == XS_TYPE_G0 || t == XS_TYPE_G1 || t == XS_TYPE_G2 || t == XS_TYPE_G3) { r.lig_type.push_back(-1); continue; }
		if (!lig_types.count(t)) { const int k = int(lig_types.size()); lig_types[t] = k; }
		r.lig_type.push_back(lig_types[t]);
	}
	std::vector<sz> rec_raw;
	for (const atom& a : m.grid_atoms) {
		const sz t = a.get(atom_type::XS);
		if (t >= nat) continue;
		if (!rec_types.count(t)) { const int k = int(rec_types.size()); rec_types[t] = k; }
		r.coords.push_back(float(a.coords[0])); r.coords.push_back(float(a.coords[1])); r.coords.push_back(float(a.coords[2]));
		for (int k = 0; k < 3; ++k) r.coords_d.push_back(a.coords[k]);
		r.type.push_back(rec_types[t]);
		rec_raw.push_back(t);
	}
	r.n_lig_types = int(lig_types.size());
	r.n_rec_types = int(rec_types.size());
	r.table_factor = float(psf.factor()); // not element(0): sparse tables leave unused pairs empty
	r.cutoff_sqr = float(psf.cutoff_sqr());
	r.table_n = int(psf.table_size());
	std::vector<sz> lt(r.n_lig_types), rt(r.n_rec_types);
	for (auto& kv : lig_types) lt[kv.second] = kv.first;
	for (auto& kv : rec_types) rt[kv.second] = kv.first;
	for (int a = 0; a < r.n_lig_types; ++a)
		for (int b = 0; b < r.n_rec_types; ++b) {
			const precalculate_element& el = psf.element(triangular_matrix_index_permissive(nat, lt[a], rt[b]));
			for (const pr& q : el.smooth) { r.smooth.push_back(float(q.first)); r.smooth.push_back(float(q.second)); }
			for (fl v : el.fast) r.fast.push_back(float(v));
		}
	const grid_dims gd = g.m_gd;
	for (int k = 0; k < 3; ++k) {
		r.box_begin[k] = float(gd[k].begin); r.box_end[k] = float(gd[k].end);
		r.box_begin_d[k] = gd[k].begin; r.box_end_d[k] = gd[k].end;
	}
	// cell list over the box (ligand atoms are clamped into it): 4 Å cells, each listing the atoms within cutoff of the
	// cell (distance to the cell's box below the cutoff), a superset of every in-cell point's neighbours
	r.cell_size = 4;
	const double cutoff = std::sqrt(double(psf.cutoff_sqr()));
	for (int k = 0; k < 3; ++k) {
		r.cell_origin[k] = r.box_begin[k];
		r.cell_dim[k] = std::max(1, int(std::ceil((gd[k].end - gd[k].begin) / r.cell_size)));
	}
	r.cell_offset.push_back(0);
	const sz n_rec = r.type.size();
	for (int z = 0; z < r.cell_dim[2]; ++z)
		for (int y = 0; y < r.cell_dim[1]; ++y)
			for (int x = 0; x < r.cell_dim[0]; ++x) {
				const int ci[3] = {x, y, z};
				for (sz j = 0; j < n_rec; ++j) {
					double d2 = 0;
					for (int k = 0; k < 3; ++k) {
						const double lo = r.cell_origin[k] + ci[k] * r.cell_size, hi = lo + r.cell_size, c = r.coords[3 * j + k];
						const double d = c < lo ? lo - c : (c > hi ? c - hi : 0);
						d2 += d * d;
					}
					if (d2 < cutoff * cutoff + 1e-3) r.cell_atoms.push_back(int(j));
				}
				r.cell_offset.push_back(int(r.cell_atoms.size()));
			}
	return r;
}
