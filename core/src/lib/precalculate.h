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

#ifndef VINA_PRECALCULATE_H
#define VINA_PRECALCULATE_H

#include "scoring_function.h"
#include "matrix.h"


//Forward declaration
struct model;

struct precalculate_element
{
public:
    precalculate_element() : factor(32) { }
    precalculate_element(sz n, fl factor_) : fast(n, 0), smooth(n, pr(0, 0)), factor(factor_) { }
    const fl* fast_data() const { return fast.data(); }
    fl get_factor() const { return factor; }
    fl eval_fast(fl r2) const{
        assert(r2 * factor < fast.size());
        sz i = sz(factor * r2); // r2 is expected < cutoff_sqr, and cutoff_sqr * factor + 1 < n, so no overflow
        assert(i < fast.size());
        return fast[i];
    };
    pr eval_deriv(fl r2) const{
        fl r2_factored = factor * r2;
        assert(r2_factored + 1 < smooth.size());
        sz i1 = sz(r2_factored);
        sz i2 = i1 + 1; // r2 is expected < cutoff_sqr, and cutoff_sqr * factor + 1 < n, so no overflow
        assert(i1 < smooth.size());
        assert(i2 < smooth.size());
        fl rem = r2_factored - i1;
        assert(rem >= -epsilon_fl);
        assert(rem < 1 + epsilon_fl);
        const pr &p1 = smooth[i1];
        const pr &p2 = smooth[i2];
        fl e = p1.first + rem * (p2.first - p1.first);
        fl dor = p1.second + rem * (p2.second - p1.second);
        return pr(e, dor);
    };
    void init_from_smooth_fst(const flv &rs){
        sz n = smooth.size();
        VINA_CHECK(rs.size() == n);
        VINA_CHECK(fast.size() == n);
        VINA_FOR(i, n) {
            // calculate dor's
            fl &dor = smooth[i].second;
            if (i == 0 || i == n - 1)
                dor = 0;
            else {
                fl delta = rs[i + 1] - rs[i - 1];
                fl r = rs[i];
                dor = (smooth[i + 1].first - smooth[i - 1].first) / (delta * r);
            }
            // calculate fast's from smooth.first's
            fl f1 = smooth[i].first;
            fl f2 = (i + 1 >= n) ? 0 : smooth[i + 1].first;
            fast[i] = (f2 + f1) / 2;
        }
    };
    sz min_smooth_fst() const{
        sz tmp = 0; // returned if smooth.empty()
        VINA_FOR_IN(i_inv, smooth) {
            sz i = smooth.size() - i_inv - 1; // i_inv < smooth.size()  => i_inv + 1 <= smooth.size()
            if (i_inv == 0 || smooth[i].first < smooth[tmp].first)
                tmp = i;
        }
        return tmp;
    };
    void widen_smooth_fst(const flv &rs, fl left, fl right){
        flv tmp(smooth.size(), 0); // the new smooth[].first's
        sz min_index = min_smooth_fst();
        VINA_CHECK(min_index < rs.size()); // won't hold for n == 0
        VINA_CHECK(rs.size() == smooth.size());
        fl optimal_r = rs[min_index];
        VINA_FOR_IN(i, smooth)
        {
            fl r = rs[i];
            if (r < optimal_r - left)
                r += left;
            else if (r > optimal_r + right)
                r -= right;
            else
                r = optimal_r;

            if (r < 0)
                r = 0;
            if (r > rs.back())
                r = rs.back();

            tmp[i] = eval_deriv(sqr(r)).first;
        }
        VINA_FOR_IN(i, smooth)
        smooth[i].first = tmp[i];
    };
    void widen(const flv &rs, fl left, fl right){
        widen_smooth_fst(rs, left, right);
        init_from_smooth_fst(rs);
    };
    prv smooth; // [(e, dor)]
private:
    friend struct gpu_export; // vinaverse: GPU data export (gpu_export.h)
    flv fast;
    fl factor;
};

struct precalculate 
{
public:
    precalculate() { }
    // Vina-ACO: if only_types is given, only type pairs involving at least one of those types are
    // tabulated (the others stay zero and must not be used), which is all that grids and non_cache
    // need for a known ligand. Tabulated values are unchanged.
    precalculate(const ScoringFunction& sf, fl v=max_fl, fl factor=32, const szv* only_types=NULL){
        m_factor = factor;
        m_cutoff_sqr = sqr(sf.get_cutoff());
        m_max_cutoff_sqr = sqr(sf.get_max_cutoff());
        m_n = sz(m_factor * m_max_cutoff_sqr) + 3; // sz(factor * r^2) + 1 <= sz(factor * max_cutoff_sqr) + 2 <= n-1 < n  // see assert below
        //std::cout << "-- DEBUG -- sf.cutoff^2 in precalculate = " << m_max_cutoff_sqr << "\n";
        m_data = triangular_matrix<precalculate_element>(num_atom_types(sf.get_atom_typing()), precalculate_element());

        VINA_CHECK(m_factor > epsilon_fl);
        VINA_CHECK(sz(m_max_cutoff_sqr * m_factor) + 1 < m_n); // max_cutoff_sqr * factor is the largest float we may end up converting into sz, then 1 can be added to the result
        VINA_CHECK(m_max_cutoff_sqr * m_factor + 1 < m_n);

        flv rs = calculate_rs();
        std::vector<bool> wanted(m_data.dim(), only_types == NULL);
        if (only_types)
            VINA_FOR_IN(i, *only_types)
                if ((*only_types)[i] < wanted.size()) wanted[(*only_types)[i]] = true;

        VINA_FOR(t1, m_data.dim())
        {
            VINA_RANGE(t2, t1, m_data.dim())
            {
                if (!wanted[t1] && !wanted[t2]) continue;
                precalculate_element &p = m_data(t1, t2);
                p = precalculate_element(m_n, m_factor);
                // init smooth[].first
                VINA_FOR_IN(i, p.smooth)
                {
                    p.smooth[i].first = (std::min)(v, sf.eval(t1, t2, rs[i]));
                }

                // init the rest
                p.init_from_smooth_fst(rs);
            }
        }
    };
    fl eval_fast(sz type_pair_index, fl r2) const{
        assert(r2 <= m_max_cutoff_sqr);
        return m_data(type_pair_index).eval_fast(r2);
    };
    const precalculate_element& element(sz type_pair_index) const { return m_data(type_pair_index); }
    pr eval_deriv(sz type_pair_index, fl r2) const{
        assert(r2 <= m_max_cutoff_sqr);
        return m_data(type_pair_index).eval_deriv(r2);
    };
    sz index_permissive(sz t1, sz t2) const { return m_data.index_permissive(t1, t2); }
    fl cutoff_sqr() const { return m_cutoff_sqr; }
    fl max_cutoff_sqr() const { return m_max_cutoff_sqr; }
    sz table_size() const { return m_n; }
    fl factor() const { return m_factor; }
    void widen(fl left, fl right){
        flv rs = calculate_rs();
        VINA_FOR(t1, m_data.dim())
        VINA_RANGE(t2, t1, m_data.dim())
        if (!m_data(t1, t2).smooth.empty())
            m_data(t1, t2).widen(rs, left, right);
    };
private:
    flv calculate_rs() const{
        flv tmp(m_n, 0);
        VINA_FOR(i, m_n)
            tmp[i] = std::sqrt(i / m_factor);
        return tmp;
    };

    fl m_cutoff_sqr;
    fl m_max_cutoff_sqr;
    sz m_n;
    fl m_factor;

    triangular_matrix<precalculate_element> m_data;
};

struct precalculate_byatom
{
    friend struct gpu_export; // vinaverse: GPU data export (gpu_export.h)
public:
    precalculate_byatom() { }
    // Vina-ACO: for XS-typed scoring functions (vina, vinardo) the pair energy depends only on the
    // two XS types, so tables are built per distinct type pair (instead of per atom pair) and
    // atoms are mapped to their table row. For AD4 (charges) every atom keeps its own row.
    precalculate_byatom(const ScoringFunction &sf, const model &model, fl v=max_fl, fl factor=32){
        // sf should not be discontinuous, even near cutoff, for the sake of the derivatives
        m_factor = factor;
        m_cutoff_sqr = sqr(sf.get_cutoff());
        m_max_cutoff_sqr = sqr(sf.get_max_cutoff());
        m_n = sz(m_factor * m_max_cutoff_sqr) + 3; // sz(factor * r^2) + 1 <= sz(factor * cutoff_sqr) + 2 <= n-1 < n  // see assert below
        // std::cout << "-- DEBUG -- sf.cutoff^2 in precalculate = " << m_cutoff_sqr << "\n";
        sz n_atoms = model.num_atoms();
        atomv atoms = model.get_atoms();

        // representative atom of each table row
        atomv rows;
        m_row.resize(n_atoms);
        if (sf.get_atom_typing() == atom_type::XS) {
            std::vector<sz> row_of_type;
            VINA_FOR(i, n_atoms) {
                const sz t = atoms[i].xs;
                if (t >= row_of_type.size()) row_of_type.resize(t + 1, sz(-1));
                if (row_of_type[t] == sz(-1)) {
                    row_of_type[t] = rows.size();
                    rows.push_back(atoms[i]);
                }
                m_row[i] = row_of_type[t];
            }
        } else {
            rows = atoms;
            VINA_FOR(i, n_atoms) m_row[i] = i;
        }

        m_data = triangular_matrix<precalculate_element>(rows.size(), precalculate_element(m_n, m_factor));

        VINA_CHECK(m_factor > epsilon_fl);
        VINA_CHECK(sz(m_max_cutoff_sqr * m_factor) + 1 < m_n); // cutoff_sqr * factor is the largest float we may end up converting into sz, then 1 can be added to the result
        VINA_CHECK(m_max_cutoff_sqr * m_factor + 1 < m_n);

        flv rs = calculate_rs();

        VINA_FOR(i, m_data.dim())
        {
            VINA_RANGE(j, i, m_data.dim())
            {
                precalculate_element &p = m_data(i, j);
                // init smooth[].first
                VINA_FOR_IN(k, p.smooth)
                {
                    p.smooth[k].first = (std::min)(v, sf.eval(rows[i], rows[j], rs[k]));
                }

                // init the rest
                p.init_from_smooth_fst(rs);
            }
        }

        // vinaverse: dkoes_scoring's desolvation (charge-dependent, potentials.h) exactly per atom pair, so the tables
        // stay per XS type; per-atom S = w (s + k|q|) and V, zero for atoms it skips
        m_desolv = sf.dkoes_desolvation_weight() != 0;
        if (m_desolv) {
            m_desolv_s.assign(n_atoms, 0);
            m_desolv_v.assign(n_atoms, 0);
            VINA_FOR(i, n_atoms)
                if (dkoes_desolvation_atom(atoms[i])) {
                    m_desolv_s[i] = sf.dkoes_desolvation_weight() * dkoes_solvation(atoms[i]);
                    m_desolv_v[i] = dkoes_volume(atoms[i]);
                }
        }
    };
    fl eval_fast(sz i, sz j, fl r2) const{
        assert(r2 <= m_max_cutoff_sqr);
        fl e = m_data(m_data.index_permissive(m_row[i], m_row[j])).eval_fast(r2);
        if (m_desolv && r2 < m_cutoff_sqr) e += desolv(i, j) * dkoes_gauss(r2);
        return e;
    };
    pr eval_deriv(sz i, sz j, fl r2) const{
        assert(r2 <= m_max_cutoff_sqr);
        pr e = m_data(m_data.index_permissive(m_row[i], m_row[j])).eval_deriv(r2);
        if (m_desolv && r2 < m_cutoff_sqr) {
            const fl d = desolv(i, j) * dkoes_gauss(r2);
            e.first += d;
            e.second -= d / (2 * sqr(dkoes_desolvation_sigma)); // (dE/dr) / r
        }
        return e;
    };
    sz index_permissive(sz t1, sz t2) const { return m_data.index_permissive(t1, t2); }
    fl cutoff_sqr() const { return m_cutoff_sqr; }
    fl max_cutoff_sqr() const { return m_max_cutoff_sqr; }
    sz get_factor() const { return m_factor; }
    void widen(fl left, fl right){
        flv rs = calculate_rs();
        VINA_FOR(t1, m_data.dim())
        VINA_RANGE(t2, t1, m_data.dim())
        if (!m_data(t1, t2).smooth.empty())
            m_data(t1, t2).widen(rs, left, right);
    };
private:
    flv calculate_rs() const{
        flv tmp(m_n, 0);
        VINA_FOR(i, m_n)
            tmp[i] = std::sqrt(i / m_factor);
        return tmp;
    };

    fl m_cutoff_sqr;
    fl m_max_cutoff_sqr;
    sz m_n;
    fl m_factor;

    szv m_row; // atom index -> table row
    triangular_matrix<precalculate_element> m_data;
    bool m_desolv = false; // vinaverse: dkoes_scoring
    flv m_desolv_s, m_desolv_v;
    fl desolv(sz i, sz j) const { return m_desolv_s[i] * m_desolv_v[j] + m_desolv_s[j] * m_desolv_v[i]; }
};

#endif
