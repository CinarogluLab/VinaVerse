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
#include <iostream>
#include <sstream>

#include "monte_carlo.h"
#include "coords.h"
#include "mutate.h"
#include "quasi_newton.h"
#include "qvina2.h"

output_type monte_carlo::operator()(model& m, const precalculate_byatom& p, const igrid& ig, const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	output_container tmp;
	this->operator()(m, tmp, p, ig, corner1, corner2, increment_me, generator); // call the version that produces the whole container
	VINA_CHECK(!tmp.empty());
	return tmp.front();
}

bool metropolis_accept(fl old_f, fl new_f, fl temperature, rng& generator) {
	if(new_f < old_f) return true;
	const fl acceptance_probability = std::exp((old_f - new_f) / temperature);
	return random_fl(0, 1, generator) < acceptance_probability;
}

// out is sorted
void monte_carlo::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig, const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
    int evalcount = 0;
	vec authentic_v(1000, 1000, 1000); // FIXME? this is here to avoid max_fl/max_fl
	conf_size s = m.get_size();
	change g(s);
	output_type tmp(s, 0);
	tmp.c.randomize(corner1, corner2, generator);
	fl best_e = max_fl;
	quasi_newton quasi_newton_par;
    quasi_newton_par.max_steps = local_steps;
	qvina2_history history; // QuickVina 2: one history per chain, shared by both local searches below
	bfgs_observer<conf, change>* obs = use_qvina2 ? &history : NULL;
	history.shared = octree;
	// VV_QV_STATS (validation, qvina2.h): per chain, steps, accepted steps, and per local search kind
	// (the step's, the refinement): calls, skipped, evaluations, recorded iterates (an iterate whose gradient ends the
	// search is not recorded), searches with all local_steps iterates recorded
	static const bool qv_stats = std::getenv("VV_QV_STATS") != NULL;
	long long qs[12] = {0};
	const auto qv_stat = [&](int k, int ev0, int pos0) {
		long long* c = qs + 2 + 5 * k;
		const int ev = evalcount - ev0;
		int adds = history.write_pos() - pos0;
		VINA_CHECK(int(local_steps) + 1 < history.capacity()); // the position wraps at most once per search
		if (adds < 0) adds += history.capacity();
		++c[0]; c[2] += ev;
		if (ev == 1) ++c[1]; // a search that runs evaluates at least twice (local_steps > 0)
		else { c[3] += adds - 1; c[4] += adds - 1 == int(local_steps); }
	};
	VINA_CHECK(!(qv_stats && use_qvina2) || local_steps > 0);
	std::vector<long long> lsh(qv_stats && use_qvina2 ? int(qvina2_history::QV_LSH_N) : 0, 0);
	if(!lsh.empty()) history.lsh = lsh.data();
	VINA_U_FOR(step, global_steps) {
		if(increment_me)
			++(*increment_me);
		if((max_evals > 0) & (evalcount > max_evals))
			break;
		output_type candidate = tmp;
		mutate_conf(candidate.c, m, mutation_amplitude, generator);
		history.refine = false;
		int ev0 = evalcount, pos0 = history.write_pos();
		quasi_newton_par(m, p, ig, candidate, g, hunt_cap, evalcount, obs);
		if(qv_stats && use_qvina2) { ++qs[0]; qv_stat(0, ev0, pos0); }
		if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {
			tmp = candidate;
			if(qv_stats && use_qvina2) ++qs[1];

			// FIXME only for very promising ones
			if(tmp.e < best_e || out.size() < num_saved_mins) {
				history.refine = true; // QVina-W: only these minima go into the shared octree
				ev0 = evalcount; pos0 = history.write_pos();
				quasi_newton_par(m, p, ig, tmp, g, authentic_v, evalcount, obs);
				if(qv_stats && use_qvina2) qv_stat(1, ev0, pos0);
				tmp.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, tmp, min_rmsd, num_saved_mins); // 20 - max size
				if(tmp.e < best_e)
					best_e = tmp.e;
			}
		}
	}
	if(qv_stats && use_qvina2) { // one write per chain, so lines of parallel chains don't interleave
		std::ostringstream o;
		const char* f[12] = {"steps", "accepted", "ls_calls", "ls_skipped", "ls_evals", "ls_iters", "ls_maxed",
		                     "rf_calls", "rf_skipped", "rf_evals", "rf_iters", "rf_maxed"};
		o << "qv_stats {\"evals\": " << evalcount;
		for (int k = 0; k < 12; ++k) o << ", \"" << f[k] << "\": " << qs[k];
		o << "}\nqv_lsh [";
		for (std::size_t k = 0; k < lsh.size(); ++k) o << (k ? "," : "") << lsh[k];
		o << "]\n";
		std::cerr << o.str();
	}
	if(std::getenv("VINA_MC_DEBUG") != NULL) // realised evaluation count of one MC chain
		std::cerr << "MC chain: steps " << global_steps << " evals " << evalcount << " best " << out.front().e << "\n";
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e); // make sure the sorting worked in the correct order
}
