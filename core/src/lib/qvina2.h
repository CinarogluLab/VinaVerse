/*

   QuickVina 2 search history (--search qvina2), re-implemented against the Vina 1.2.7 API to reproduce the
   behaviour of QuickVina 2.1
   (github.com/QVina/qvina, branch qvina2 @ 0d064d4, src/lib/visited.{h,cpp} + bfgs.h hook; Alhossary et al.,
   Bioinformatics 2015, doi:10.1093/bioinformatics/btv082; Apache-2.0). Validated against the qvina oracle.

   A local search is skipped unless its start point is "interesting": once the history holds 5n points
   (n = number of degrees of freedom), the start is compared with its 4n nearest stored points by a first-order
   consistency test on the gradient signs. The start and every BFGS iterate are recorded.

   QuickVina-W (--search qvinaw; branch qvina-w @ b6adc70, src/lib/visited.{h,cpp} + bfgs.h; Hassan et al.,
   Sci Rep 2017, doi:10.1038/s41598-017-15571-7; Apache-2.0) adds a history shared by all MC chains: an octree
   over the position of every refined minimum. A start is skipped only if neither the octree (its N nearest
   points within 5 Å) nor the chain's own history (4N minus the octree's checks) finds a consistent point.
   Validated against the qvina-w oracle. Deviation: a mutex around the octree (QVina-W locks per node); with
   cpu > 1 the chains' interleaving, hence the result, is not deterministic in either.
   No upstream code copied; see README, Licensing.

*/

#ifndef VINA_QVINA2_H
#define VINA_QVINA2_H

#include <algorithm>
#include <cmath>
#include <memory>
#include <mutex>
#include <vector>

#include "bfgs.h"
#include "conf.h"

// QV2 visited.h `ele`: a stored local-search point
struct qv_point {
	std::vector<double> x;
	double f;
	unsigned long long d_zero, d_positive; // QV2 keeps gradient signs as 64-bit masks
	qv_point() : f(0), d_zero(0), d_positive(0) {}
	qv_point(const conf& c, double f_, const change& g);
	double dist2(const std::vector<double>& now) const;
	double dist2_3D(const std::vector<double>& now) const;
	bool check(const std::vector<double>& now_x, double now_f, const std::vector<double>& now_d) const;
};

// QuickVina-W visited.h `Octree` (the process-wide singleton becomes one tree per docking run)
struct qvinaw_octree {
	qvinaw_octree(const vec& center, const vec& size); // QVina-W main.cpp: origin = center, half dimension = size
	~qvinaw_octree();
	int interesting(const conf& x, double f, const change& g); // -1 = interesting, else the number of checks done
	void add(const conf& x, double f, const change& g);
	struct node;
private:
	std::unique_ptr<node> root;
	std::mutex lock;
};

struct qvina2_history : public bfgs_observer<conf, change> {
	qvinaw_octree* shared = NULL; // QuickVina-W: set by --search qvinaw
	bool refine = false;          // QuickVina-W `!global`: the refinement local search of an accepted step
	bool start(const conf& x, fl f, const change& g); // false = skip this local search
	void step(const conf& x, fl f, const change& g) { add(x, f, g); }
	void finish(const conf& x, fl f, const change& g) { if (shared && refine) shared->add(x, f, g); }
	bool test_new_gradient() const { return true; } // QV2 bfgs.h: g = g_new, then the 1e-5 test, then record
	// VV_QV_STATS (validation): the history's write position, mod max_size() once full; its change over a local search
	// is the number of points added (the start plus the iterates)
	int write_pos() const { return full ? max_size() + p : int(list.size()); }
	int capacity() const { return max_size(); }
	// VV_QV_STATS: line searches by kind (refine), step index (capped at QV_LSH_STEPS - 1) and outcome: bin k = passed at
	// trial k+1 (alpha 2^-k), bin 10 = all 10 failed (alpha 2^-10); NULL = off. Layout as GPU device.cuh qv_lsh.
	enum { QV_LSH_STEPS = 32, QV_LSH_N = 2 * QV_LSH_STEPS * 11 };
	long long* lsh = NULL;
	void line_search_done(unsigned step, fl alpha) {
		if (!lsh) return;
		const int k = -std::ilogb(alpha);
		VINA_CHECK(k >= 0 && k <= 10 && std::ldexp(1.0, -k) == alpha);
		++lsh[((refine ? 1 : 0) * QV_LSH_STEPS + std::min<int>(step, QV_LSH_STEPS - 1)) * 11 + k];
	}

private:
	typedef qv_point point;
	std::vector<point> list;
	int n_variable = 0;
	int p = 0;
	bool full = false;
	int max_check() const { return 4 * n_variable; }
	int max_size() const { return 5 * n_variable; }
	int interesting(const conf& x, double f, const change& g, int excluded) const; // -1 = interesting
	void add(const conf& x, double f, const change& g);
};

#endif
