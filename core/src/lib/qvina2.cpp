/*

   QuickVina 2 search history — see qvina2.h. Line-for-line port of QV2's visited.cpp; quirks kept on purpose
   (parity with the qvina oracle) are marked "QV2:".

*/

#include <cstdio>

#include "qvina2.h"
#include "quaternion.h"

namespace {

// QV2 conf::getV / change::getV order: per ligand position, orientation (angle vector), torsions; then flex
void flatten(const conf& c, std::vector<double>& out) {
	VINA_FOR_IN(i, c.ligands) {
		const ligand_conf& l = c.ligands[i];
		VINA_FOR(k, 3) out.push_back(l.rigid.position[k]);
		const vec o = quaternion_to_angle(l.rigid.orientation);
		VINA_FOR(k, 3) out.push_back(o[k]);
		VINA_FOR_IN(k, l.torsions) out.push_back(l.torsions[k]);
	}
	VINA_FOR_IN(i, c.flex)
		VINA_FOR_IN(k, c.flex[i].torsions) out.push_back(c.flex[i].torsions[k]);
}

void flatten(const change& g, std::vector<double>& out) {
	VINA_FOR_IN(i, g.ligands) {
		const ligand_change& l = g.ligands[i];
		VINA_FOR(k, 3) out.push_back(l.rigid.position[k]);
		VINA_FOR(k, 3) out.push_back(l.rigid.orientation[k]);
		VINA_FOR_IN(k, l.torsions) out.push_back(l.torsions[k]);
	}
	VINA_FOR_IN(i, g.flex)
		VINA_FOR_IN(k, g.flex[i].torsions) out.push_back(g.flex[i].torsions[k]);
}

// QV2: `ONE << i` on a 64-bit long long; past 63 degrees of freedom that is undefined, and x86 shifts by i mod 64
inline unsigned long long bit(sz i) { return 1ULL << (i & 63); }

} // namespace

qv_point::qv_point(const conf& c, double f_, const change& g) : f(f_), d_zero(0), d_positive(0) {
	flatten(c, x);
	std::vector<double> d;
	flatten(g, d);
	VINA_FOR_IN(i, d) {
		if (d[i] == 0) d_zero |= bit(i);
		else if (d[i] > 0) d_positive |= bit(i);
	}
}

double qv_point::dist2(const std::vector<double>& now) const {
	double out = 0;
	VINA_FOR_IN(i, x) {
		const double d = x[i] - now[i];
		out += d * d;
	}
	return out;
}

double qv_point::dist2_3D(const std::vector<double>& now) const {
	double out = 0;
	VINA_FOR(i, 3) {
		const double d = x[i] - now[i];
		out += d * d;
	}
	return out;
}

bool qv_point::check(const std::vector<double>& now_x, double now_f, const std::vector<double>& now_d) const {
	const bool newYBigger = (now_f - f) > 0;
	VINA_FOR_IN(i, now_d) {
		const unsigned long long b = bit(i);
		if ((d_zero & b) || !(now_d[i]))
			continue; // either derivative is zero
		const bool nowPositive = now_d[i] > 0;
		const bool dPositive = (d_positive & b) != 0;
		if (nowPositive ^ dPositive)
			continue; // derivatives have different signs
		const bool newXBigger = (now_x[i] - x[i]) > 0;
		if (nowPositive ^ newXBigger ^ newYBigger)
			return false;
	}
	return true;
}

int qvina2_history::interesting(const conf& c, double f, const change& g, int excluded) const {
	const int len = int(list.size());
	if (len == 0 || !full)
		return -1;
	std::vector<double> conf_v, change_v;
	flatten(c, conf_v);
	flatten(g, change_v);
	std::vector<double> dist(len);
	std::vector<bool> notPicked(len, true);
	for (int i = 0; i < len; i++)
		dist[i] = list[i].dist2(conf_v);
	int pick = 0; // QV2: kept across rounds, so a round that finds nothing re-checks the previous pick
	const int maxCheck = max_check() - excluded; // QVina-W: minus the octree's checks (QV2: excluded = 0)
	int i = 0;
	for (; i < maxCheck; i++) {
		double min = 1e10;
		for (int j = 0; j < len; j++)
			if (notPicked[j] && dist[j] < min) {
				pick = j;
				min = dist[j];
			}
		notPicked[pick] = false;
		if (list[pick].check(conf_v, f, change_v))
			return -1;
	}
	return i;
}

void qvina2_history::add(const conf& c, double f, const change& g) {
	const point e(c, f, g);
	if (list.empty())
		n_variable = int(e.x.size());
	else if (int(e.x.size()) != n_variable) {
		std::printf("local search designing variables not the same"); // QV2 message, point not stored
		return;
	}
	if (!full) {
		list.push_back(e);
		if (int(list.size()) >= max_size()) {
			full = true;
			p = 0;
		}
	} else {
		list[p] = e;
		p = (p + 1) % max_size();
	}
}

bool qvina2_history::start(const conf& x, fl f, const change& g) {
	if (shared) { // QVina-W bfgs.h: skip only if neither history finds a consistent point
		const int ret = shared->interesting(x, f, g);
		if (ret >= 0 && interesting(x, f, g, ret) >= 0)
			return false;
	} else if (interesting(x, f, g, 0) >= 0)
		return false;
	add(x, f, g);
	return true;
}

// QuickVina-W visited.{h,cpp} Octree. Geometry in float (QVina-W Vec3), distances in double.
namespace {
const float CUTOFF = 5.0f;
const sz MAX_FRUITS = 8;
const float MINIMUM_HALFDIMENSION = 0.1f;
} // namespace

struct qvinaw_octree::node {
	float origin[3], half[3];
	std::unique_ptr<node> children[8];
	bool internal = false;
	bool terminal = false; // smallest size: no more division
	std::vector<qv_point> data;
	node(const float* o, const float* h) { VINA_FOR(k, 3) { origin[k] = o[k]; half[k] = h[k]; } }

	int octant(const std::vector<double>& p) const {
		int oct = 0;
		if (p[0] >= origin[0]) oct |= 1;
		if (p[1] >= origin[1]) oct |= 2;
		if (p[2] >= origin[2]) oct |= 4;
		return oct;
	}
	void insert(const qv_point& point) {
		if (internal) {
			children[octant(point.x)]->insert(point);
			return;
		}
		if (terminal || data.size() < MAX_FRUITS) {
			data.push_back(point);
			return;
		}
		float new_half[3];
		VINA_FOR(k, 3) new_half[k] = half[k] / 2.0f;
		// QVina-W Vec3::operator<: smaller in all three dimensions
		const bool child_terminal = new_half[0] < MINIMUM_HALFDIMENSION && new_half[1] < MINIMUM_HALFDIMENSION
		                            && new_half[2] < MINIMUM_HALFDIMENSION;
		VINA_FOR(i, 8) {
			float o[3];
			VINA_FOR(k, 3) o[k] = (i & (1 << k)) ? origin[k] + new_half[k] : origin[k] - new_half[k];
			children[i].reset(new node(o, new_half));
			children[i]->terminal = child_terminal;
		}
		VINA_FOR_IN(i, data)
			children[octant(data[i].x)]->insert(data[i]);
		children[octant(point.x)]->insert(point);
		std::vector<qv_point>().swap(data); // release leaf storage once split; never read again
		internal = true;
	}
	void within(float cutoff2, const std::vector<double>& p, const float* bmin, const float* bmax,
	            std::vector<const qv_point*>& results, std::vector<double>& distances) const {
		if (internal) {
			VINA_FOR(i, 8) {
				const node& c = *children[i];
				float cmax[3], cmin[3];
				VINA_FOR(k, 3) { cmax[k] = c.origin[k] + c.half[k]; cmin[k] = c.origin[k] - c.half[k]; }
				if (cmax[0] < bmin[0] || cmax[1] < bmin[1] || cmax[2] < bmin[2]) continue;
				if (cmin[0] > bmax[0] || cmin[1] > bmax[1] || cmin[2] > bmax[2]) continue;
				c.within(cutoff2, p, bmin, bmax, results, distances);
			}
			return;
		}
		double d2 = 0;
		VINA_FOR(k, 3) { const double t = p[k] - origin[k]; d2 += t * t; }
		const bool whole = terminal && d2 < cutoff2 / 4; // QVina-W: a terminal leaf near the point is taken whole
		VINA_FOR_IN(i, data)
			if (whole || data[i].dist2_3D(p) <= cutoff2) {
				results.push_back(&data[i]);
				distances.push_back(data[i].dist2(p));
			}
	}
};

qvinaw_octree::qvinaw_octree(const vec& center, const vec& size) {
	const float o[3] = {float(center[0]), float(center[1]), float(center[2])};
	const float h[3] = {float(size[0]), float(size[1]), float(size[2])};
	root.reset(new node(o, h));
}

qvinaw_octree::~qvinaw_octree() {}

void qvinaw_octree::add(const conf& x, double f, const change& g) {
	const qv_point e(x, f, g);
	std::lock_guard<std::mutex> l(lock);
	root->insert(e);
}

int qvinaw_octree::interesting(const conf& x, double f, const change& g) {
	std::vector<double> conf_v, change_v;
	flatten(x, conf_v);
	flatten(g, change_v);
	float bmin[3], bmax[3];
	VINA_FOR(k, 3) { bmin[k] = float(conf_v[k] - CUTOFF); bmax[k] = float(conf_v[k] + CUTOFF); }
	std::lock_guard<std::mutex> l(lock);
	std::vector<const qv_point*> nearby;
	std::vector<double> distances;
	root->within(CUTOFF * CUTOFF, conf_v, bmin, bmax, nearby, distances);
	const int len = int(nearby.size());
	std::vector<bool> notYetChecked(len, true);
	const int grandMaxCheck = int(conf_v.size()); // QVina-W: 1N
	const int maxCheck = len <= grandMaxCheck ? len : grandMaxCheck;
	int i = 0, pick = 0;
	for (; i < maxCheck; i++) {
		double min = 1e10;
		for (int j = 0; j < len; j++)
			if (notYetChecked[j] && distances[j] <= min) { // QVina-W: <= here, < in the chain history
				pick = j;
				min = distances[j];
			}
		notYetChecked[pick] = false;
		if (nearby[pick]->check(conf_v, f, change_v))
			return -1;
	}
	return i;
}
