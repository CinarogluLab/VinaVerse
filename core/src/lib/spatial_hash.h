#ifndef VINA_SPATIAL_HASH_H
#define VINA_SPATIAL_HASH_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "common.h"

// Lightweight 3D spatial hash for fixed receptor partner lists.
// Querying a point returns indices of all points within +/-1 cell (guaranteed superset of cutoff),
// sorted in ascending original index order to preserve exact floating-point summation order.
struct spatial_hash {
	fl inv_cell = 0.125;
	std::unordered_map<std::int64_t, szv> buckets;

	static inline std::int64_t pack_key(int ix, int iy, int iz) {
		const std::int64_t bias = 1LL << 20;
		return ((std::int64_t(ix) + bias) << 42) | ((std::int64_t(iy) + bias) << 21) | (std::int64_t(iz) + bias);
	}

	void clear(fl cell_size = 8.0) {
		inv_cell = cell_size > 0 ? fl(1.0) / cell_size : fl(0.125);
		buckets.clear();
	}

	void insert(const vec& p, sz idx) {
		const int ix = int(std::floor(p[0] * inv_cell));
		const int iy = int(std::floor(p[1] * inv_cell));
		const int iz = int(std::floor(p[2] * inv_cell));
		buckets[pack_key(ix, iy, iz)].push_back(idx);
	}

	void query(const vec& p, szv& out) const {
		out.clear();
		if (buckets.empty()) return;
		const int ix = int(std::floor(p[0] * inv_cell));
		const int iy = int(std::floor(p[1] * inv_cell));
		const int iz = int(std::floor(p[2] * inv_cell));
		for (int dx = -1; dx <= 1; ++dx)
			for (int dy = -1; dy <= 1; ++dy)
				for (int dz = -1; dz <= 1; ++dz) {
					auto it = buckets.find(pack_key(ix + dx, iy + dy, iz + dz));
					if (it != buckets.end())
						out.insert(out.end(), it->second.begin(), it->second.end());
				}
		std::sort(out.begin(), out.end());
	}
};

#endif
