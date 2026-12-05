// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "pocket_search.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "classification.hpp"

namespace denoiser {

namespace {

const int kSeedRadius = 3;    // cube of 7^3 for the seeds
const int kExtentRadius = 1;  // cube of 3^3 for the extent
const int kRing = 8;          // slices kept in each ring buffer (7 needed)
const double kPi = 3.14159265358979323846;

/// Box sums of radius r within one slice, clipped at the slice border.
void boxSum2D(const std::vector<float>& in, int w, int h, int r, std::vector<double>& tmp,
              std::vector<double>& out) {
    tmp.resize(in.size());
    out.resize(in.size());
#pragma omp parallel for schedule(static)
    for (int y = 0; y < h; ++y) {
        const float* row = &in[static_cast<std::size_t>(y) * w];
        double* t = &tmp[static_cast<std::size_t>(y) * w];
        double s = 0.0;
        for (int x = 0; x <= std::min(r, w - 1); ++x) {
            s += row[x];
        }
        for (int x = 0; x < w; ++x) {
            t[x] = s;
            if (x + r + 1 < w) {
                s += row[x + r + 1];
            }
            if (x - r >= 0) {
                s -= row[x - r];
            }
        }
    }
#pragma omp parallel for schedule(static)
    for (int y = 0; y < h; ++y) {
        double* o = &out[static_cast<std::size_t>(y) * w];
        std::fill(o, o + w, 0.0);
        for (int yy = std::max(0, y - r); yy <= std::min(h - 1, y + r); ++yy) {
            const double* t = &tmp[static_cast<std::size_t>(yy) * w];
            for (int x = 0; x < w; ++x) {
                o[x] += t[x];
            }
        }
    }
}

/// Dilation of a mask by a square of radius r within one slice.
void dilate2D(const std::vector<std::uint8_t>& in, int w, int h, int r, std::vector<std::uint8_t>& tmp,
              std::vector<std::uint8_t>& out) {
    tmp.assign(in.size(), 0);
    out.assign(in.size(), 0);
#pragma omp parallel for schedule(static)
    for (int y = 0; y < h; ++y) {
        const std::size_t row = static_cast<std::size_t>(y) * w;
        for (int x = 0; x < w; ++x) {
            if (in[row + x]) {
                for (int k = std::max(0, x - r); k <= std::min(w - 1, x + r); ++k) {
                    tmp[row + k] = 1;
                }
            }
        }
    }
#pragma omp parallel for schedule(static)
    for (int y = 0; y < h; ++y) {
        std::uint8_t* o = &out[static_cast<std::size_t>(y) * w];
        for (int yy = std::max(0, y - r); yy <= std::min(h - 1, y + r); ++yy) {
            const std::uint8_t* t = &tmp[static_cast<std::size_t>(yy) * w];
            for (int x = 0; x < w; ++x) {
                o[x] |= t[x];
            }
        }
    }
}

/// Statistics of a provisional label of the connected-component pass.
struct Stats {
    std::int64_t voxels = 0;
    std::int64_t seeds = 0;
    double sum[3] = {0, 0, 0};
    int low[3] = {1 << 30, 1 << 30, 1 << 30};
    int high[3] = {-1, -1, -1};
    double sum_value = 0.0;
    double sum_epoxy = 0.0;
    double sum_air = 0.0;
    double significance = 0.0;
    bool near_border = false;

    void add(const Stats& o) {
        voxels += o.voxels;
        seeds += o.seeds;
        for (int k = 0; k < 3; ++k) {
            sum[k] += o.sum[k];
            low[k] = std::min(low[k], o.low[k]);
            high[k] = std::max(high[k], o.high[k]);
        }
        sum_value += o.sum_value;
        sum_epoxy += o.sum_epoxy;
        sum_air += o.sum_air;
        significance = std::max(significance, o.significance);
        near_border = near_border || o.near_border;
    }
};

int findRoot(std::vector<int>& parent, int a) {
    while (parent[a] != a) {
        parent[a] = parent[parent[a]];
        a = parent[a];
    }
    return a;
}

void unite(std::vector<int>& parent, int a, int b) {
    a = findRoot(parent, a);
    b = findRoot(parent, b);
    if (a != b) {
        parent[std::max(a, b)] = std::min(a, b);
    }
}

}  // namespace

double equivalentDiameter(std::int64_t voxels) {
    return std::cbrt(6.0 * static_cast<double>(voxels) / kPi);
}

PocketSearch findPockets(const ScanInfo& raw, const AnalysisRegion& region, const std::vector<LevelCell>& cells,
                         const PocketSettings& settings) {
    checkAnalysisRegion(region);
    const VolumeSize& size = raw.size;
    if (region.last_slice >= size.depth) {
        throw std::invalid_argument("the analysis region's slices do not fit the scan");
    }
    if (!(settings.seed_sigmas > 0.0) || !(settings.seed_noise_factor > 0.0)) {
        throw std::invalid_argument("a pocket search setting is out of range");
    }
    const LocalLevels levels(cells);
    const int w = size.width;
    const int h = size.height;
    const int d = size.depth;
    const std::size_t n = static_cast<std::size_t>(w) * h;
    const int first = region.first_slice;
    const int last = region.last_slice;
    const double cube7 = std::pow(2 * kSeedRadius + 1, 3);
    const double cube3 = std::pow(2 * kExtentRadius + 1, 3);
    const double border_margin = kSeedRadius * std::sqrt(3.0);
    const double rod_limit = region.rod_radius - region.surface_band - border_margin;
    const double bore_limit = region.bore_exclusion_radius + border_margin;

    // Ring buffers, slot = z % kRing; slot_z tells which slice a slot holds.
    std::vector<std::vector<float>> raw_ring(kRing);
    std::vector<std::vector<double>> sum7(kRing), sum3(kRing);
    std::vector<int> read_z(kRing, -1);
    std::vector<std::vector<std::uint8_t>> seed(kRing, std::vector<std::uint8_t>(n, 0));
    std::vector<std::vector<std::uint8_t>> low(kRing, std::vector<std::uint8_t>(n, 0));
    std::vector<std::vector<std::uint8_t>> grown(kRing);
    std::vector<std::vector<float>> significance(kRing, std::vector<float>(n, 0.0f));
    std::vector<int> mask_z(kRing, -1);
    std::vector<double> tmp;
    std::vector<std::uint8_t> tmp_mask;

    std::vector<int> label_prev(n, -1), label_cur(n, -1);
    int prev_z = -1;
    std::vector<int> parent;
    std::vector<Stats> stats;
    std::vector<std::array<int, 4>> kept;  // x, y, z, provisional label (keep_voxels_min > 0)

    PocketSearch result;
    for (int t = first - kSeedRadius; t <= last + 2 * kSeedRadius; ++t) {
        // Stage A: read slice t and its box sums.
        if (t >= 0 && t < d && t <= last + kSeedRadius) {
            const int slot = t % kRing;
            raw_ring[slot] = readRegion(raw, Region{0, 0, t, w, h, 1});
            boxSum2D(raw_ring[slot], w, h, kSeedRadius, tmp, sum7[slot]);
            boxSum2D(raw_ring[slot], w, h, kExtentRadius, tmp, sum3[slot]);
            read_z[slot] = t;
        }

        // Stage B: seeds and low voxels of slice zc.
        const int zc = t - kSeedRadius;
        if (zc >= first && zc <= last) {
            const int slot = zc % kRing;
            std::fill(seed[slot].begin(), seed[slot].end(), 0);
            std::fill(low[slot].begin(), low[slot].end(), 0);
            mask_z[slot] = zc;
            const bool z7 = zc - kSeedRadius >= 0 && zc + kSeedRadius < d;
            const bool z3 = zc - kExtentRadius >= 0 && zc + kExtentRadius < d;
            const std::vector<Span> spans = analysisRegionSpans(region, size, zc);
            const std::vector<Levels> slice_levels = levels.sliceAt(zc);
            const double rx = region.rod.x0 + region.rod.dx * zc;
            const double ry = region.rod.y0 + region.rod.dy * zc;
            std::int64_t voxels = 0, seeds = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : voxels, seeds)
            for (std::size_t k = 0; k < spans.size(); ++k) {
                const Span& sp = spans[k];
                const int y = sp.y;
                for (int x = sp.x_begin; x < sp.x_end; ++x) {
                    ++voxels;
                    const std::size_t i = static_cast<std::size_t>(y) * w + x;
                    const Levels l =
                        levels.atPlace(slice_levels, std::hypot(x - rx, y - ry), angleAround(x - rx, y - ry));
                    if (z3 && x >= kExtentRadius && x < w - kExtentRadius && y >= kExtentRadius &&
                        y < h - kExtentRadius) {
                        double s = 0.0;
                        for (int dz = -kExtentRadius; dz <= kExtentRadius; ++dz) {
                            s += sum3[(zc + dz) % kRing][i];
                        }
                        low[slot][i] = s / cube3 < 0.5 * (l.air + l.epoxy);
                    }
                    if (z7 && x >= kSeedRadius && x < w - kSeedRadius && y >= kSeedRadius &&
                        y < h - kSeedRadius) {
                        double s = 0.0;
                        for (int dz = -kSeedRadius; dz <= kSeedRadius; ++dz) {
                            s += sum7[(zc + dz) % kRing][i];
                        }
                        const double sigma = settings.seed_noise_factor * l.noise;
                        const double z_score = (l.epoxy - s / cube7) / sigma;
                        if (sigma > 0.0 && z_score >= settings.seed_sigmas) {
                            seed[slot][i] = 1;
                            significance[slot][i] = static_cast<float>(z_score);
                            ++seeds;
                        }
                    }
                }
            }
            result.region_voxels += voxels;
            result.seed_voxels += seeds;
            dilate2D(seed[slot], w, h, kSeedRadius, tmp_mask, grown[slot]);
        }

        // Stage C: pocket voxels of slice zp, joined to those of slice zp - 1.
        const int zp = t - 2 * kSeedRadius;
        if (zp < first || zp > last) {
            continue;
        }
        const int slot = zp % kRing;
        std::vector<const std::uint8_t*> near;
        for (int dz = -kSeedRadius; dz <= kSeedRadius; ++dz) {
            const int z = zp + dz;
            if (z >= first && z <= last && mask_z[z % kRing] == z) {
                near.push_back(grown[z % kRing].data());
            }
        }
        const std::vector<Span> spans = analysisRegionSpans(region, size, zp);
        const std::vector<Levels> slice_levels = levels.sliceAt(zp);
        const double rx = region.rod.x0 + region.rod.dx * zp;
        const double ry = region.rod.y0 + region.rod.dy * zp;
        const double bx = region.bore.x0 + region.bore.dx * zp;
        const double by = region.bore.y0 + region.bore.dy * zp;
        const bool z_border = zp - first < kSeedRadius || last - zp < kSeedRadius;
        const bool prev_ok = prev_z == zp - 1;
        const std::vector<float>& values = raw_ring[slot];
        std::fill(label_cur.begin(), label_cur.end(), -1);
        for (const Span& sp : spans) {
            const int y = sp.y;
            for (int x = sp.x_begin; x < sp.x_end; ++x) {
                const std::size_t i = static_cast<std::size_t>(y) * w + x;
                bool in_grown = false;
                for (const std::uint8_t* g : near) {
                    if (g[i]) {
                        in_grown = true;
                        break;
                    }
                }
                const bool is_seed = seed[slot][i] != 0;
                if (!in_grown || !(is_seed || low[slot][i])) {
                    continue;
                }
                // Neighbours already labelled: this slice before (x, y), the previous slice.
                int label = -1;
                const auto join = [&](int other) {
                    if (other < 0) {
                        return;
                    }
                    if (label < 0) {
                        label = findRoot(parent, other);
                    } else {
                        unite(parent, label, other);
                        label = findRoot(parent, label);
                    }
                };
                if (x > 0) {
                    join(label_cur[i - 1]);
                }
                if (y > 0) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        if (x + dx >= 0 && x + dx < w) {
                            join(label_cur[i - w + dx]);
                        }
                    }
                }
                if (prev_ok) {
                    for (int dy = -1; dy <= 1; ++dy) {
                        for (int dx = -1; dx <= 1; ++dx) {
                            const int xx = x + dx, yy = y + dy;
                            if (xx >= 0 && xx < w && yy >= 0 && yy < h) {
                                join(label_prev[static_cast<std::size_t>(yy) * w + xx]);
                            }
                        }
                    }
                }
                if (label < 0) {
                    label = static_cast<int>(parent.size());
                    parent.push_back(label);
                    stats.emplace_back();
                }
                label_cur[i] = label;
                if (settings.keep_voxels_min > 0) {
                    kept.push_back({x, y, zp, label});
                }
                Stats& s = stats[label];
                const Levels l =
                    levels.atPlace(slice_levels, std::hypot(x - rx, y - ry), angleAround(x - rx, y - ry));
                ++s.voxels;
                const int p[3] = {x, y, zp};
                for (int k = 0; k < 3; ++k) {
                    s.sum[k] += p[k];
                    s.low[k] = std::min(s.low[k], p[k]);
                    s.high[k] = std::max(s.high[k], p[k]);
                }
                s.sum_value += values[i];
                s.sum_epoxy += l.epoxy;
                s.sum_air += l.air;
                if (is_seed) {
                    ++s.seeds;
                    s.significance = std::max(s.significance, static_cast<double>(significance[slot][i]));
                    if (z_border || std::hypot(x - rx, y - ry) > rod_limit ||
                        std::hypot(x - bx, y - by) < bore_limit) {
                        s.near_border = true;
                    }
                }
            }
        }
        std::swap(label_prev, label_cur);
        prev_z = zp;
    }

    // Join the provisional labels into pockets.
    std::vector<Stats> merged(stats.size());
    std::vector<bool> is_root(stats.size(), false);
    std::vector<int> roots;  // the root label of each pocket, in the order of result.pockets before sorting
    for (std::size_t k = 0; k < stats.size(); ++k) {
        const int root = findRoot(parent, static_cast<int>(k));
        merged[root].add(stats[k]);
        is_root[root] = true;
    }
    for (std::size_t k = 0; k < merged.size(); ++k) {
        const Stats& s = merged[k];
        if (!is_root[k] || s.seeds == 0) {
            continue;
        }
        Pocket p;
        p.voxels = s.voxels;
        p.seed_voxels = s.seeds;
        for (int j = 0; j < 3; ++j) {
            p.centre[j] = s.sum[j] / s.voxels;
            p.low[j] = s.low[j];
            p.high[j] = s.high[j];
        }
        p.radius = std::hypot(p.centre[0] - (region.rod.x0 + region.rod.dx * p.centre[2]),
                              p.centre[1] - (region.rod.y0 + region.rod.dy * p.centre[2]));
        p.mean = s.sum_value / s.voxels;
        p.epoxy = s.sum_epoxy / s.voxels;
        p.air = s.sum_air / s.voxels;
        p.air_fraction = (p.epoxy - p.mean) / (p.epoxy - p.air);
        p.significance = s.significance;
        p.near_border = s.near_border;
        result.pockets.push_back(p);
        roots.push_back(static_cast<int>(k));
    }
    std::vector<std::size_t> order(result.pockets.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        const Pocket& pa = result.pockets[a];
        const Pocket& pb = result.pockets[b];
        if (pa.voxels != pb.voxels) {
            return pa.voxels > pb.voxels;
        }
        return pa.centre[2] < pb.centre[2];
    });
    std::vector<Pocket> sorted;
    std::vector<int> pocket_of(stats.size(), -1);  // root label -> index in the sorted list, if its voxels are kept
    for (std::size_t r = 0; r < order.size(); ++r) {
        sorted.push_back(result.pockets[order[r]]);
        if (settings.keep_voxels_min > 0 && sorted.back().voxels >= settings.keep_voxels_min) {
            pocket_of[roots[order[r]]] = static_cast<int>(r);
            sorted.back().voxel_list.reserve(static_cast<std::size_t>(sorted.back().voxels));
        }
    }
    result.pockets = std::move(sorted);
    for (const std::array<int, 4>& v : kept) {
        const int r = pocket_of[findRoot(parent, v[3])];
        if (r >= 0) {
            result.pockets[r].voxel_list.push_back({v[0], v[1], v[2]});
        }
    }
    return result;
}

std::string pocketsCsv(const PocketSearch& search, double voxel_um) {
    std::ostringstream out;
    out << "id,x,y,z,radius,x_min,x_max,y_min,y_max,z_min,z_max,extent_x,extent_y,extent_z,voxels,"
           "volume_um3,diameter_um,seed_voxels,mean,epoxy,air,air_fraction,significance,near_border\n";
    int id = 1;
    for (const Pocket& p : search.pockets) {
        out << id++ << std::fixed << std::setprecision(1) << "," << p.centre[0] << "," << p.centre[1] << ","
            << p.centre[2] << "," << p.radius;
        for (int k = 0; k < 3; ++k) {
            out << "," << p.low[k] << "," << p.high[k];
        }
        for (int k = 0; k < 3; ++k) {
            out << "," << p.high[k] - p.low[k] + 1;
        }
        out << "," << p.voxels << ",";
        if (voxel_um > 0.0) {
            out << std::setprecision(0) << p.voxels * voxel_um * voxel_um * voxel_um << ","
                << std::setprecision(1) << equivalentDiameter(p.voxels) * voxel_um;
        } else {
            out << ",";
        }
        out << "," << p.seed_voxels << "," << std::setprecision(0) << p.mean << "," << p.epoxy << "," << p.air
            << "," << std::setprecision(3) << p.air_fraction << "," << std::setprecision(2) << p.significance
            << "," << (p.near_border ? 1 : 0) << "\n";
    }
    return out.str();
}

std::string pocketVoxelsCsv(const PocketSearch& search) {
    std::ostringstream out;
    out << "id,x,y,z\n";
    for (std::size_t k = 0; k < search.pockets.size(); ++k) {
        for (const std::array<int, 3>& v : search.pockets[k].voxel_list) {
            out << k + 1 << "," << v[0] << "," << v[1] << "," << v[2] << "\n";
        }
    }
    return out.str();
}

std::string pocketSummaryCsv(const PocketSearch& search, const PocketSettings& settings, double voxel_um) {
    std::ostringstream out;
    out << "volume_limit_voxels,diameter_limit_um,pockets,near_border,voxels,volume_mm3,share_ppm\n";
    std::vector<std::int64_t> limits = settings.volume_limits;
    limits.insert(limits.begin(), 1);
    for (const std::int64_t limit : limits) {
        std::int64_t count = 0, border = 0, voxels = 0;
        for (const Pocket& p : search.pockets) {
            if (p.voxels >= limit) {
                ++count;
                voxels += p.voxels;
                border += p.near_border ? 1 : 0;
            }
        }
        out << limit << "," << std::fixed << std::setprecision(1);
        if (voxel_um > 0.0) {
            out << equivalentDiameter(limit) * voxel_um;
        }
        out << "," << count << "," << border << "," << voxels << "," << std::setprecision(6);
        if (voxel_um > 0.0) {
            out << voxels * std::pow(voxel_um * 1e-3, 3);
        }
        out << "," << std::setprecision(3)
            << (search.region_voxels > 0 ? 1e6 * static_cast<double>(voxels) / search.region_voxels : 0.0)
            << "\n";
    }
    return out.str();
}

}  // namespace denoiser
