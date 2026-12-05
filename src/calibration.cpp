// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "calibration.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace denoiser {

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

/// Value range of the histograms of grey values and of differences.
const double kValueFirst = 0.0;
const double kValueLast = 65536.0;
const double kDifferenceLimit = 20000.0;

/// Position of the top of a peak near bin `centre`: vertex of a
/// least-squares parabola through log(count) of the bins within `half` of
/// it, as a bin index (fractional). Falls back to `centre` if the fit has
/// no maximum inside the window.
double refinePeak(const std::vector<std::int64_t>& counts, int centre, int half) {
    double s[5] = {0, 0, 0, 0, 0};  // sums of x^0..x^4
    double t[3] = {0, 0, 0};        // sums of y x^0..x^2
    const int n = static_cast<int>(counts.size());
    for (int j = std::max(0, centre - half); j <= std::min(n - 1, centre + half); ++j) {
        if (counts[j] <= 0) {
            continue;
        }
        const double x = j - centre;
        const double y = std::log(static_cast<double>(counts[j]));
        double p = 1.0;
        for (int k = 0; k < 5; ++k) {
            s[k] += p;
            if (k < 3) {
                t[k] += y * p;
            }
            p *= x;
        }
    }
    // Normal equations of y = c0 + c1 x + c2 x^2, solved by Cramer's rule.
    const double m[3][3] = {{s[0], s[1], s[2]}, {s[1], s[2], s[3]}, {s[2], s[3], s[4]}};
    const auto det3 = [](const double a[3][3]) {
        return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
               a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
               a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    };
    const double d = det3(m);
    if (s[0] < 3 || std::fabs(d) < 1e-12) {
        return centre;
    }
    double mc[3][3];
    std::copy(&m[0][0], &m[0][0] + 9, &mc[0][0]);
    for (int r = 0; r < 3; ++r) {
        mc[r][1] = t[r];
    }
    const double c1 = det3(mc) / d;
    std::copy(&m[0][0], &m[0][0] + 9, &mc[0][0]);
    for (int r = 0; r < 3; ++r) {
        mc[r][2] = t[r];
    }
    const double c2 = det3(mc) / d;
    if (!(c2 < 0.0)) {
        return centre;
    }
    const double vertex = -c1 / (2.0 * c2);
    if (std::fabs(vertex) > half) {
        return centre;
    }
    return centre + vertex;
}

/// Number of values below v, the counts spread evenly within a bin.
double cumulativeBelow(const std::vector<std::int64_t>& counts, double first, double bin, double v) {
    const double pos = (v - first) / bin;
    double total = 0.0;
    const int n = static_cast<int>(counts.size());
    for (int i = 0; i < n; ++i) {
        if (pos >= i + 1) {
            total += static_cast<double>(counts[i]);
        } else {
            if (pos > i) {
                total += static_cast<double>(counts[i]) * (pos - i);
            }
            break;
        }
    }
    return total;
}

/// Ring of a voxel at distance d from the rod axis.
int ringOf(double d, double width, int rings) {
    return std::min(rings - 1, static_cast<int>(d / width));
}

/// Sector of a voxel in direction (dx, dy) from the rod axis.
int sectorOf(double dx, double dy, int sectors) {
    if (sectors == 1) {
        return 0;
    }
    return std::min(sectors - 1, static_cast<int>(angleAround(dx, dy) * sectors / 360.0));
}

int valueBin(float v, double bin, int bins) {
    const int b = static_cast<int>((static_cast<double>(v) - kValueFirst) / bin);
    return std::clamp(b, 0, bins - 1);
}

int differenceBin(float d, double bin, int bins) {
    const int b = static_cast<int>(std::floor((static_cast<double>(d) + kDifferenceLimit) / bin));
    return std::clamp(b, 0, bins - 1);
}

double median(std::vector<double> v) {
    v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return std::isnan(x); }), v.end());
    if (v.empty()) {
        return kNaN;
    }
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

}  // namespace

double angleAround(double dx, double dy) {
    const double a = std::atan2(dy, dx) * (180.0 / 3.14159265358979323846);
    return a < 0.0 ? a + 360.0 : (a >= 360.0 ? 0.0 : a);
}

MaterialPeaks findMaterialPeaks(const std::vector<std::int64_t>& counts, double first,
                                const CalibrationSettings& settings) {
    MaterialPeaks peaks;
    const int n = static_cast<int>(counts.size());
    std::int64_t total = 0;
    for (std::int64_t c : counts) {
        total += c;
    }
    if (n == 0 || total == 0) {
        return peaks;
    }
    const double bin = settings.bin;
    const int half = std::max(0, static_cast<int>(std::lround(settings.smooth / bin)));
    std::vector<double> smooth(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        int used = 0;
        for (int j = std::max(0, i - half); j <= std::min(n - 1, i + half); ++j) {
            sum += static_cast<double>(counts[j]);
            ++used;
        }
        smooth[i] = sum / used;
    }
    const int fit_half = std::max(1, static_cast<int>(std::lround(settings.fit_half_width / bin)));
    const auto value = [&](double index) { return first + (index + 0.5) * bin; };

    const int g = static_cast<int>(std::max_element(smooth.begin(), smooth.end()) - smooth.begin());
    peaks.glass = value(refinePeak(counts, g, fit_half));
    peaks.glass_found = true;

    const int lo = std::max(0, g - static_cast<int>(std::lround(settings.max_separation / bin)));
    const int hi = g - static_cast<int>(std::lround(settings.min_separation / bin));
    if (hi - lo < 2) {
        return peaks;
    }
    // The highest local maximum of the smoothed histogram strictly inside the
    // window. The flank of the glass peak can rise above the epoxy peak
    // within the window, so the plain maximum of the window is not used.
    int e = -1;
    for (int i = lo + 1; i < hi; ++i) {
        if (smooth[i] > 0.0 && smooth[i] >= smooth[i - 1] && smooth[i] > smooth[i + 1] &&
            (e < 0 || smooth[i] > smooth[e])) {
            e = i;
        }
    }
    if (e >= 0) {
        peaks.epoxy = value(refinePeak(counts, e, fit_half));
        peaks.epoxy_found = true;
    }
    return peaks;
}

double sigmaFromDifferences(const std::vector<std::int64_t>& counts, double first, double bin) {
    double total = 0.0;
    for (std::int64_t c : counts) {
        total += static_cast<double>(c);
    }
    if (total <= 0.0) {
        return 0.0;
    }
    const double last = first + bin * static_cast<double>(counts.size());
    // Median by bisection on the cumulative count.
    double a = first;
    double b = last;
    for (int k = 0; k < 100; ++k) {
        const double m = 0.5 * (a + b);
        (cumulativeBelow(counts, first, bin, m) < 0.5 * total ? a : b) = m;
    }
    const double med = 0.5 * (a + b);
    // MAD: t with half of the values within med +- t.
    double lo = 0.0;
    double hi = last - first;
    for (int k = 0; k < 100; ++k) {
        const double t = 0.5 * (lo + hi);
        const double inside = cumulativeBelow(counts, first, bin, med + t) -
                              cumulativeBelow(counts, first, bin, med - t);
        (inside < 0.5 * total ? lo : hi) = t;
    }
    return 1.4826 * 0.5 * (lo + hi) / std::sqrt(2.0);
}

Calibration calibrate(const ScanInfo& filtered, const ScanInfo& raw, const AnalysisRegion& region,
                      const CalibrationSettings& settings) {
    const VolumeSize& size = filtered.size;
    if (raw.size.width != size.width || raw.size.height != size.height || raw.size.depth != size.depth) {
        throw std::invalid_argument("the filtered and the raw scan must have the same size");
    }
    checkAnalysisRegion(region);
    if (region.last_slice >= size.depth) {
        throw std::invalid_argument("the analysis region's slices do not fit the scan");
    }
    if (settings.slabs < 1 || !(settings.ring_width > 0.0) || settings.noise_step < 1 ||
        settings.noise_distance < 1 || !(settings.bin > 0.0) || !(settings.smooth >= 0.0) ||
        !(settings.fit_half_width > 0.0) || !(settings.min_separation > 0.0) ||
        !(settings.max_separation > settings.min_separation) || !(settings.bore_air_radius >= 0.0) ||
        settings.sectors < 1 || settings.pool_radius < 0 ||
        !(settings.outside_band_outer > settings.outside_band_inner) || !(settings.fov_margin >= 0.0)) {
        throw std::invalid_argument("a calibration setting is out of range");
    }

    const int first = region.first_slice;
    const int count = region.last_slice - first + 1;
    const int slabs = std::min(settings.slabs, count);
    const int sectors = settings.sectors;
    const int rings = std::max(
        1, static_cast<int>(std::ceil((region.rod_radius - region.surface_band) / settings.ring_width)));
    const int value_bins = static_cast<int>(std::ceil((kValueLast - kValueFirst) / settings.bin));
    const int diff_bins = static_cast<int>(std::ceil(2.0 * kDifferenceLimit / settings.bin));
    const double air_r2 = settings.bore_air_radius * settings.bore_air_radius;
    const std::size_t w = static_cast<std::size_t>(size.width);

    Calibration result;
    for (int s = 0; s < slabs; ++s) {
        const int z0 = first + static_cast<int>(static_cast<std::int64_t>(s) * count / slabs);
        const int z1 = first + static_cast<int>(static_cast<std::int64_t>(s + 1) * count / slabs) - 1;
        const int cells = rings * sectors;
        std::vector<std::vector<std::int64_t>> hist(cells, std::vector<std::int64_t>(value_bins, 0));
        std::vector<std::vector<std::int64_t>> diff(cells, std::vector<std::int64_t>(diff_bins, 0));
        std::vector<std::int64_t> voxels(cells, 0);
        std::vector<std::int64_t> pairs(cells, 0);
        std::vector<std::int64_t> air_hist(value_bins, 0);
        std::vector<std::int64_t> air_diff(diff_bins, 0);
        std::int64_t air_voxels = 0;
        double air_radius_sum = 0.0;
        std::vector<std::int64_t> out_hist(value_bins, 0);
        std::int64_t out_voxels = 0;
        double out_radius_sum = 0.0;
        const double out_r0 = region.rod_radius + settings.outside_band_inner;
        const double out_r1 = region.rod_radius + settings.outside_band_outer;
        const double fov_r = 0.5 * std::min(size.width, size.height) - settings.fov_margin;

        for (int z = z0; z <= z1; ++z) {
            const std::vector<Span> spans = analysisRegionSpans(region, size, z);
            const double rx = region.rod.x0 + region.rod.dx * z;
            const double ry = region.rod.y0 + region.rod.dy * z;
            const double bx = region.bore.x0 + region.bore.dx * z;
            const double by = region.bore.y0 + region.bore.dy * z;
            const int ax0 = std::max(0, static_cast<int>(std::floor(bx - settings.bore_air_radius)));
            const int ax1 = std::min(size.width - 1, static_cast<int>(std::ceil(bx + settings.bore_air_radius)));
            const int ay0 = std::max(0, static_cast<int>(std::floor(by - settings.bore_air_radius)));
            const int ay1 = std::min(size.height - 1, static_cast<int>(std::ceil(by + settings.bore_air_radius)));
            const auto in_air = [&](int x, int y) {
                return (x - bx) * (x - bx) + (y - by) * (y - by) < air_r2;
            };

            const std::vector<float> slice = readRegion(filtered, Region{0, 0, z, size.width, size.height, 1});
            for (const Span& sp : spans) {
                for (int x = sp.x_begin; x < sp.x_end; ++x) {
                    const int cell = ringOf(std::hypot(x - rx, sp.y - ry), settings.ring_width, rings) * sectors +
                                     sectorOf(x - rx, sp.y - ry, sectors);
                    ++hist[cell][valueBin(slice[sp.y * w + x], settings.bin, value_bins)];
                    ++voxels[cell];
                }
            }
            for (int y = ay0; y <= ay1; ++y) {
                for (int x = ax0; x <= ax1; ++x) {
                    if (in_air(x, y)) {
                        ++air_hist[valueBin(slice[y * w + x], settings.bin, value_bins)];
                        ++air_voxels;
                        air_radius_sum += std::hypot(x - rx, y - ry);
                    }
                }
            }
            if (settings.measured_air) {
                const double cx = 0.5 * (size.width - 1), cy = 0.5 * (size.height - 1);
                const int oy0 = std::max(0, static_cast<int>(std::floor(ry - out_r1)));
                const int oy1 = std::min(size.height - 1, static_cast<int>(std::ceil(ry + out_r1)));
                const int ox0 = std::max(0, static_cast<int>(std::floor(rx - out_r1)));
                const int ox1 = std::min(size.width - 1, static_cast<int>(std::ceil(rx + out_r1)));
                for (int y = oy0; y <= oy1; ++y) {
                    for (int x = ox0; x <= ox1; ++x) {
                        const double r = std::hypot(x - rx, y - ry);
                        if (r >= out_r0 && r < out_r1 && std::hypot(x - cx, y - cy) <= fov_r) {
                            ++out_hist[valueBin(slice[y * w + x], settings.bin, value_bins)];
                            ++out_voxels;
                            out_radius_sum += r;
                        }
                    }
                }
            }

            if ((z - z0) % settings.noise_step == 0 && z + settings.noise_distance < size.depth) {
                const std::vector<float> a = readRegion(raw, Region{0, 0, z, size.width, size.height, 1});
                const std::vector<float> b =
                    readRegion(raw, Region{0, 0, z + settings.noise_distance, size.width, size.height, 1});
                for (const Span& sp : spans) {
                    for (int x = sp.x_begin; x < sp.x_end; ++x) {
                        const int cell =
                            ringOf(std::hypot(x - rx, sp.y - ry), settings.ring_width, rings) * sectors +
                            sectorOf(x - rx, sp.y - ry, sectors);
                        const std::size_t i = sp.y * w + x;
                        ++diff[cell][differenceBin(b[i] - a[i], settings.bin, diff_bins)];
                        ++pairs[cell];
                    }
                }
                for (int y = ay0; y <= ay1; ++y) {
                    for (int x = ax0; x <= ax1; ++x) {
                        if (in_air(x, y)) {
                            const std::size_t i = y * w + x;
                            ++air_diff[differenceBin(b[i] - a[i], settings.bin, diff_bins)];
                        }
                    }
                }
            }
        }

        // Second pass: epoxy from the resin pools, voxels with no glass near them.
        std::vector<MaterialPeaks> all(cells);
        for (int i = 0; i < cells; ++i) {
            all[i] = findMaterialPeaks(hist[i], kValueFirst, settings);
        }
        std::vector<std::vector<std::int64_t>> pool_hist(cells, std::vector<std::int64_t>(value_bins, 0));
        std::vector<std::int64_t> pool_voxels(cells, 0);
        if (settings.pool_radius > 0) {
            std::vector<double> glass_limit(cells, kNaN);
            for (int i = 0; i < cells; ++i) {
                if (all[i].epoxy_found && all[i].glass_found) {
                    glass_limit[i] = 0.5 * (all[i].epoxy + all[i].glass);
                }
            }
            const int pr = settings.pool_radius;
            const int hgt = size.height;
            std::vector<float> row_max(w * hgt), win_max(w * hgt);
            for (int z = z0; z <= z1; ++z) {
                const std::vector<Span> spans = analysisRegionSpans(region, size, z);
                const double rx = region.rod.x0 + region.rod.dx * z;
                const double ry = region.rod.y0 + region.rod.dy * z;
                const std::vector<float> slice = readRegion(filtered, Region{0, 0, z, size.width, size.height, 1});
#pragma omp parallel for schedule(static)
                for (int y = 0; y < hgt; ++y) {
                    for (int x = 0; x < size.width; ++x) {
                        float m = slice[y * w + x];
                        for (int k = std::max(0, x - pr); k <= std::min(size.width - 1, x + pr); ++k) {
                            m = std::max(m, slice[y * w + k]);
                        }
                        row_max[y * w + x] = m;
                    }
                }
#pragma omp parallel for schedule(static)
                for (int y = 0; y < hgt; ++y) {
                    for (int x = 0; x < size.width; ++x) {
                        float m = row_max[y * w + x];
                        for (int k = std::max(0, y - pr); k <= std::min(hgt - 1, y + pr); ++k) {
                            m = std::max(m, row_max[k * w + x]);
                        }
                        win_max[y * w + x] = m;
                    }
                }
                for (const Span& sp : spans) {
                    for (int x = sp.x_begin; x < sp.x_end; ++x) {
                        const int cell = ringOf(std::hypot(x - rx, sp.y - ry), settings.ring_width, rings) * sectors +
                                         sectorOf(x - rx, sp.y - ry, sectors);
                        const std::size_t i = sp.y * w + x;
                        if (win_max[i] < glass_limit[cell]) {
                            ++pool_hist[cell][valueBin(slice[i], settings.bin, value_bins)];
                            ++pool_voxels[cell];
                        }
                    }
                }
            }
        }
        // The epoxy level of a cell: the highest peak of its pool histogram.
        const auto poolEpoxy = [&](const std::vector<std::int64_t>& h, std::int64_t n, double& epoxy) {
            if (n < settings.min_pool_voxels) {
                return false;
            }
            const MaterialPeaks p = findMaterialPeaks(h, kValueFirst, settings);  // its highest peak is epoxy
            epoxy = p.glass;
            return p.glass_found;
        };

        for (int r = 0; r < rings; ++r) {
            for (int a = 0; a < sectors; ++a) {
                const int i = r * sectors + a;
                if (voxels[i] < settings.min_voxels) {
                    continue;
                }
                LevelCell cell;
                cell.first_slice = z0;
                cell.last_slice = z1;
                cell.r_inner = r * settings.ring_width;
                cell.r_outer = std::min((r + 1) * settings.ring_width, region.rod_radius - region.surface_band);
                cell.a_inner = 360.0 * a / sectors;
                cell.a_outer = 360.0 * (a + 1) / sectors;
                cell.voxels = voxels[i];
                cell.peaks = all[i];
                cell.epoxy_all = all[i].epoxy_found ? all[i].epoxy : kNaN;
                cell.pool_voxels = pool_voxels[i];
                if (settings.pool_radius > 0) {
                    cell.peaks.epoxy_found = poolEpoxy(pool_hist[i], pool_voxels[i], cell.peaks.epoxy);
                }
                cell.noise = sigmaFromDifferences(diff[i], -kDifferenceLimit, settings.bin);
                cell.noise_pairs = pairs[i];
                cell.air = kNaN;
                result.cells.push_back(cell);
            }
        }
        BoreAir air;
        air.first_slice = z0;
        air.last_slice = z1;
        air.voxels = air_voxels;
        const MaterialPeaks air_peaks = findMaterialPeaks(air_hist, kValueFirst, settings);
        air.peak = air_peaks.glass_found ? air_peaks.glass : kNaN;
        air.noise = sigmaFromDifferences(air_diff, -kDifferenceLimit, settings.bin);
        air.radius = air_voxels > 0 ? air_radius_sum / air_voxels : kNaN;
        result.bore.push_back(air);
        if (settings.measured_air) {
            OutsideAir o;
            o.first_slice = z0;
            o.last_slice = z1;
            o.voxels = out_voxels;
            const MaterialPeaks out_peaks = findMaterialPeaks(out_hist, kValueFirst, settings);
            o.peak = out_peaks.glass_found ? out_peaks.glass : kNaN;  // its highest peak
            o.radius = out_voxels > 0 ? out_radius_sum / out_voxels : kNaN;
            result.outside.push_back(o);
        }

        // k from the bore-hole air and the ring of this slab nearest to it,
        // all sectors together.
        double k = kNaN;
        for (int r = 0; r < rings && std::isnan(k); ++r) {
            std::vector<std::int64_t> ring_hist(value_bins, 0), ring_pool(value_bins, 0);
            std::int64_t ring_voxels = 0, ring_pool_voxels = 0;
            for (int a = 0; a < sectors; ++a) {
                const int i = r * sectors + a;
                ring_voxels += voxels[i];
                ring_pool_voxels += pool_voxels[i];
                for (int b = 0; b < value_bins; ++b) {
                    ring_hist[b] += hist[i][b];
                    ring_pool[b] += pool_hist[i][b];
                }
            }
            if (ring_voxels < settings.min_voxels) {
                continue;
            }
            MaterialPeaks p = findMaterialPeaks(ring_hist, kValueFirst, settings);
            if (settings.pool_radius > 0) {
                p.epoxy_found = poolEpoxy(ring_pool, ring_pool_voxels, p.epoxy);
            }
            if (p.epoxy_found && p.glass_found && !std::isnan(air.peak) && p.epoxy > air.peak) {
                k = (p.glass - air.peak) / (p.epoxy - air.peak);
            }
            break;
        }
        result.slab_ratio.push_back(k);
    }

    std::vector<double> used, inner, inner_r;
    for (std::size_t s = 0; s < result.bore.size(); ++s) {
        if (result.bore[s].first_slice >= settings.ratio_first_slice &&
            result.bore[s].last_slice <= settings.ratio_last_slice) {
            used.push_back(result.slab_ratio[s]);
            inner.push_back(result.bore[s].peak);
            inner_r.push_back(result.bore[s].radius);
        }
    }
    result.ratio = median(used);
    if (!settings.measured_air) {
        for (LevelCell& c : result.cells) {
            if (c.peaks.epoxy_found && c.peaks.glass_found && result.ratio > 1.0) {
                c.air = c.peaks.epoxy - (c.peaks.glass - c.peaks.epoxy) / (result.ratio - 1.0);
            }
        }
        return result;
    }
    result.inner_air = median(inner);
    result.inner_radius = median(inner_r);
    if (std::isnan(result.inner_air) || std::isnan(result.inner_radius)) {
        throw std::invalid_argument("calibration: no bore-hole air within the ratio slices");
    }
    for (LevelCell& c : result.cells) {
        const OutsideAir* o = nullptr;
        for (const OutsideAir& oa : result.outside) {
            if (oa.first_slice == c.first_slice) {
                o = &oa;
            }
        }
        if (o == nullptr || std::isnan(o->peak) || !(o->radius > result.inner_radius)) {
            throw std::invalid_argument("calibration: no air outside the rod in slices " +
                                        std::to_string(c.first_slice) + "-" + std::to_string(c.last_slice));
        }
        const double r = 0.5 * (c.r_inner + c.r_outer);
        c.air = result.inner_air +
                (o->peak - result.inner_air) * (r - result.inner_radius) / (o->radius - result.inner_radius);
    }
    return result;
}

std::string calibrationCsv(const Calibration& c) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(1);
    const auto number = [&out](double v) {
        if (!std::isnan(v)) {
            out << v;
        }
    };
    out << "kind,first_slice,last_slice,r_inner,r_outer,a_inner,a_outer,voxels,epoxy,glass,air,noise,noise_pairs,"
           "epoxy_all,pool_voxels,ratio\n";
    for (const LevelCell& cell : c.cells) {
        out << "cell," << cell.first_slice << "," << cell.last_slice << "," << cell.r_inner << ","
            << cell.r_outer << "," << cell.a_inner << "," << cell.a_outer << "," << cell.voxels << ",";
        number(cell.peaks.epoxy_found ? cell.peaks.epoxy : kNaN);
        out << ",";
        number(cell.peaks.glass_found ? cell.peaks.glass : kNaN);
        out << ",";
        number(cell.air);
        out << ",";
        number(cell.noise);
        out << "," << cell.noise_pairs << ",";
        number(cell.epoxy_all);
        out << "," << cell.pool_voxels << "," << std::setprecision(4);
        number(c.ratio);
        out << std::setprecision(1) << "\n";
    }
    for (std::size_t s = 0; s < c.bore.size(); ++s) {
        const BoreAir& a = c.bore[s];
        out << "bore_air," << a.first_slice << "," << a.last_slice << ",0,,,," << a.voxels << ",,,";
        number(a.peak);
        out << ",";
        number(a.noise);
        out << ",,,," << std::setprecision(4);
        number(s < c.slab_ratio.size() ? c.slab_ratio[s] : kNaN);
        out << std::setprecision(1) << "\n";
    }
    for (const OutsideAir& o : c.outside) {
        out << "outside_air," << o.first_slice << "," << o.last_slice << ",";
        number(o.radius);
        out << ",,,," << o.voxels << ",,,";
        number(o.peak);
        out << ",,,,,\n";
    }
    return out.str();
}

}  // namespace denoiser
