// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "analysis_region.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

namespace denoiser {

namespace {

std::string trimmed(const std::string& s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return "";
    }
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

std::string lowered(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

/// The numbers of a value; exactly `count` finite numbers are required.
std::vector<double> numbers(const std::string& value, std::size_t count, const std::string& key,
                            const std::string& name) {
    std::istringstream stream(value);
    std::vector<double> out;
    double v = 0.0;
    while (stream >> v) {
        out.push_back(v);
    }
    if (!stream.eof() || out.size() != count ||
        !std::all_of(out.begin(), out.end(), [](double d) { return std::isfinite(d); })) {
        throw std::invalid_argument(name + ": '" + key + "' needs " + std::to_string(count) +
                                    (count == 1 ? " number" : " numbers") + ", found '" + value + "'");
    }
    return out;
}

double squared(double v) { return v * v; }

}  // namespace

void checkAnalysisRegion(const AnalysisRegion& r) {
    if (r.first_slice < 0 || r.last_slice < r.first_slice) {
        throw std::invalid_argument("the analysis region needs 0 <= first slice <= last slice");
    }
    if (!(r.bore_exclusion_radius >= 0.0) || !(r.rod_radius >= 0.0) || !(r.surface_band >= 0.0)) {
        throw std::invalid_argument("the radii and the surface band of the analysis region must be >= 0");
    }
    if (!(r.surface_band < r.rod_radius)) {
        throw std::invalid_argument("the surface band must be smaller than the rod radius");
    }
}

AnalysisRegion parseAnalysisRegion(const std::string& text, const std::string& name) {
    static const std::map<std::string, std::size_t> kKeys = {
        {"slices", 2},     {"bore axis", 4},  {"bore exclusion radius", 1},
        {"rod axis", 4},   {"rod radius", 1}, {"surface band", 1}};
    std::map<std::string, std::vector<double>> found;
    std::istringstream stream(text);
    std::string line;
    while (std::getline(stream, line)) {
        line = trimmed(line);
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const auto equals = line.find('=');
        if (equals == std::string::npos) {
            throw std::invalid_argument(name + ": line without '=': '" + line + "'");
        }
        const std::string key = lowered(trimmed(line.substr(0, equals)));
        const auto known = kKeys.find(key);
        if (known == kKeys.end()) {
            throw std::invalid_argument(name + ": unknown key '" + key + "'");
        }
        if (found.count(key) != 0) {
            throw std::invalid_argument(name + ": '" + key + "' given twice");
        }
        found[key] = numbers(trimmed(line.substr(equals + 1)), known->second, key, name);
    }
    for (const auto& k : kKeys) {
        if (found.count(k.first) == 0) {
            throw std::invalid_argument(name + ": '" + k.first + "' is missing");
        }
    }
    const std::vector<double>& slices = found["slices"];
    for (double s : slices) {
        if (s != std::floor(s) || std::fabs(s) > 1e9) {
            throw std::invalid_argument(name + ": slices must be whole numbers");
        }
    }
    AnalysisRegion r;
    r.first_slice = static_cast<int>(slices[0]);
    r.last_slice = static_cast<int>(slices[1]);
    const std::vector<double>& b = found["bore axis"];
    r.bore = Axis{b[0], b[1], b[2], b[3]};
    r.bore_exclusion_radius = found["bore exclusion radius"][0];
    const std::vector<double>& a = found["rod axis"];
    r.rod = Axis{a[0], a[1], a[2], a[3]};
    r.rod_radius = found["rod radius"][0];
    r.surface_band = found["surface band"][0];
    try {
        checkAnalysisRegion(r);
    } catch (const std::invalid_argument& e) {
        throw std::invalid_argument(name + ": " + e.what());
    }
    return r;
}

AnalysisRegion readAnalysisRegion(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        throw std::runtime_error(path + ": cannot read the region file");
    }
    std::ostringstream text;
    text << file.rdbuf();
    return parseAnalysisRegion(text.str(), path);
}

std::string analysisRegionText(const AnalysisRegion& r) {
    std::ostringstream out;
    out << std::setprecision(10);
    out << "slices = " << r.first_slice << " " << r.last_slice << "\n"
        << "bore axis = " << r.bore.x0 << " " << r.bore.y0 << " " << r.bore.dx << " " << r.bore.dy << "\n"
        << "bore exclusion radius = " << r.bore_exclusion_radius << "\n"
        << "rod axis = " << r.rod.x0 << " " << r.rod.y0 << " " << r.rod.dx << " " << r.rod.dy << "\n"
        << "rod radius = " << r.rod_radius << "\n"
        << "surface band = " << r.surface_band << "\n";
    return out.str();
}

bool inAnalysisRegion(const AnalysisRegion& r, int x, int y, int z) {
    if (z < r.first_slice || z > r.last_slice) {
        return false;
    }
    const double rod_x = r.rod.x0 + r.rod.dx * z;
    const double rod_y = r.rod.y0 + r.rod.dy * z;
    if (squared(x - rod_x) + squared(y - rod_y) > squared(r.rod_radius - r.surface_band)) {
        return false;
    }
    const double bore_x = r.bore.x0 + r.bore.dx * z;
    const double bore_y = r.bore.y0 + r.bore.dy * z;
    return squared(x - bore_x) + squared(y - bore_y) >= squared(r.bore_exclusion_radius);
}

std::vector<Span> analysisRegionSpans(const AnalysisRegion& r, const VolumeSize& size, int z) {
    std::vector<Span> spans;
    if (z < r.first_slice || z > r.last_slice || z < 0 || z >= size.depth) {
        return spans;
    }
    const auto in = [&](int x, int y) { return inAnalysisRegion(r, x, y, z); };
    const double rod_x = r.rod.x0 + r.rod.dx * z;
    const double rod_y = r.rod.y0 + r.rod.dy * z;
    const double inner2 = squared(r.rod_radius - r.surface_band);
    const double bore_x = r.bore.x0 + r.bore.dx * z;
    const double bore_y = r.bore.y0 + r.bore.dy * z;
    const double exclusion2 = squared(r.bore_exclusion_radius);
    for (int y = 0; y < size.height; ++y) {
        const double rest = inner2 - squared(y - rod_y);
        if (rest < 0.0) {
            continue;
        }
        // The rod's chord from the circle, one voxel wider on each side, then
        // narrowed with the exact test so that rounding cannot matter.
        const double s = std::sqrt(rest);
        int first = std::max(0, static_cast<int>(std::ceil(rod_x - s)) - 1);
        int last = std::min(size.width - 1, static_cast<int>(std::floor(rod_x + s)) + 1);
        while (first <= last && !in(first, y)) {
            ++first;
        }
        while (last >= first && !in(last, y)) {
            --last;
        }
        if (first > last) {
            continue;
        }
        // The bore hole's chord, searched voxel by voxel within its bounds.
        int gap_begin = last + 1;
        int gap_end = last + 1;
        const double bore_rest = exclusion2 - squared(y - bore_y);
        if (bore_rest > 0.0) {
            const double t = std::sqrt(bore_rest);
            const int lo = std::max(first, static_cast<int>(std::floor(bore_x - t)) - 1);
            const int hi = std::min(last, static_cast<int>(std::ceil(bore_x + t)) + 1);
            int x = lo;
            while (x <= hi && in(x, y)) {
                ++x;
            }
            if (x <= hi) {
                gap_begin = x;
                while (x <= hi && !in(x, y)) {
                    ++x;
                }
                gap_end = x;
            }
        }
        if (gap_begin > first) {
            spans.push_back(Span{y, first, gap_begin});
        }
        if (gap_end <= last) {
            spans.push_back(Span{y, gap_end, last + 1});
        }
    }
    return spans;
}

std::int64_t analysisRegionVoxels(const AnalysisRegion& r, const VolumeSize& size) {
    const int first = std::max(0, r.first_slice);
    const int last = std::min(size.depth - 1, r.last_slice);
    std::int64_t total = 0;
#pragma omp parallel for reduction(+ : total) schedule(dynamic)
    for (int z = first; z <= last; ++z) {
        for (const Span& s : analysisRegionSpans(r, size, z)) {
            total += s.x_end - s.x_begin;
        }
    }
    return total;
}

}  // namespace denoiser
