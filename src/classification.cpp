// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "classification.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

#include "scan_writer.hpp"

namespace denoiser {

namespace {

std::vector<std::string> splitCsv(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    std::istringstream in(line);
    while (std::getline(in, field, ',')) {
        fields.push_back(field);
    }
    if (!line.empty() && line.back() == ',') {
        fields.emplace_back();
    }
    return fields;
}

double toNumber(const std::string& text, const std::string& where) {
    std::size_t used = 0;
    double v = 0.0;
    try {
        v = std::stod(text, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (text.empty() || used != text.size()) {
        throw std::invalid_argument(where + ": '" + text + "' is not a number");
    }
    return v;
}

/// Index of the interval of sorted centres that holds x, and the weight of
/// the upper end; held constant outside the centres.
void bracket(const std::vector<double>& c, double x, std::size_t& i0, std::size_t& i1, double& t) {
    if (c.size() == 1 || x <= c.front()) {
        i0 = i1 = 0;
        t = 0.0;
        return;
    }
    if (x >= c.back()) {
        i0 = i1 = c.size() - 1;
        t = 0.0;
        return;
    }
    i1 = static_cast<std::size_t>(std::upper_bound(c.begin(), c.end(), x) - c.begin());
    i0 = i1 - 1;
    t = (x - c[i0]) / (c[i1] - c[i0]);
}

Levels mix(const Levels& a, const Levels& b, double t) {
    return Levels{a.air + t * (b.air - a.air), a.epoxy + t * (b.epoxy - a.epoxy),
                  a.glass + t * (b.glass - a.glass)};
}

}  // namespace

std::vector<LevelCell> parseLevelCells(const std::string& text, const std::string& name) {
    std::istringstream in(text);
    std::string line;
    if (!std::getline(in, line)) {
        throw std::invalid_argument(name + ": empty table");
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    const std::vector<std::string> header = splitCsv(line);
    std::map<std::string, std::size_t> column;
    for (std::size_t i = 0; i < header.size(); ++i) {
        column[header[i]] = i;
    }
    for (const char* key : {"kind", "first_slice", "last_slice", "r_inner", "r_outer", "voxels", "epoxy",
                            "glass", "air"}) {
        if (!column.count(key)) {
            throw std::invalid_argument(name + ": no column '" + key + "'");
        }
    }
    std::vector<LevelCell> cells;
    int number = 1;
    while (std::getline(in, line)) {
        ++number;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> f = splitCsv(line);
        if (f.size() != header.size()) {
            throw std::invalid_argument(name + " line " + std::to_string(number) + ": wrong number of fields");
        }
        if (f[column["kind"]] != "cell") {
            continue;
        }
        const std::string where = name + " line " + std::to_string(number);
        const auto level = [&](const char* key) {
            const std::string& v = f[column[key]];
            return v.empty() ? std::nan("") : toNumber(v, where);
        };
        LevelCell c;
        c.first_slice = static_cast<int>(toNumber(f[column["first_slice"]], where));
        c.last_slice = static_cast<int>(toNumber(f[column["last_slice"]], where));
        c.r_inner = toNumber(f[column["r_inner"]], where);
        c.r_outer = toNumber(f[column["r_outer"]], where);
        c.voxels = static_cast<std::int64_t>(toNumber(f[column["voxels"]], where));
        c.peaks.epoxy = level("epoxy");
        c.peaks.glass = level("glass");
        c.peaks.epoxy_found = !std::isnan(c.peaks.epoxy);
        c.peaks.glass_found = !std::isnan(c.peaks.glass);
        c.air = level("air");
        cells.push_back(c);
    }
    return cells;
}

std::vector<LevelCell> readLevelCells(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error(path + ": cannot open the calibration table");
    }
    std::ostringstream text;
    text << in.rdbuf();
    return parseLevelCells(text.str(), path);
}

LocalLevels::LocalLevels(const std::vector<LevelCell>& cells) {
    std::vector<std::pair<int, int>> slabs;
    std::vector<std::pair<double, double>> rings;
    for (const LevelCell& c : cells) {
        if (std::find(slabs.begin(), slabs.end(), std::make_pair(c.first_slice, c.last_slice)) == slabs.end()) {
            slabs.emplace_back(c.first_slice, c.last_slice);
        }
        if (std::find(rings.begin(), rings.end(), std::make_pair(c.r_inner, c.r_outer)) == rings.end()) {
            rings.emplace_back(c.r_inner, c.r_outer);
        }
    }
    std::sort(slabs.begin(), slabs.end());
    std::sort(rings.begin(), rings.end());
    if (cells.empty() || cells.size() != slabs.size() * rings.size()) {
        throw std::invalid_argument("the calibration cells are not a full grid of slabs and rings");
    }
    levels_.assign(cells.size(), Levels{});
    std::vector<bool> seen(cells.size(), false);
    for (const LevelCell& c : cells) {
        const std::size_t s = std::find(slabs.begin(), slabs.end(), std::make_pair(c.first_slice, c.last_slice)) -
                              slabs.begin();
        const std::size_t r = std::find(rings.begin(), rings.end(), std::make_pair(c.r_inner, c.r_outer)) -
                              rings.begin();
        const std::size_t i = s * rings.size() + r;
        if (seen[i]) {
            throw std::invalid_argument("the calibration has two cells for the same slab and ring");
        }
        if (!c.peaks.epoxy_found || !c.peaks.glass_found || std::isnan(c.air)) {
            throw std::invalid_argument("a calibration cell has no epoxy, glass or air level (slices " +
                                        std::to_string(c.first_slice) + "-" + std::to_string(c.last_slice) +
                                        ")");
        }
        seen[i] = true;
        levels_[i] = Levels{c.air, c.peaks.epoxy, c.peaks.glass};
    }
    for (const auto& s : slabs) {
        slab_centre_.push_back(0.5 * (s.first + s.second));
    }
    for (const auto& r : rings) {
        ring_centre_.push_back(0.5 * (r.first + r.second));
    }
}

std::vector<Levels> LocalLevels::ringsAt(double z) const {
    std::size_t s0 = 0, s1 = 0;
    double t = 0.0;
    bracket(slab_centre_, z, s0, s1, t);
    const std::size_t n = ring_centre_.size();
    std::vector<Levels> out(n);
    for (std::size_t r = 0; r < n; ++r) {
        out[r] = mix(levels_[s0 * n + r], levels_[s1 * n + r], t);
    }
    return out;
}

Levels LocalLevels::atRadius(const std::vector<Levels>& rings, double r) const {
    std::size_t r0 = 0, r1 = 0;
    double t = 0.0;
    bracket(ring_centre_, r, r0, r1, t);
    return mix(rings[r0], rings[r1], t);
}

Levels LocalLevels::at(double z, double r) const {
    return atRadius(ringsAt(z), r);
}

std::int64_t Classification::air() const {
    std::int64_t n = 0;
    for (const LabelCell& c : cells) {
        n += c.air;
    }
    return n;
}

std::int64_t Classification::epoxy() const {
    std::int64_t n = 0;
    for (const LabelCell& c : cells) {
        n += c.epoxy;
    }
    return n;
}

std::int64_t Classification::glass() const {
    std::int64_t n = 0;
    for (const LabelCell& c : cells) {
        n += c.glass;
    }
    return n;
}

Classification classify(const ScanInfo& filtered, const int origin[3], const AnalysisRegion& region,
                        const std::vector<LevelCell>& cells, const std::string& labels_path) {
    checkAnalysisRegion(region);
    const LocalLevels levels(cells);
    if (origin[0] < 0 || origin[1] < 0 || origin[2] < 0) {
        throw std::invalid_argument("the origin of the filtered scan must not be negative");
    }

    // The cells of the counts, in the order of the calibration's cells.
    Classification result;
    for (const LevelCell& c : cells) {
        LabelCell l;
        l.first_slice = c.first_slice;
        l.last_slice = c.last_slice;
        l.r_inner = c.r_inner;
        l.r_outer = c.r_outer;
        result.cells.push_back(l);
    }
    std::vector<double> ring_inner;
    for (const LabelCell& c : result.cells) {
        if (std::find(ring_inner.begin(), ring_inner.end(), c.r_inner) == ring_inner.end()) {
            ring_inner.push_back(c.r_inner);
        }
    }
    std::sort(ring_inner.begin(), ring_inner.end());
    const auto cellOf = [&](int z) {
        // index of the first cell of slab z in result.cells, per ring
        std::vector<std::size_t> of(ring_inner.size(), result.cells.size());
        for (std::size_t i = 0; i < result.cells.size(); ++i) {
            const LabelCell& c = result.cells[i];
            if (z >= c.first_slice && z <= c.last_slice) {
                of[std::lower_bound(ring_inner.begin(), ring_inner.end(), c.r_inner) - ring_inner.begin()] = i;
            }
        }
        return of;
    };

    const VolumeSize& size = filtered.size;
    const VolumeSize grid{origin[0] + size.width, origin[1] + size.height, origin[2] + size.depth};
    const std::size_t w = static_cast<std::size_t>(size.width);
    ScanInfo labels;
    const bool write_labels = !labels_path.empty();
    if (write_labels) {
        labels.volume_path = labels_path;
        labels.size = size;
        labels.sample_type = SampleType::kUInt8;
        std::copy(filtered.voxel_size, filtered.voxel_size + 3, labels.voxel_size);
        labels.unit = filtered.unit;
        createScan(labels);
    }

    std::vector<float> out;
    for (int lz = 0; lz < size.depth; ++lz) {
        const int z = origin[2] + lz;
        const std::vector<Span> spans = analysisRegionSpans(region, grid, z);
        if (spans.empty()) {
            continue;
        }
        const std::vector<std::size_t> cell_of = cellOf(z);
        const std::vector<Levels> rings = levels.ringsAt(z);
        const double rx = region.rod.x0 + region.rod.dx * z;
        const double ry = region.rod.y0 + region.rod.dy * z;
        const std::vector<float> slice = readRegion(filtered, Region{0, 0, lz, size.width, size.height, 1});
        if (write_labels) {
            out.assign(slice.size(), 0.0f);
        }
        for (const Span& sp : spans) {
            if (sp.y < origin[1]) {
                continue;
            }
            const std::size_t row = static_cast<std::size_t>(sp.y - origin[1]) * w;
            for (int x = std::max(sp.x_begin, origin[0]); x < sp.x_end; ++x) {
                const double r = std::hypot(x - rx, sp.y - ry);
                const std::size_t i = row + static_cast<std::size_t>(x - origin[0]);
                const Label label = classifyValue(slice[i], levels.atRadius(rings, r));
                const std::size_t ring = std::max<std::ptrdiff_t>(
                    0, std::upper_bound(ring_inner.begin(), ring_inner.end(), r) - ring_inner.begin() - 1);
                const std::size_t c = cell_of[ring];
                if (c < result.cells.size()) {
                    LabelCell& cell = result.cells[c];
                    if (label == Label::kAir) {
                        ++cell.air;
                    } else if (label == Label::kEpoxy) {
                        ++cell.epoxy;
                    } else {
                        ++cell.glass;
                    }
                }
                if (write_labels) {
                    out[i] = static_cast<float>(label);
                }
            }
        }
        if (write_labels) {
            writeRegion(labels, Region{0, 0, lz, size.width, size.height, 1}, out);
        }
    }
    return result;
}

std::string classificationCsv(const Classification& c) {
    std::ostringstream out;
    const auto line = [&out](const std::string& kind, const std::string& where, std::int64_t air,
                             std::int64_t epoxy, std::int64_t glass) {
        const std::int64_t n = air + epoxy + glass;
        out << kind << "," << where << "," << n << "," << air << "," << epoxy << "," << glass << ","
            << std::fixed << std::setprecision(4);
        if (n > 0) {
            out << static_cast<double>(glass) / n << "," << static_cast<double>(air) / n;
        } else {
            out << ",";
        }
        out << "\n";
    };
    out << "kind,first_slice,last_slice,r_inner,r_outer,voxels,air,epoxy,glass,glass_share,air_share\n";
    for (const LabelCell& cell : c.cells) {
        std::ostringstream where;
        where << cell.first_slice << "," << cell.last_slice << "," << std::fixed << std::setprecision(1)
              << cell.r_inner << "," << cell.r_outer;
        line("cell", where.str(), cell.air, cell.epoxy, cell.glass);
    }
    line("total", ",,,", c.air(), c.epoxy(), c.glass());
    return out.str();
}

}  // namespace denoiser
