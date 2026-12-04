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
                  a.glass + t * (b.glass - a.glass), a.noise + t * (b.noise - a.noise)};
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
                            "glass", "air", "noise"}) {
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
        if (column.count("a_inner") && column.count("a_outer")) {
            c.a_inner = toNumber(f[column["a_inner"]], where);
            c.a_outer = toNumber(f[column["a_outer"]], where);
        }
        c.voxels = static_cast<std::int64_t>(toNumber(f[column["voxels"]], where));
        c.peaks.epoxy = level("epoxy");
        c.peaks.glass = level("glass");
        c.peaks.epoxy_found = !std::isnan(c.peaks.epoxy);
        c.peaks.glass_found = !std::isnan(c.peaks.glass);
        c.air = level("air");
        c.noise = level("noise");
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
    for (const LevelCell& c : cells) {
        const std::pair<int, int> slab{c.first_slice, c.last_slice};
        const std::pair<double, double> ring{c.r_inner, c.r_outer};
        const std::pair<double, double> sector{c.a_inner, c.a_outer};
        if (std::find(slabs_.begin(), slabs_.end(), slab) == slabs_.end()) {
            slabs_.push_back(slab);
        }
        if (std::find(rings_.begin(), rings_.end(), ring) == rings_.end()) {
            rings_.push_back(ring);
        }
        if (std::find(sectors_.begin(), sectors_.end(), sector) == sectors_.end()) {
            sectors_.push_back(sector);
        }
    }
    if (cells.empty()) {
        throw std::invalid_argument("the calibration has no cells");
    }
    std::sort(slabs_.begin(), slabs_.end());
    std::sort(rings_.begin(), rings_.end());
    std::sort(sectors_.begin(), sectors_.end());
    const std::size_t nr = rings_.size();
    const std::size_t na = sectors_.size();
    const auto index = [&](std::size_t s, std::size_t r, std::size_t a) { return (s * nr + r) * na + a; };
    levels_.assign(slabs_.size() * nr * na, Levels{});
    std::vector<bool> seen(levels_.size(), false), have(levels_.size(), false);
    for (const LevelCell& c : cells) {
        const std::size_t s = std::find(slabs_.begin(), slabs_.end(), std::make_pair(c.first_slice, c.last_slice)) -
                              slabs_.begin();
        const std::size_t r = std::find(rings_.begin(), rings_.end(), std::make_pair(c.r_inner, c.r_outer)) -
                              rings_.begin();
        const std::size_t a = std::find(sectors_.begin(), sectors_.end(), std::make_pair(c.a_inner, c.a_outer)) -
                              sectors_.begin();
        const std::size_t i = index(s, r, a);
        if (seen[i]) {
            throw std::invalid_argument("the calibration has two cells for the same slab, ring and sector");
        }
        seen[i] = true;
        if (c.peaks.epoxy_found && c.peaks.glass_found && !std::isnan(c.air)) {
            levels_[i] = Levels{c.air, c.peaks.epoxy, c.peaks.glass, c.noise};
            have[i] = true;
        }
    }
    // Cells without levels take those of the nearest ring that has them.
    for (std::size_t s = 0; s < slabs_.size(); ++s) {
        for (std::size_t a = 0; a < na; ++a) {
            for (std::size_t r = 0; r < nr; ++r) {
                if (have[index(s, r, a)]) {
                    continue;
                }
                bool found = false;
                for (std::size_t d = 1; d < nr && !found; ++d) {
                    if (r + d < nr && have[index(s, r + d, a)]) {
                        levels_[index(s, r, a)] = levels_[index(s, r + d, a)];
                        found = true;
                    } else if (r >= d && have[index(s, r - d, a)]) {
                        levels_[index(s, r, a)] = levels_[index(s, r - d, a)];
                        found = true;
                    }
                }
                if (!found) {
                    throw std::invalid_argument("the calibration has no levels in slices " +
                                                std::to_string(slabs_[s].first) + "-" +
                                                std::to_string(slabs_[s].second) + ", angles " +
                                                std::to_string(sectors_[a].first) + "-" +
                                                std::to_string(sectors_[a].second));
                }
            }
        }
    }
    for (const auto& v : slabs_) {
        slab_centre_.push_back(0.5 * (v.first + v.second));
    }
    for (const auto& v : rings_) {
        ring_centre_.push_back(0.5 * (v.first + v.second));
    }
    for (const auto& v : sectors_) {
        sector_centre_.push_back(0.5 * (v.first + v.second));
    }
}

std::vector<Levels> LocalLevels::sliceAt(double z) const {
    std::size_t s0 = 0, s1 = 0;
    double t = 0.0;
    bracket(slab_centre_, z, s0, s1, t);
    const std::size_t n = ring_centre_.size() * sector_centre_.size();
    std::vector<Levels> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = mix(levels_[s0 * n + i], levels_[s1 * n + i], t);
    }
    return out;
}

Levels LocalLevels::atPlace(const std::vector<Levels>& slice, double r, double angle) const {
    std::size_t r0 = 0, r1 = 0;
    double tr = 0.0;
    bracket(ring_centre_, r, r0, r1, tr);
    // Around the axis the sectors close on themselves.
    const std::vector<double>& c = sector_centre_;
    const std::size_t na = c.size();
    std::size_t a0 = 0, a1 = 0;
    double ta = 0.0;
    if (na > 1) {
        if (angle < c.front() || angle >= c.back()) {
            a0 = na - 1;
            a1 = 0;
            const double span = c.front() + 360.0 - c.back();
            ta = (angle >= c.back() ? angle - c.back() : angle + 360.0 - c.back()) / span;
        } else {
            bracket(c, angle, a0, a1, ta);
        }
    }
    const Levels inner = mix(slice[r0 * na + a0], slice[r0 * na + a1], ta);
    const Levels outer = mix(slice[r1 * na + a0], slice[r1 * na + a1], ta);
    return mix(inner, outer, tr);
}

Levels LocalLevels::at(double z, double r, double angle) const {
    return atPlace(sliceAt(z), r, angle);
}

int LocalLevels::slabIndex(int z) const {
    for (std::size_t s = 0; s < slabs_.size(); ++s) {
        if (z >= slabs_[s].first && z <= slabs_[s].second) {
            return static_cast<int>(s);
        }
    }
    return -1;
}

std::size_t LocalLevels::ringIndex(double r) const {
    std::size_t i = 0;
    while (i + 1 < rings_.size() && r >= rings_[i + 1].first) {
        ++i;
    }
    return i;
}

std::size_t LocalLevels::sectorIndex(double angle) const {
    std::size_t i = 0;
    while (i + 1 < sectors_.size() && angle >= sectors_[i + 1].first) {
        ++i;
    }
    return i;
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

    // The cells of the counts: the whole grid, slab, ring, sector.
    Classification result;
    for (const auto& slab : levels.slabs()) {
        for (const auto& ring : levels.rings()) {
            for (const auto& sector : levels.sectors()) {
                LabelCell l;
                l.first_slice = slab.first;
                l.last_slice = slab.second;
                l.r_inner = ring.first;
                l.r_outer = ring.second;
                l.a_inner = sector.first;
                l.a_outer = sector.second;
                result.cells.push_back(l);
            }
        }
    }
    const std::size_t n_rings = levels.rings().size();
    const std::size_t n_sectors = levels.sectors().size();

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
        const int slab = levels.slabIndex(z);
        const std::vector<Levels> slice_levels = levels.sliceAt(z);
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
                const double angle = angleAround(x - rx, sp.y - ry);
                const std::size_t i = row + static_cast<std::size_t>(x - origin[0]);
                const Label label = classifyValue(slice[i], levels.atPlace(slice_levels, r, angle));
                if (slab >= 0) {
                    const std::size_t c = (static_cast<std::size_t>(slab) * n_rings + levels.ringIndex(r)) *
                                              n_sectors +
                                          levels.sectorIndex(angle);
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
    out << "kind,first_slice,last_slice,r_inner,r_outer,a_inner,a_outer,voxels,air,epoxy,glass,glass_share,"
           "air_share\n";
    for (const LabelCell& cell : c.cells) {
        std::ostringstream where;
        where << cell.first_slice << "," << cell.last_slice << "," << std::fixed << std::setprecision(1)
              << cell.r_inner << "," << cell.r_outer << "," << cell.a_inner << "," << cell.a_outer;
        line("cell", where.str(), cell.air, cell.epoxy, cell.glass);
    }
    line("total", ",,,,,", c.air(), c.epoxy(), c.glass());
    return out.str();
}

}  // namespace denoiser
