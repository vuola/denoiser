// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// Classification of the voxels of the analysis region into air, epoxy and
/// glass (step 4.4, docs/log.md chapter 20).
///
/// Each voxel of a filtered scan is compared with the local levels of the
/// calibration (calibration.hpp): it is glass above the midpoint between
/// epoxy and glass, air below the midpoint between air and epoxy, epoxy in
/// between. The levels are known per cell (slab of slices times ring around
/// the rod axis times sector of angle around it); between the centres of the
/// cells they are interpolated linearly in z, in the distance to the rod
/// axis and in the angle around it (all the way round), and beyond the
/// outermost centres in z and radius they are held, so that the thresholds
/// have no steps at the borders of the cells.
///
/// The filtered scan may be a box cut out of the scan grid (an NLM run on a
/// part of the scan): its origin then gives where its first voxel lies in
/// the grid of the analysis region.

#ifndef DENOISER_CLASSIFICATION_HPP
#define DENOISER_CLASSIFICATION_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "analysis_region.hpp"
#include "calibration.hpp"
#include "scan_reader.hpp"

namespace denoiser {

/// Label of a voxel in a label volume.
enum class Label : std::uint8_t {
    kOutside = 0,  ///< not in the analysis region
    kAir = 1,
    kEpoxy = 2,
    kGlass = 3,
};

/// Air, epoxy and glass levels and the raw noise at one place, stored units.
struct Levels {
    double air = 0.0;
    double epoxy = 0.0;
    double glass = 0.0;
    double noise = 0.0;  ///< sigma of a single raw voxel (calibration, z differences)
};

/// Reads the cells (lines of kind "cell") of a calibration table written
/// by calibrationCsv(). Only slices, radii, angles, voxels, the three levels
/// and the noise are read; a table without angles has one sector, 0-360.
/// @param text  the table
/// @param name  name used in error messages
/// @throws std::invalid_argument if the header or a line cannot be read
std::vector<LevelCell> parseLevelCells(const std::string& text, const std::string& name);

/// Reads a calibration table from a file; see parseLevelCells().
/// @throws std::runtime_error if the file cannot be read
std::vector<LevelCell> readLevelCells(const std::string& path);

/// The levels of a calibration as a smooth function of slice and radius.
class LocalLevels {
public:
    /// @param cells  the cells of a grid of slabs times rings times sectors,
    ///               as calibrate() makes it. A cell that is missing or has
    ///               no levels (too few voxels, as next to the bore hole)
    ///               takes the levels of the nearest ring of the same slab
    ///               and sector that has them, the outer one on a tie. The
    ///               noise is interpolated as well
    /// @throws std::invalid_argument if two cells share a place or a slab
    ///         and sector have no levels at all
    explicit LocalLevels(const std::vector<LevelCell>& cells);

    /// Levels at slice z, distance r from the rod axis and angle around it
    /// (degrees, angleAround()).
    Levels at(double z, double r, double angle = 0.0) const;

    /// The levels of each ring and sector centre in slice z, interpolated
    /// along z: the input of atPlace().
    std::vector<Levels> sliceAt(double z) const;

    /// Levels at distance r and angle, from the levels of one slice (sliceAt()).
    Levels atPlace(const std::vector<Levels>& slice, double r, double angle) const;

    /// The grid: slices of each slab, radii of each ring, angles of each
    /// sector, all increasing.
    const std::vector<std::pair<int, int>>& slabs() const { return slabs_; }
    const std::vector<std::pair<double, double>>& rings() const { return rings_; }
    const std::vector<std::pair<double, double>>& sectors() const { return sectors_; }

    /// Index of the slab that holds slice z, or -1.
    int slabIndex(int z) const;
    /// Index of the ring that holds radius r (the first or last ring beyond them).
    std::size_t ringIndex(double r) const;
    /// Index of the sector that holds the angle.
    std::size_t sectorIndex(double angle) const;

private:
    std::vector<std::pair<int, int>> slabs_;
    std::vector<std::pair<double, double>> rings_;
    std::vector<std::pair<double, double>> sectors_;
    std::vector<double> slab_centre_;    ///< z of each slab's centre
    std::vector<double> ring_centre_;    ///< r of each ring's centre
    std::vector<double> sector_centre_;  ///< angle of each sector's centre
    std::vector<Levels> levels_;         ///< slab by slab, ring by ring, sector by sector
};

/// The label of a value against the levels at its place.
inline Label classifyValue(double value, const Levels& levels) {
    if (value >= 0.5 * (levels.epoxy + levels.glass)) {
        return Label::kGlass;
    }
    if (value < 0.5 * (levels.air + levels.epoxy)) {
        return Label::kAir;
    }
    return Label::kEpoxy;
}

/// Voxels of each label in one cell of the calibration grid.
struct LabelCell {
    int first_slice = 0;
    int last_slice = 0;
    double r_inner = 0.0;
    double r_outer = 0.0;
    double a_inner = 0.0;
    double a_outer = 360.0;
    std::int64_t air = 0;
    std::int64_t epoxy = 0;
    std::int64_t glass = 0;
    std::int64_t voxels() const { return air + epoxy + glass; }
};

/// Result of classify(): counts per cell of the calibration grid, slab by
/// slab, ring by ring, sector by sector. Cells that the filtered scan does
/// not reach have no voxels.
struct Classification {
    std::vector<LabelCell> cells;
    std::int64_t air() const;
    std::int64_t epoxy() const;
    std::int64_t glass() const;
    std::int64_t voxels() const { return air() + epoxy() + glass(); }
};

/// Classifies the voxels of the analysis region in a filtered scan.
///
/// @param filtered     the filtered scan, or a box of the scan grid
/// @param origin       position of the filtered scan's first voxel in the
///                     scan grid (x, y, z); {0, 0, 0} for a whole scan
/// @param region       the analysis region, in the scan grid
/// @param cells        the calibration cells (readLevelCells()); they set
///                     the levels and the cells of the counts
/// @param labels_path  if not empty, a label volume of the filtered scan's
///                     size is written there (8-bit, Label values, with a
///                     .vgi file)
/// @throws std::invalid_argument if the cells are not a full grid
/// @throws std::runtime_error if a file cannot be read or written
Classification classify(const ScanInfo& filtered, const int origin[3], const AnalysisRegion& region,
                        const std::vector<LevelCell>& cells, const std::string& labels_path);

/// The classification as CSV: one line per cell and a line of the totals.
std::string classificationCsv(const Classification& classification);

}  // namespace denoiser

#endif  // DENOISER_CLASSIFICATION_HPP
