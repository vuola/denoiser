// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// Calibration of a rod scan from its materials (step 4.3, docs/log.md
/// chapter 19).
///
/// The grey levels of epoxy and glass drift across the rod and along the
/// scan, and air has no fixed level (docs/log.md chapter 14). The analysis
/// region is therefore cut into cells, slabs of slices times rings around
/// the rod axis, and in each cell:
///
/// - **epoxy and glass** are the two peaks of the histogram of the filtered
///   scan (mean along z), each located on a smoothed histogram and refined
///   by fitting a Gaussian to the top of the peak;
/// - **noise** is sigma of the raw scan, from differences between voxels 4
///   apart along z (robust: 1.4826 * MAD / sqrt 2), on a sample of slices;
/// - **air** follows from epoxy and glass: air = epoxy - (glass - epoxy) /
///   (k - 1), where k = (glass - air) / (epoxy - air) is the contrast ratio
///   of the two materials. k is measured once: in each slab, from the air in
///   the bore hole and the epoxy and glass of the cell nearest to it; the
///   median over the slabs that lie within ratio_slices is used for every
///   cell (in `Sample3` the upper part of the bore hole holds something
///   other than air, docs/log.md section 19.4).
///
/// The air in the bore hole (voxels near its axis) is measured per slab as
/// well: its histogram peak on the filtered scan and its noise on the raw
/// scan.

#ifndef DENOISER_CALIBRATION_HPP
#define DENOISER_CALIBRATION_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "analysis_region.hpp"
#include "scan_reader.hpp"

namespace denoiser {

/// Settings of the calibration.
struct CalibrationSettings {
    int slabs = 14;                 ///< number of slabs the region's slices are split into, evenly
    double ring_width = 100.0;      ///< width of a ring around the rod axis, voxels
    int noise_step = 25;            ///< noise from every noise_step-th slice of a slab
    int noise_distance = 4;         ///< z distance of the differences for the noise
    double bin = 10.0;              ///< histogram bin width, stored units
    double smooth = 50.0;           ///< half width of the moving average that locates a peak, stored units
    double fit_half_width = 200.0;  ///< half width of the Gaussian fit to the top of a peak, stored units
    double min_separation = 1500.0; ///< smallest distance between the epoxy and the glass peak, stored units
    double max_separation = 6000.0; ///< largest distance between them, stored units
    double bore_air_radius = 140.0; ///< bore-hole air: voxels closer than this to the bore axis
    std::int64_t min_voxels = 100000; ///< cells with fewer voxels are left out
    int ratio_first_slice = 0;      ///< k from the slabs that lie within these slices
    int ratio_last_slice = 1 << 30; ///< (default: all slabs)
};

/// The two peaks of a histogram of rod material.
struct MaterialPeaks {
    double epoxy = 0.0;          ///< lower peak, stored units
    double glass = 0.0;          ///< upper (highest) peak, stored units
    bool epoxy_found = false;    ///< false if the lower peak is only a shoulder, or absent
    bool glass_found = false;    ///< false for an empty histogram
};

/// One cell of the calibration: a slab of slices times a ring.
struct LevelCell {
    int first_slice = 0;        ///< first slice of the slab
    int last_slice = 0;         ///< last slice of the slab
    double r_inner = 0.0;       ///< inner radius of the ring around the rod axis
    double r_outer = 0.0;       ///< outer radius of the ring
    std::int64_t voxels = 0;    ///< voxels of the region in the cell
    MaterialPeaks peaks;        ///< epoxy and glass of the filtered scan
    double noise = 0.0;         ///< sigma of the raw scan (z differences), stored units
    std::int64_t noise_pairs = 0; ///< number of differences behind it
    double air = 0.0;           ///< air level that follows from epoxy, glass and the ratio k
};

/// The air in the bore hole, per slab.
struct BoreAir {
    int first_slice = 0;        ///< first slice of the slab
    int last_slice = 0;         ///< last slice of the slab
    std::int64_t voxels = 0;    ///< voxels near the bore axis
    double peak = 0.0;          ///< histogram peak of the filtered scan, stored units
    double noise = 0.0;         ///< sigma of the raw scan (z differences), stored units
};

/// Result of calibrate().
struct Calibration {
    std::vector<LevelCell> cells;  ///< slab by slab, rings from the inside out
    std::vector<BoreAir> bore;     ///< one per slab
    std::vector<double> slab_ratio; ///< k measured in each slab (NaN where it could not be)
    double ratio = 0.0;            ///< k used for the air level: the median of slab_ratio over the slabs within ratio_slices
};

/// Finds the epoxy and glass peaks of a histogram.
///
/// The glass peak is the highest point of the smoothed histogram. The epoxy
/// peak is the highest local maximum of the smoothed histogram strictly
/// between max_separation and min_separation below the glass peak; the
/// rising flank of the glass peak, which can be higher, is no local maximum
/// and is not taken. Each peak
/// is then refined by a least-squares parabola through the logarithm of
/// the unsmoothed counts within fit_half_width of it (a Gaussian fit).
///
/// @param counts       histogram; bin i holds values from first + i * bin
/// @param first        lower edge of bin 0, stored units
/// @param settings     bin, smooth, fit_half_width, min/max_separation are used
MaterialPeaks findMaterialPeaks(const std::vector<std::int64_t>& counts, double first,
                                const CalibrationSettings& settings);

/// Returns sigma from a histogram of differences between voxel pairs:
/// 1.4826 * MAD / sqrt(2), the MAD read from the histogram with linear
/// interpolation within a bin. 0 for an empty histogram.
/// @param counts  histogram; bin i holds differences from first + i * bin
double sigmaFromDifferences(const std::vector<std::int64_t>& counts, double first, double bin);

/// Calibrates a scan from its materials; see the file description.
///
/// @param filtered  the filtered scan (mean along z), for the levels
/// @param raw       the raw scan of the same grid, for the noise
/// @param region    the analysis region; must lie within the scan
/// @param settings  the settings
/// @throws std::invalid_argument if the scans differ in size, the region's
///         slices do not fit, or a setting is out of range
/// @throws std::runtime_error if a file cannot be read
Calibration calibrate(const ScanInfo& filtered, const ScanInfo& raw, const AnalysisRegion& region,
                      const CalibrationSettings& settings);

/// The calibration as CSV: one line per cell, then one per slab of bore-hole air.
std::string calibrationCsv(const Calibration& calibration);

}  // namespace denoiser

#endif  // DENOISER_CALIBRATION_HPP
