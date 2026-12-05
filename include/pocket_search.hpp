// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// Search for air pockets in the raw scan (step 4.5, docs/log.md chapter 22).
///
/// An air pocket is a clear local cavity, darker than the local epoxy level
/// by much more than the noise (README section 3). The search works on the
/// raw scan, which the mean along z would dilute, in three stages:
///
/// 1. **Seeds.** At every voxel of the analysis region the mean of the raw
///    cube of 7 x 7 x 7 voxels around it is compared with the local epoxy
///    level (calibration, interpolated as for the classification). The
///    voxel is a seed if the mean lies at least seed_sigmas noise units
///    below epoxy; the noise of such a mean is seed_noise_factor times the
///    noise of a single voxel (measured in the bore-hole air, because
///    neighbouring voxels share noise).
/// 2. **Extent.** Around the seeds (within the cube of each seed) the voxels
///    whose 3 x 3 x 3 mean lies below the midpoint between air and epoxy
///    belong to the pocket; the seeds themselves always do.
/// 3. **Pockets.** These voxels are joined into pockets of voxels that touch
///    by a face, an edge or a corner. A pocket must hold a seed.
///
/// Each pocket is described by its volume, position, extent, mean value,
/// how close that mean comes to the air level (air fraction), and the
/// significance of its darkest cube. The list is meant to be read at several
/// volume limits: the larger a pocket, the more likely it is air rather than
/// another cause of a dark region.
///
/// The scan is read slice by slice; memory is a few dozen slices.

#ifndef DENOISER_POCKET_SEARCH_HPP
#define DENOISER_POCKET_SEARCH_HPP

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "analysis_region.hpp"
#include "calibration.hpp"
#include "scan_reader.hpp"

namespace denoiser {

/// Settings of the search.
struct PocketSettings {
    double seed_sigmas = 6.0;          ///< a seed's cube mean lies this many noise units below epoxy
    double seed_noise_factor = 0.155;  ///< noise of a 7^3 mean / noise of one voxel (bore-hole air, chapter 22)
    /// Volume limits of the summary, in voxels: pockets at or above each limit.
    std::vector<std::int64_t> volume_limits = {500, 1000, 2000, 4000, 8000, 16000, 32000, 64000};
    /// Keep the voxels of every pocket of at least this many voxels (Pocket::voxel_list); 0: keep none.
    std::int64_t keep_voxels_min = 0;
};

/// One pocket.
struct Pocket {
    std::int64_t voxels = 0;       ///< volume
    std::int64_t seed_voxels = 0;  ///< voxels whose 7^3 cube passed the seed test
    double centre[3] = {0, 0, 0};  ///< centroid x, y, z
    int low[3] = {0, 0, 0};        ///< smallest x, y, z
    int high[3] = {0, 0, 0};       ///< largest x, y, z
    double radius = 0.0;           ///< distance of the centroid from the rod axis
    double mean = 0.0;             ///< mean raw value of the pocket's voxels
    double epoxy = 0.0;            ///< mean local epoxy level over its voxels
    double air = 0.0;              ///< mean local air level over its voxels
    double air_fraction = 0.0;     ///< (epoxy - mean) / (epoxy - air): 1 for a mean at the air level
    double significance = 0.0;     ///< largest (epoxy - cube mean) / noise of the mean, over its seeds
    bool near_border = false;      ///< a seed's cube reaches outside the analysis region
    std::vector<std::array<int, 3>> voxel_list;  ///< its voxels x, y, z, if kept (PocketSettings::keep_voxels_min)
};

/// Result of findPockets().
struct PocketSearch {
    std::vector<Pocket> pockets;      ///< largest first
    std::int64_t region_voxels = 0;   ///< voxels searched
    std::int64_t seed_voxels = 0;     ///< seeds in all
};

/// Searches the raw scan for air pockets; see the file description.
///
/// @param raw       the raw scan
/// @param region    the analysis region
/// @param cells     the calibration cells (readLevelCells())
/// @param settings  the settings
/// @throws std::invalid_argument if the region's slices do not fit the scan,
///         the cells are not a full grid, or a setting is out of range
/// @throws std::runtime_error if the scan cannot be read
PocketSearch findPockets(const ScanInfo& raw, const AnalysisRegion& region, const std::vector<LevelCell>& cells,
                         const PocketSettings& settings);

/// The pockets as CSV, one line each, largest first.
/// @param voxel_um  voxel edge in micrometres, for volume and diameter (0: left empty)
std::string pocketsCsv(const PocketSearch& search, double voxel_um);

/// Summary at each volume limit: pockets at or above it, their volume, the
/// share of the region they fill, and how many lie near the region border.
std::string pocketSummaryCsv(const PocketSearch& search, const PocketSettings& settings, double voxel_um);

/// The kept voxels of the pockets as CSV, one line per voxel: id, x, y, z,
/// with the ids of pocketsCsv().
std::string pocketVoxelsCsv(const PocketSearch& search);

/// Equivalent diameter of a volume of n voxels: the diameter of a sphere of
/// the same volume, in voxels.
double equivalentDiameter(std::int64_t voxels);

}  // namespace denoiser

#endif  // DENOISER_POCKET_SEARCH_HPP
