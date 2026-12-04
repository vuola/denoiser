// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// The analysis region of a rod scan (step 4.2, docs/log.md chapter 18).
///
/// The region is the part of the rod in which glass, epoxy and air are
/// classified and air pockets are searched. It leaves out:
///
/// - the bore hole and the material damaged by drilling it: voxels closer
///   than an exclusion radius to the bore-hole axis;
/// - a band under the rod surface: voxels farther from the rod axis than
///   the rod radius minus the band;
/// - the ends of the scan: slices outside a first and a last slice.
///
/// Rod and bore hole are not exactly parallel to the z axis of the scan, so
/// each axis is a straight line: its centre in slice z is
/// (x0 + dx * z, y0 + dy * z). A voxel (x, y, z) is taken at its centre, the
/// point (x, y) of slice z.
///
/// The region is stored as a small text file of "key = value" lines, written
/// by run/outlines.py from the measured outlines:
///
///     slices = 250 2000
///     bore axis = 1119.06 1106.69 0.020035 0.007838
///     bore exclusion radius = 260
///     rod axis = 1133.61 1065.17 0.014944 0.005735
///     rod radius = 1038.5
///     surface band = 100
///
/// Lines starting with '#' and empty lines are ignored; every key is
/// required once.

#ifndef DENOISER_ANALYSIS_REGION_HPP
#define DENOISER_ANALYSIS_REGION_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "volume.hpp"

namespace denoiser {

/// A straight axis along the scan: its centre in slice z is
/// (x0 + dx * z, y0 + dy * z), in voxels.
struct Axis {
    double x0 = 0.0;  ///< x of the centre in slice 0
    double y0 = 0.0;  ///< y of the centre in slice 0
    double dx = 0.0;  ///< change of x per slice
    double dy = 0.0;  ///< change of y per slice
};

/// The analysis region; see the file description above.
struct AnalysisRegion {
    int first_slice = 0;                 ///< first slice inside the region
    int last_slice = 0;                  ///< last slice inside the region
    Axis bore;                           ///< axis of the bore hole
    double bore_exclusion_radius = 0.0;  ///< voxels closer than this to the bore axis are outside
    Axis rod;                            ///< axis of the rod
    double rod_radius = 0.0;             ///< radius of the rod surface
    double surface_band = 0.0;           ///< voxels farther than rod_radius - surface_band from the rod axis are outside
};

/// Voxels x_begin ... x_end - 1 of row y of a slice, all inside the region.
struct Span {
    int y = 0;        ///< row
    int x_begin = 0;  ///< first voxel of the span
    int x_end = 0;    ///< one past the last voxel of the span
};

/// Reads a region from the text of a region file.
/// @param text  the file's content
/// @param name  the file's name, used in error messages
/// @throws std::invalid_argument if a key is missing, repeated or unknown,
///         a value is not a number, or the limits are inconsistent (see
///         checkAnalysisRegion())
AnalysisRegion parseAnalysisRegion(const std::string& text, const std::string& name);

/// Reads a region file.
/// @throws std::runtime_error if the file cannot be read
/// @throws std::invalid_argument as parseAnalysisRegion()
AnalysisRegion readAnalysisRegion(const std::string& path);

/// Returns the text of a region file, numbers to 10 significant digits;
/// parseAnalysisRegion() reads it back to the same region when no value has
/// more digits than that.
std::string analysisRegionText(const AnalysisRegion& region);

/// Checks that the limits make sense: first slice >= 0 and <= last slice,
/// radii and band >= 0, and the band smaller than the rod radius.
/// @throws std::invalid_argument otherwise
void checkAnalysisRegion(const AnalysisRegion& region);

/// Tells whether voxel (x, y, z) lies inside the region.
bool inAnalysisRegion(const AnalysisRegion& region, int x, int y, int z);

/// Returns the voxels of slice z of a volume that lie inside the region, as
/// spans along x, row by row from the lowest y, at most two spans per row
/// (the bore hole can split a row). Exactly the voxels for which
/// inAnalysisRegion() is true, clipped to the volume; empty for a slice
/// outside the region.
std::vector<Span> analysisRegionSpans(const AnalysisRegion& region, const VolumeSize& size, int z);

/// Returns the number of voxels of a volume inside the region.
std::int64_t analysisRegionVoxels(const AnalysisRegion& region, const VolumeSize& size);

}  // namespace denoiser

#endif  // DENOISER_ANALYSIS_REGION_HPP
