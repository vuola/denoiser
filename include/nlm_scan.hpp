// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// Non-Local Means over a scan file that may be larger than the memory.
///
/// The region to filter is cut into tiles. Each tile is read together with
/// a margin of patch radius + search radius on every side (as far as the
/// scan reaches), filtered with nlmFastRegion(), and written. Within the
/// scan the margin holds the real neighbours, and at the scan's faces the
/// filter repeats the edge voxels as nlmFast() does, so the result equals
/// that of filtering the whole scan in memory, to within rounding: exactly
/// in double precision.

#ifndef DENOISER_NLM_SCAN_HPP
#define DENOISER_NLM_SCAN_HPP

#include <string>

#include "nlm_bruteforce.hpp"
#include "nlm_fast.hpp"
#include "scan_reader.hpp"
#include "volume.hpp"

namespace denoiser {

/// Filters a region of a scan with Non-Local Means and writes it as a scan
/// of its own, in the source's sample type and voxel size. The voxel
/// values are filtered as stored, so sigma and h are in stored units.
/// Stored integers are rounded to the nearest value.
///
/// Memory: one tile with its margin as input and the tile as output, about
/// 4 * ((tx + 2mx)(ty + 2my)(tz + 2mz) + tx * ty * tz) bytes, plus the
/// block buffers of nlmFast() per thread (m = patch + search radius).
///
/// @param source       the scan to filter
/// @param region       the part to filter and write; it must lie inside
///                     the volume
/// @param params       filter settings; sigma > 0, h > 0, radii >= 0
/// @param options      block size and precision of nlmFast()
/// @param tile         tile size in x, y and z (width, height, depth used;
///                     the corner is ignored), every dimension >= 1
/// @param volume_path  the voxel file to write; its folder must exist; the
///                     .vgi file is written next to it
/// @return the description of the new scan
/// @throws std::invalid_argument if a setting or the tile size is out of
///         range
/// @throws std::runtime_error if the region does not fit, the output is
///         the source file itself, or a file cannot be read or written
ScanInfo nlmScan(const ScanInfo& source, const Region& region, const NlmParams& params,
                 const NlmFastOptions& options, const Region& tile, const std::string& volume_path);

}  // namespace denoiser

#endif  // DENOISER_NLM_SCAN_HPP
