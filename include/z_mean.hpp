// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

/// @file
/// The mean along z: every voxel is replaced by the mean of itself and its
/// `radius` neighbours above and below it along z, the fibre direction.
///
/// At the first and last slice of the volume the edge slice is repeated, as
/// in the Non-Local Means filters. Within a region of a larger scan, the
/// neighbours outside the region are taken from the scan, so filtering a
/// region gives the same values as filtering the whole scan and cutting the
/// region out.
///
/// The sum always runs over the 2 * radius + 1 values in order from the
/// lowest slice to the highest, so the in-memory and the streaming version
/// give identical results.

#ifndef DENOISER_Z_MEAN_HPP
#define DENOISER_Z_MEAN_HPP

#include <string>
#include <vector>

#include "scan_reader.hpp"
#include "volume.hpp"

namespace denoiser {

/// Filters a volume held in memory with the mean along z.
///
/// @param volume  voxel values, x fastest; size must be width * height * depth
/// @param size    volume size, every dimension at least 1
/// @param radius  number of neighbours on each side along z, >= 0
/// @return the filtered volume, same size and order as the input
/// @throws std::invalid_argument if the size or radius is out of range or
///         the vector length does not match the size
std::vector<float> meanAlongZ(const std::vector<float>& volume, const VolumeSize& size, int radius);

/// Filters a region of a scan with the mean along z and writes it as a scan
/// of its own, in the source's sample type and voxel size. The source is
/// read one slice at a time and only 2 * radius + 1 slices of the region
/// are held in memory, so a scan larger than the memory can be filtered.
/// Stored integers are rounded to the nearest value.
///
/// @param source       the scan to filter
/// @param region       the part to filter and write; it must lie inside
///                     the volume
/// @param radius       number of neighbours on each side along z, >= 0
/// @param volume_path  the voxel file to write; its folder must exist; the
///                     .vgi file is written next to it
/// @return the description of the new scan
/// @throws std::invalid_argument if the radius is negative
/// @throws std::runtime_error if the region does not fit, the output is
///         the source file itself, or a file cannot be read or written
ScanInfo meanAlongZScan(const ScanInfo& source, const Region& region, int radius,
                        const std::string& volume_path);

}  // namespace denoiser

#endif  // DENOISER_Z_MEAN_HPP
