// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "z_mean.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <stdexcept>
#include <system_error>
#include <vector>

#include "scan_writer.hpp"

namespace denoiser {

namespace {

void checkRadius(int radius) {
    if (radius < 0) {
        throw std::invalid_argument("the radius of the mean along z must be at least 0");
    }
}

/// Writes into `out` the mean of the slices `window[0..n-1]`, summed in
/// that order. Every slice holds `count` values.
void meanOfSlices(const std::vector<const float*>& window, std::size_t count, float* out) {
    const double n = static_cast<double>(window.size());
    const std::ptrdiff_t total = static_cast<std::ptrdiff_t>(count);
    #pragma omp parallel for schedule(static)
    for (std::ptrdiff_t i = 0; i < total; ++i) {
        double sum = 0.0;
        for (const float* slice : window) {
            sum += slice[i];
        }
        out[i] = static_cast<float>(sum / n);
    }
}

}  // namespace

std::vector<float> meanAlongZ(const std::vector<float>& volume, const VolumeSize& size, int radius) {
    if (size.width < 1 || size.height < 1 || size.depth < 1) {
        throw std::invalid_argument("every volume dimension must be at least 1");
    }
    if (static_cast<std::int64_t>(volume.size()) != voxelCount(size)) {
        throw std::invalid_argument("the number of values does not match the volume size");
    }
    checkRadius(radius);

    const std::size_t slice = static_cast<std::size_t>(size.width) * size.height;
    std::vector<float> result(volume.size());
    std::vector<const float*> window(2 * static_cast<std::size_t>(radius) + 1);
    for (int z = 0; z < size.depth; ++z) {
        for (int k = -radius; k <= radius; ++k) {
            const int source = std::clamp(z + k, 0, size.depth - 1);
            window[static_cast<std::size_t>(k + radius)] = volume.data() + source * slice;
        }
        meanOfSlices(window, slice, result.data() + z * slice);
    }
    return result;
}

ScanInfo meanAlongZScan(const ScanInfo& source, const Region& region, int radius,
                        const std::string& volume_path) {
    checkRadius(radius);
    if (!regionFits(region, source.size)) {
        throw std::runtime_error(source.volume_path + ": the region to filter does not fit the volume");
    }
    std::error_code error;
    if (std::filesystem::equivalent(source.volume_path, volume_path, error)) {
        throw std::runtime_error(volume_path + ": the output would overwrite the source scan");
    }

    ScanInfo result = source;
    result.volume_path = volume_path;
    result.size = VolumeSize{region.width, region.height, region.depth};
    result.header_bytes = 0;
    createScan(result);

    // Ring of 2 * radius + 1 slices of the region, indexed by source slice
    // modulo the ring size. The slices of one window are consecutive source
    // slices (or one edge slice repeated), so they never share a place.
    const std::size_t ring_size = 2 * static_cast<std::size_t>(radius) + 1;
    const std::size_t count = static_cast<std::size_t>(region.width) * region.height;
    std::vector<std::vector<float>> ring(ring_size);
    std::vector<int> held(ring_size, -1);
    std::vector<const float*> window(ring_size);
    std::vector<float> out(count);
    const int last = source.size.depth - 1;

    for (int z = 0; z < region.depth; ++z) {
        const int centre = region.z0 + z;
        for (int k = -radius; k <= radius; ++k) {
            const int wanted = std::clamp(centre + k, 0, last);
            const std::size_t place = static_cast<std::size_t>(wanted) % ring_size;
            if (held[place] != wanted) {
                ring[place] = readRegion(source, Region{region.x0, region.y0, wanted,
                                                        region.width, region.height, 1});
                held[place] = wanted;
            }
            window[static_cast<std::size_t>(k + radius)] = ring[place].data();
        }
        meanOfSlices(window, count, out.data());
        writeRegion(result, Region{0, 0, z, region.width, region.height, 1}, out);
    }
    return result;
}

}  // namespace denoiser
