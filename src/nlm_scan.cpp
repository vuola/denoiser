// denoiser - 3D Non-Local Means filter for CT volumes.
// Derived from the C++ filter by Samuel Väisänen (2024), itself a port of the
// ImageJ plugin by Pascal Behnel and Thorsten Wagner. GPL-3.0, see LICENSE.

#include "nlm_scan.hpp"

#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <system_error>
#include <vector>

#include "scan_writer.hpp"

namespace denoiser {

ScanInfo nlmScan(const ScanInfo& source, const Region& region, const NlmParams& params,
                 const NlmFastOptions& options, const Region& tile, const std::string& volume_path) {
    // Check the settings before any file is touched.
    checkNlmInput(std::vector<float>(1), VolumeSize{1, 1, 1}, params);
    if (options.block_size < 1) {
        throw std::invalid_argument("the block size must be at least 1");
    }
    if (tile.width < 1 || tile.height < 1 || tile.depth < 1) {
        throw std::invalid_argument("every tile dimension must be at least 1");
    }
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

    const int margin[3] = {params.patch_radius[0] + params.search_radius[0],
                           params.patch_radius[1] + params.search_radius[1],
                           params.patch_radius[2] + params.search_radius[2]};
    const int scan_end[3] = {source.size.width, source.size.height, source.size.depth};
    const int first[3] = {region.x0, region.y0, region.z0};
    const int extent[3] = {region.width, region.height, region.depth};
    const int step[3] = {tile.width, tile.height, tile.depth};

    for (int tz = 0; tz < extent[2]; tz += step[2]) {
        for (int ty = 0; ty < extent[1]; ty += step[1]) {
            for (int tx = 0; tx < extent[0]; tx += step[0]) {
                const int t0[3] = {first[0] + tx, first[1] + ty, first[2] + tz};
                const int tn[3] = {std::min(step[0], extent[0] - tx), std::min(step[1], extent[1] - ty),
                                   std::min(step[2], extent[2] - tz)};
                // The tile with its margin, as far as the scan reaches.
                int b0[3], bn[3];
                for (int a = 0; a < 3; ++a) {
                    b0[a] = std::max(0, t0[a] - margin[a]);
                    bn[a] = std::min(scan_end[a], t0[a] + tn[a] + margin[a]) - b0[a];
                }
                const Region box{b0[0], b0[1], b0[2], bn[0], bn[1], bn[2]};
                const std::vector<float> input = readRegion(source, box);
                const Region inner{t0[0] - b0[0], t0[1] - b0[1], t0[2] - b0[2], tn[0], tn[1], tn[2]};
                const std::vector<float> filtered =
                    nlmFastRegion(input, VolumeSize{bn[0], bn[1], bn[2]}, params, options, inner);
                writeRegion(result, Region{tx, ty, tz, tn[0], tn[1], tn[2]}, filtered);
            }
        }
    }
    return result;
}

}  // namespace denoiser
