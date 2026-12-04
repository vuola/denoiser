// Tests of the mean along z (include/z_mean.hpp).
//
// Files are written into build/test_tmp/zmean/. The tests run from the
// repository root (make test does this).

#include "doctest/doctest.h"

#include "scan_reader.hpp"
#include "z_mean.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

using denoiser::Region;
using denoiser::ScanInfo;
using denoiser::VolumeSize;

namespace {

/// A volume of pseudo-random values between 0 and 1000.
std::vector<float> testVolume(const VolumeSize& size, unsigned seed) {
    std::vector<float> v(static_cast<std::size_t>(size.width) * size.height * size.depth);
    unsigned state = seed;
    for (float& x : v) {
        state = state * 1664525u + 1013904223u;
        x = static_cast<float>((state >> 8) % 100000u) / 100.0f;
    }
    return v;
}

/// The mean along z written out voxel by voxel, straight from its definition.
float directMean(const std::vector<float>& v, const VolumeSize& size, int x, int y, int z, int radius) {
    double sum = 0.0;
    for (int k = -radius; k <= radius; ++k) {
        const int zz = std::clamp(z + k, 0, size.depth - 1);
        sum += v[(static_cast<std::size_t>(zz) * size.height + y) * size.width + x];
    }
    return static_cast<float>(sum / (2 * radius + 1));
}

}  // namespace

TEST_CASE("meanAlongZ equals the definition, edges included") {
    const VolumeSize size{5, 4, 9};
    const std::vector<float> volume = testVolume(size, 7);
    for (int radius : {0, 1, 3, 12}) {  // 12: the window is longer than the volume
        CAPTURE(radius);
        const std::vector<float> result = denoiser::meanAlongZ(volume, size, radius);
        for (int z = 0; z < size.depth; ++z) {
            for (int y = 0; y < size.height; ++y) {
                for (int x = 0; x < size.width; ++x) {
                    const std::size_t i = (static_cast<std::size_t>(z) * size.height + y) * size.width + x;
                    CHECK(result[i] == directMean(volume, size, x, y, z, radius));
                }
            }
        }
    }
}

TEST_CASE("meanAlongZScan streams a region and agrees with the in-memory filter") {
    // A region away from the top and bottom of the tracked test scan: its
    // neighbours along z come from the scan, not from repeated edge slices.
    const ScanInfo source = denoiser::openScan("tests/data/Sample2_5mu_c64");
    const std::vector<float> whole = denoiser::readVolume(source);
    const int radius = 4;
    const std::vector<float> expected = denoiser::meanAlongZ(whole, source.size, radius);

    const std::string folder = "build/test_tmp/zmean";
    std::filesystem::create_directories(folder);
    for (const Region& region : {Region{10, 20, 30, 17, 9, 20}, Region{0, 0, 0, 64, 64, 64}}) {
        const ScanInfo written =
            denoiser::meanAlongZScan(source, region, radius, folder + "/zmean.vol");
        const std::vector<float> got = denoiser::readVolume(written);
        REQUIRE(got.size() == static_cast<std::size_t>(region.width) * region.height * region.depth);
        bool same = true;
        for (int z = 0; z < region.depth; ++z) {
            for (int y = 0; y < region.height; ++y) {
                for (int x = 0; x < region.width; ++x) {
                    const std::size_t from =
                        (static_cast<std::size_t>(region.z0 + z) * source.size.height + region.y0 + y) *
                            source.size.width + region.x0 + x;
                    const std::size_t to = (static_cast<std::size_t>(z) * region.height + y) * region.width + x;
                    same = same && got[to] == std::round(expected[from]);  // stored as 16-bit
                }
            }
        }
        CHECK(same);
    }
}

TEST_CASE("meanAlongZ rejects bad arguments") {
    const VolumeSize size{2, 2, 2};
    const std::vector<float> volume(8, 1.0f);
    CHECK_THROWS_AS(denoiser::meanAlongZ(volume, size, -1), std::invalid_argument);
    CHECK_THROWS_AS(denoiser::meanAlongZ(volume, VolumeSize{2, 2, 3}, 1), std::invalid_argument);
    const ScanInfo source = denoiser::openScan("tests/data/Sample2_5mu_c64");
    CHECK_THROWS_AS(denoiser::meanAlongZScan(source, Region{0, 0, 60, 8, 8, 8}, 1,
                                             "build/test_tmp/zmean/bad.vol"),
                    std::runtime_error);
}
