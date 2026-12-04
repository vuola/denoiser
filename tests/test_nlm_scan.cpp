// Tests of Non-Local Means on a region and over a scan file
// (nlmFastRegion in include/nlm_fast.hpp, include/nlm_scan.hpp).
//
// Files are written into build/test_tmp/nlmscan/. The tests run from the
// repository root (make test does this).

#include "doctest/doctest.h"

#include "nlm_fast.hpp"
#include "nlm_scan.hpp"
#include "scan_reader.hpp"

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

using denoiser::NlmFastOptions;
using denoiser::NlmParams;
using denoiser::Region;
using denoiser::ScanInfo;
using denoiser::VolumeSize;

namespace {

NlmParams smallParams(double sigma) {
    NlmParams p;
    p.sigma = sigma;
    p.h = 0.4 * sigma;
    p.patch_radius[0] = 1;
    p.patch_radius[1] = 0;
    p.patch_radius[2] = 2;
    p.search_radius[0] = 2;
    p.search_radius[1] = 1;
    p.search_radius[2] = 3;
    return p;
}

/// Values of `region` cut out of a volume of `size`.
std::vector<float> cut(const std::vector<float>& v, const VolumeSize& size, const Region& r) {
    std::vector<float> out;
    for (int z = r.z0; z < r.z0 + r.depth; ++z) {
        for (int y = r.y0; y < r.y0 + r.height; ++y) {
            for (int x = r.x0; x < r.x0 + r.width; ++x) {
                out.push_back(v[(static_cast<std::size_t>(z) * size.height + y) * size.width + x]);
            }
        }
    }
    return out;
}

}  // namespace

TEST_CASE("nlmFastRegion equals the region cut out of nlmFast, in double precision") {
    const ScanInfo info = denoiser::openScan("tests/data/Sample2_5mu_c64");
    const VolumeSize size{30, 26, 34};
    const std::vector<float> volume = denoiser::readRegion(info, Region{5, 9, 3, 30, 26, 34});
    const NlmParams params = smallParams(900.0);
    NlmFastOptions options;
    options.single_precision = false;
    options.block_size = 8;
    const std::vector<float> whole = denoiser::nlmFast(volume, size, params, options);
    for (const Region& r : {Region{0, 0, 0, 30, 26, 34}, Region{3, 5, 7, 11, 13, 17}, Region{29, 25, 33, 1, 1, 1}}) {
        CHECK(denoiser::nlmFastRegion(volume, size, params, options, r) == cut(whole, size, r));
    }
    CHECK_THROWS_AS(denoiser::nlmFastRegion(volume, size, params, options, Region{25, 0, 0, 6, 1, 1}),
                    std::invalid_argument);
}

TEST_CASE("nlmScan, tile by tile, equals filtering the whole scan in memory") {
    // Tiles smaller than the margin, a region touching two faces of the scan
    // and one inside it: the margins must supply the real neighbours, and the
    // scan's faces must be repeated as nlmFast() does.
    const ScanInfo source = denoiser::openScan("tests/data/Sample2_5mu_c64");
    const std::vector<float> whole_in = denoiser::readVolume(source);
    const NlmParams params = smallParams(900.0);
    NlmFastOptions options;
    options.single_precision = false;
    const std::vector<float> whole = denoiser::nlmFast(whole_in, source.size, params, options);

    const std::string folder = "build/test_tmp/nlmscan";
    std::filesystem::create_directories(folder);
    for (const Region& region : {Region{0, 40, 50, 23, 24, 14}, Region{17, 11, 20, 20, 15, 18}}) {
        const ScanInfo written = denoiser::nlmScan(source, region, params, options, Region{0, 0, 0, 7, 9, 4},
                                                   folder + "/nlm.vol");
        const std::vector<float> got = denoiser::readVolume(written);
        std::vector<float> expected = cut(whole, source.size, region);
        for (float& v : expected) {
            v = std::round(v);  // stored as 16-bit
        }
        CHECK(got == expected);
    }
    CHECK_THROWS_AS(denoiser::nlmScan(source, Region{0, 0, 0, 8, 8, 8}, params, options, Region{0, 0, 0, 0, 4, 4},
                                      folder + "/bad.vol"),
                    std::invalid_argument);
}
