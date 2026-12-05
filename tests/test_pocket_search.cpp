// Tests of the search for air pockets (include/pocket_search.hpp).
//
// Files are written into build/test_tmp/pockets/. The tests run from the
// repository root (make test does this).

#include "doctest/doctest.h"

#include "pocket_search.hpp"
#include "scan_writer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

using denoiser::AnalysisRegion;
using denoiser::Axis;
using denoiser::ScanInfo;
using denoiser::VolumeSize;

TEST_CASE("findPockets: air pockets found, small and grey dark spots not, volume, shape and border") {
    // Epoxy 1000, air 0, noise 1000 per voxel: a seed needs a 7x7x7 mean
    // below 1000 - 6 * 0.155 * 1000 = 70, so nearly the whole cube must be air.
    const VolumeSize size{60, 60, 40};
    AnalysisRegion region;
    region.first_slice = 5;
    region.last_slice = 34;
    region.rod = Axis{30.0, 30.0, 0.0, 0.0};
    region.rod_radius = 30.0;
    region.surface_band = 2.0;  // inside: distance below 28
    region.bore = Axis{30.0, 30.0, 0.0, 0.0};
    region.bore_exclusion_radius = 4.0;
    denoiser::LevelCell cell;
    cell.first_slice = 5;
    cell.last_slice = 34;
    cell.r_inner = 0.0;
    cell.r_outer = 28.0;
    cell.peaks = {1000.0, 3000.0, true, true};
    cell.air = 0.0;
    cell.noise = 1000.0;
    const std::vector<denoiser::LevelCell> cells{cell};

    std::vector<float> v(static_cast<std::size_t>(size.width) * size.height * size.depth, 1000.0f);
    const auto fill = [&](int x0, int x1, int y0, int y1, int z0, int z1, float value) {
        for (int z = z0; z <= z1; ++z) {
            for (int y = y0; y <= y1; ++y) {
                for (int x = x0; x <= x1; ++x) {
                    v[(static_cast<std::size_t>(z) * size.height + y) * size.width + x] = value;
                }
            }
        }
    };
    fill(5, 12, 35, 40, 5, 34, 3000.0f);     // glass, brighter: never a pocket
    fill(40, 48, 26, 34, 10, 18, 0.0f);      // A: cube of 9, air
    fill(14, 20, 27, 33, 12, 31, 0.0f);      // B: 7 x 7 x 20 along z, air
    fill(26, 34, 49, 57, 12, 20, 0.0f);      // C: cube of 9 at the rod surface band
    fill(30, 33, 40, 43, 20, 23, 0.0f);      // small: 4^3 air, too small for a seed
    fill(26, 34, 10, 18, 20, 28, 600.0f);    // grey: 9^3, only 40 % of the way to air
    const std::string folder = "build/test_tmp/pockets";
    std::filesystem::create_directories(folder);
    ScanInfo scan;
    scan.volume_path = folder + "/scan.vol";
    scan.size = size;
    denoiser::writeVolume(scan, v);

    denoiser::PocketSettings settings;
    settings.volume_limits = {500, 700, 1000};
    const denoiser::PocketSearch search = denoiser::findPockets(scan, region, cells, settings);
    CHECK(search.region_voxels == denoiser::analysisRegionVoxels(region, size));
    REQUIRE(search.pockets.size() == 3);

    // Expected volume: the voxels of the pocket's box whose 3x3x3 mean lies
    // below 500 (edges and corners of a box fall short of it).
    const auto expected = [&](int x0, int x1, int y0, int y1, int z0, int z1) {
        std::int64_t n = 0;
        for (int z = z0; z <= z1; ++z) {
            for (int y = y0; y <= y1; ++y) {
                for (int x = x0; x <= x1; ++x) {
                    double s = 0.0;
                    for (int c = -1; c <= 1; ++c) {
                        for (int b = -1; b <= 1; ++b) {
                            for (int a = -1; a <= 1; ++a) {
                                s += v[(static_cast<std::size_t>(z + c) * size.height + y + b) * size.width + x + a];
                            }
                        }
                    }
                    n += s / 27.0 < 500.0 ? 1 : 0;
                }
            }
        }
        return n;
    };
    const denoiser::Pocket& b = search.pockets[0];  // the largest
    const denoiser::Pocket& a = search.pockets[1];
    const denoiser::Pocket& c = search.pockets[2];
    CHECK(a.voxels == 637);  // 729 less the 92 voxels of its edges and corners
    CHECK(a.voxels == expected(40, 48, 26, 34, 10, 18));
    CHECK(b.voxels == expected(14, 20, 27, 33, 12, 31));
    CHECK(c.voxels == expected(26, 34, 49, 57, 12, 20));
    CHECK(a.seed_voxels == 27);  // 3^3 centres whose 7^3 cube is all air
    CHECK(b.seed_voxels == 14);
    CHECK(a.centre[0] == doctest::Approx(44.0));
    CHECK(a.centre[1] == doctest::Approx(30.0));
    CHECK(a.centre[2] == doctest::Approx(14.0));
    CHECK(a.radius == doctest::Approx(14.0));
    CHECK(b.low[2] == 12);
    CHECK(b.high[2] == 31);
    CHECK(b.high[0] - b.low[0] + 1 == 7);
    CHECK(c.centre[2] == doctest::Approx(16.0));
    for (const denoiser::Pocket* p : {&a, &b, &c}) {
        CHECK(p->mean == doctest::Approx(0.0));
        CHECK(p->epoxy == doctest::Approx(1000.0));
        CHECK(p->air_fraction == doctest::Approx(1.0));
        CHECK(p->significance == doctest::Approx(1000.0 / 155.0));
    }
    CHECK_FALSE(a.near_border);
    CHECK_FALSE(b.near_border);
    CHECK(c.near_border);  // its seeds lie within 3 * sqrt 3 of the surface band

    const std::string summary = denoiser::pocketSummaryCsv(search, settings, 2.5);
    CHECK(summary.find("\n500,") != std::string::npos);
    const std::int64_t all = a.voxels + b.voxels + c.voxels;
    CHECK(summary.find("\n1,3.1,3,1," + std::to_string(all) + ",") != std::string::npos);
    CHECK(summary.find(",1,0," + std::to_string(b.voxels) + ",") != std::string::npos);  // at 700
    CHECK(summary.find("\n1000,31.0,0,0,0,") != std::string::npos);
    CHECK(denoiser::equivalentDiameter(1000) == doctest::Approx(12.407).epsilon(1e-4));
    const std::string list = denoiser::pocketsCsv(search, 2.5);
    CHECK(list.find("\n2,44.0,30.0,14.0,14.0,40,48,26,34,10,18,9,9,9,637,9953,") != std::string::npos);

    // The voxels of the pockets of at least 640 voxels (the largest only),
    // for the darkness and roundness of step 4.6.
    denoiser::PocketSettings keep = settings;
    keep.keep_voxels_min = 640;
    const denoiser::PocketSearch kept = denoiser::findPockets(scan, region, cells, keep);
    REQUIRE(kept.pockets.size() == 3);
    const denoiser::Pocket& largest = kept.pockets[0];
    CHECK(static_cast<std::int64_t>(largest.voxel_list.size()) == largest.voxels);
    CHECK(kept.pockets[1].voxel_list.empty());
    for (const auto& p : largest.voxel_list) {
        for (int k = 0; k < 3; ++k) {
            CHECK(p[k] >= largest.low[k]);
            CHECK(p[k] <= largest.high[k]);
        }
    }
    const std::string voxels = denoiser::pocketVoxelsCsv(kept);
    CHECK(voxels.rfind("id,x,y,z\n1,", 0) == 0);
    CHECK(std::count(voxels.begin(), voxels.end(), '\n') == largest.voxels + 1);

    // The region must fit the scan; settings must be positive.
    AnalysisRegion beyond = region;
    beyond.last_slice = 40;
    CHECK_THROWS_AS(denoiser::findPockets(scan, beyond, cells, settings), std::invalid_argument);
    denoiser::PocketSettings bad = settings;
    bad.seed_sigmas = 0.0;
    CHECK_THROWS_AS(denoiser::findPockets(scan, region, cells, bad), std::invalid_argument);
}
