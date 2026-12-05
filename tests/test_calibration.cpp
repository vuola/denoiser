// Tests of the calibration from the materials (include/calibration.hpp).
//
// Files are written into build/test_tmp/calibration/. The tests run from the
// repository root (make test does this).

#include "doctest/doctest.h"

#include "calibration.hpp"
#include "scan_writer.hpp"

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

using denoiser::AnalysisRegion;
using denoiser::Axis;
using denoiser::CalibrationSettings;
using denoiser::ScanInfo;
using denoiser::VolumeSize;

namespace {

const double kPi = 3.14159265358979323846;

/// Histogram of a mix of two normal distributions, `scale` values in all.
std::vector<std::int64_t> twoPeaks(double m1, double w1, double m2, double w2, double sd, double bin,
                                   double scale) {
    std::vector<std::int64_t> counts(static_cast<std::size_t>(65536 / bin), 0);
    for (std::size_t i = 0; i < counts.size(); ++i) {
        const double v = (i + 0.5) * bin;
        const double g1 = std::exp(-0.5 * (v - m1) * (v - m1) / (sd * sd));
        const double g2 = std::exp(-0.5 * (v - m2) * (v - m2) / (sd * sd));
        counts[i] = std::llround(scale * bin / (sd * std::sqrt(2 * kPi)) * (w1 * g1 + w2 * g2));
    }
    return counts;
}

/// Deterministic noise, close to normal with standard deviation 1.
class Noise {
public:
    double next() {
        double sum = 0.0;
        for (int i = 0; i < 12; ++i) {
            state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
            sum += static_cast<double>(state_ >> 11) / 9007199254740992.0;
        }
        return sum - 6.0;
    }

private:
    std::uint64_t state_ = 12345;
};

}  // namespace

TEST_CASE("findMaterialPeaks: epoxy and glass of a two-peak histogram") {
    CalibrationSettings s;
    const auto h = twoPeaks(15600.0, 0.3, 19300.0, 0.7, 380.0, s.bin, 1e7);
    const denoiser::MaterialPeaks p = denoiser::findMaterialPeaks(h, 0.0, s);
    CHECK(p.glass_found);
    CHECK(p.epoxy_found);
    CHECK(p.glass == doctest::Approx(19300.0).epsilon(0.0003));
    CHECK(p.epoxy == doctest::Approx(15600.0).epsilon(0.0003));

    // A weak epoxy peak below the broad flank of the glass peak, which is
    // higher within the search window.
    const auto weak = twoPeaks(15600.0, 0.15, 19300.0, 0.85, 900.0, s.bin, 1e7);
    const denoiser::MaterialPeaks w = denoiser::findMaterialPeaks(weak, 0.0, s);
    CHECK(w.epoxy_found);
    CHECK(w.epoxy == doctest::Approx(15600.0).epsilon(0.001));

    // One peak only, and epoxy as a mere shoulder of the glass peak: no epoxy.
    const auto one = twoPeaks(15600.0, 0.0, 19300.0, 1.0, 380.0, s.bin, 1e7);
    CHECK_FALSE(denoiser::findMaterialPeaks(one, 0.0, s).epoxy_found);
    const auto shoulder = twoPeaks(18200.0, 0.2, 19300.0, 0.8, 600.0, s.bin, 1e7);
    CHECK_FALSE(denoiser::findMaterialPeaks(shoulder, 0.0, s).epoxy_found);
    // Empty histogram.
    CHECK_FALSE(denoiser::findMaterialPeaks(std::vector<std::int64_t>(100, 0), 0.0, s).glass_found);
}

TEST_CASE("sigmaFromDifferences: sigma of the voxels from the spread of their differences") {
    // Differences of two voxels with independent noise of sigma 900 spread
    // with 900 * sqrt 2.
    const double bin = 10.0;
    std::vector<std::int64_t> counts(4000, 0);
    const double sd = 900.0 * std::sqrt(2.0);
    for (std::size_t i = 0; i < counts.size(); ++i) {
        const double v = -20000.0 + (i + 0.5) * bin;
        counts[i] = std::llround(1e7 * bin / (sd * std::sqrt(2 * kPi)) * std::exp(-0.5 * v * v / (sd * sd)));
    }
    CHECK(denoiser::sigmaFromDifferences(counts, -20000.0, bin) == doctest::Approx(900.0).epsilon(0.002));
    CHECK(denoiser::sigmaFromDifferences(std::vector<std::int64_t>(10, 0), 0.0, bin) == 0.0);
}

TEST_CASE("calibrate: levels per ring, noise, bore-hole air and the air that follows") {
    // A rod whose levels rise by 300 per ring of 14 voxels; glass 3700 above
    // epoxy and epoxy 1200 above air everywhere, so k = 4900 / 1200. The
    // filtered scan has a little noise, the raw scan noise of sigma 500 that
    // differs from slice to slice. In the upper slab the bore hole holds
    // something brighter than air (as in Sample3), so k is measured in the
    // lower slab only.
    const VolumeSize size{100, 100, 24};
    AnalysisRegion region;
    region.first_slice = 2;
    region.last_slice = 17;
    region.rod = Axis{50.0, 50.0, 0.0, 0.0};
    region.rod_radius = 46.0;
    region.surface_band = 4.0;
    region.bore = Axis{50.0, 50.0, 0.0, 0.0};
    region.bore_exclusion_radius = 10.0;
    CalibrationSettings s;
    s.slabs = 2;
    s.ring_width = 14.0;
    s.noise_step = 1;
    s.bore_air_radius = 8.0;
    s.min_voxels = 100;
    s.min_pool_voxels = 20;
    s.ratio_first_slice = 2;
    s.ratio_last_slice = 9;
    s.measured_air = false;  // air from k first; the measured air below

    std::vector<float> filtered(static_cast<std::size_t>(size.width) * size.height * size.depth);
    std::vector<float> raw(filtered.size());
    Noise noise;
    for (int z = 0; z < size.depth; ++z) {
        for (int y = 0; y < size.height; ++y) {
            for (int x = 0; x < size.width; ++x) {
                const double d = std::hypot(x - 50.0, y - 50.0);
                const double offset = 300.0 * std::floor(d / 14.0);
                double level = d >= 46.0 ? 14200.0 : 14400.0;  // air outside, air in the bore hole
                if (d < 9.0 && z >= 10) {
                    level = 14700.0;  // not air
                }
                if (d >= 9.0 && d < 46.0) {
                    // Two thirds glass, epoxy in blocks of 6 x 6 whose rim
                    // next to the glass is 300 brighter (as partial volume
                    // makes it): only the 2 x 2 core of a block is a pool.
                    const bool glass = ((x / 6 + y / 6) % 3) != 0;
                    const bool rim = x % 6 == 0 || x % 6 == 5 || y % 6 == 0 || y % 6 == 5;
                    level = (glass ? 19300.0 : (rim ? 15900.0 : 15600.0)) + offset;
                }
                const std::size_t i = (static_cast<std::size_t>(z) * size.height + y) * size.width + x;
                filtered[i] = static_cast<float>(level + 60.0 * noise.next());
                raw[i] = static_cast<float>(level + 500.0 * noise.next());
            }
        }
    }
    const std::string folder = "build/test_tmp/calibration";
    std::filesystem::create_directories(folder);
    ScanInfo f;
    f.volume_path = folder + "/filtered.vol";
    f.size = size;
    ScanInfo r = f;
    r.volume_path = folder + "/raw.vol";
    denoiser::writeVolume(f, filtered);
    denoiser::writeVolume(r, raw);

    const denoiser::Calibration c = denoiser::calibrate(f, r, region, s);
    REQUIRE(c.cells.size() == 6);  // 2 slabs x 3 rings (0-14, 14-28, 28-42)
    REQUIRE(c.bore.size() == 2);
    CHECK(c.cells[0].first_slice == 2);
    CHECK(c.cells[0].last_slice == 9);
    CHECK(c.cells[3].first_slice == 10);
    CHECK(c.cells[5].last_slice == 17);
    CHECK(c.cells[2].r_outer == 42.0);
    for (const denoiser::LevelCell& cell : c.cells) {
        const double offset = 300.0 * (cell.r_inner / 14.0);
        CHECK(cell.peaks.epoxy_found);
        CHECK(cell.peaks.epoxy == doctest::Approx(15600.0 + offset).epsilon(0.001));  // the pools
        CHECK(cell.epoxy_all == doctest::Approx(15900.0 + offset).epsilon(0.002));    // the rims dominate
        CHECK(cell.pool_voxels > 20);
        CHECK(cell.peaks.glass == doctest::Approx(19300.0 + offset).epsilon(0.001));
        CHECK(cell.noise == doctest::Approx(500.0).epsilon(0.06));
        CHECK(cell.air == doctest::Approx(14400.0 + offset).epsilon(0.002));
    }
    // Without the pools the epoxy level is that of all voxels.
    CalibrationSettings no_pools = s;
    no_pools.pool_radius = 0;
    const denoiser::Calibration c0 = denoiser::calibrate(f, r, region, no_pools);
    CHECK(c0.cells[1].peaks.epoxy == doctest::Approx(15900.0 + 300.0).epsilon(0.002));
    CHECK(c.bore[0].peak == doctest::Approx(14400.0).epsilon(0.001));
    CHECK(c.bore[1].peak == doctest::Approx(14700.0).epsilon(0.001));
    for (const denoiser::BoreAir& air : c.bore) {
        CHECK(air.noise == doctest::Approx(500.0).epsilon(0.1));
    }
    REQUIRE(c.slab_ratio.size() == 2);
    CHECK(c.slab_ratio[0] == doctest::Approx(4900.0 / 1200.0).epsilon(0.01));
    CHECK(c.slab_ratio[1] == doctest::Approx(4600.0 / 900.0).epsilon(0.01));
    CHECK(c.ratio == doctest::Approx(4900.0 / 1200.0).epsilon(0.01));

    // k from both slabs: the median of the two.
    CalibrationSettings all = s;
    all.ratio_first_slice = 0;
    all.ratio_last_slice = 1 << 30;
    const denoiser::Calibration both = denoiser::calibrate(f, r, region, all);
    CHECK(both.ratio == doctest::Approx((4900.0 / 1200.0 + 4600.0 / 900.0) / 2).epsilon(0.01));

    // Air measured: the bore-hole air (14 400, slab 0) on the inside, the
    // air around the rod (14 200) in a band 1-3.5 voxels beyond its surface
    // on the outside, linear in radius in between.
    CalibrationSettings measured = s;
    measured.measured_air = true;
    measured.outside_band_inner = 1.0;
    measured.outside_band_outer = 3.5;
    measured.fov_margin = 0.0;
    const denoiser::Calibration m = denoiser::calibrate(f, r, region, measured);
    CHECK(m.ratio == doctest::Approx(c.ratio));  // still reported
    CHECK(m.inner_air == doctest::Approx(14400.0).epsilon(0.001));
    CHECK(m.inner_radius == doctest::Approx(5.3).epsilon(0.05));
    REQUIRE(m.outside.size() == 2);
    for (const denoiser::OutsideAir& o : m.outside) {
        CHECK(o.peak == doctest::Approx(14200.0).epsilon(0.001));
        CHECK(o.radius > 47.0);
        CHECK(o.radius < 49.5);
        CHECK(o.voxels > 100);
    }
    for (const denoiser::LevelCell& cell : m.cells) {
        const double rc = 0.5 * (cell.r_inner + cell.r_outer);
        const double ro = m.outside[cell.first_slice == 2 ? 0 : 1].radius;
        CHECK(cell.air == doctest::Approx(14400.0 + (m.outside[0].peak - m.inner_air) * (rc - m.inner_radius) /
                                                         (ro - m.inner_radius))
                              .epsilon(0.001));
    }
    CHECK(denoiser::calibrationCsv(m).find("\noutside_air,2,9,") != std::string::npos);
    // With the default band no voxel of this small scan lies outside the rod.
    CalibrationSettings no_band = s;
    no_band.measured_air = true;
    CHECK_THROWS_AS(denoiser::calibrate(f, r, region, no_band), std::invalid_argument);

    // Sectors: the rod material on the side y >= 50 (angles 0-180) made 400
    // brighter; two sectors find both sides, each with its own levels.
    std::vector<float> filtered2 = filtered;
    std::vector<float> raw2 = raw;
    for (int z = 0; z < size.depth; ++z) {
        for (int y = 50; y < size.height; ++y) {
            for (int x = 0; x < size.width; ++x) {
                const double d = std::hypot(x - 50.0, y - 50.0);
                if (d >= 9.0 && d < 46.0) {
                    const std::size_t i = (static_cast<std::size_t>(z) * size.height + y) * size.width + x;
                    filtered2[i] += 400.0f;
                    raw2[i] += 400.0f;
                }
            }
        }
    }
    ScanInfo f2 = f;
    f2.volume_path = folder + "/filtered2.vol";
    ScanInfo r2 = r;
    r2.volume_path = folder + "/raw2.vol";
    denoiser::writeVolume(f2, filtered2);
    denoiser::writeVolume(r2, raw2);
    CalibrationSettings two = s;
    two.sectors = 2;
    const denoiser::Calibration halves = denoiser::calibrate(f2, r2, region, two);
    REQUIRE(halves.cells.size() == 12);  // 2 slabs x 3 rings x 2 sectors
    for (const denoiser::LevelCell& cell : halves.cells) {
        const double offset = 300.0 * (cell.r_inner / 14.0) + (cell.a_inner == 0.0 ? 400.0 : 0.0);
        CHECK(cell.a_outer - cell.a_inner == 180.0);
        CHECK(cell.peaks.epoxy == doctest::Approx(15600.0 + offset).epsilon(0.002));
        CHECK(cell.peaks.glass == doctest::Approx(19300.0 + offset).epsilon(0.001));
        CHECK(cell.air == doctest::Approx(cell.peaks.epoxy - (cell.peaks.glass - cell.peaks.epoxy) /
                                                                 (halves.ratio - 1.0)));
    }
    CHECK(halves.cells[1].a_inner == 180.0);
    CHECK(denoiser::calibrationCsv(halves).rfind(
              "kind,first_slice,last_slice,r_inner,r_outer,a_inner,a_outer,voxels,", 0) == 0);

    // Scans of different sizes, a region beyond the scan, a bad setting.
    ScanInfo small = r;
    small.size.depth = 20;
    CHECK_THROWS_AS(denoiser::calibrate(f, small, region, s), std::invalid_argument);
    AnalysisRegion beyond = region;
    beyond.last_slice = 24;
    CHECK_THROWS_AS(denoiser::calibrate(f, r, beyond, s), std::invalid_argument);
    CalibrationSettings bad = s;
    bad.ring_width = 0.0;
    CHECK_THROWS_AS(denoiser::calibrate(f, r, region, bad), std::invalid_argument);
}
