// Tests of the classification into air, epoxy and glass
// (include/classification.hpp).
//
// Files are written into build/test_tmp/classification/. The tests run from
// the repository root (make test does this).

#include "doctest/doctest.h"

#include "classification.hpp"
#include "scan_writer.hpp"

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

using denoiser::AnalysisRegion;
using denoiser::Axis;
using denoiser::Label;
using denoiser::Levels;
using denoiser::LocalLevels;
using denoiser::ScanInfo;
using denoiser::VolumeSize;

namespace {

/// A calibration table as calibrationCsv() writes it: 2 slabs (slices 0-9
/// and 10-19) times 2 rings (0-10, 10-20). Ring 1 is 100 above ring 0,
/// slab 1 is 1000 above slab 0; a bore-air line is skipped by the reader.
const char* kTable =
    "kind,first_slice,last_slice,r_inner,r_outer,voxels,epoxy,glass,air,noise,noise_pairs,ratio\n"
    "cell,0,9,0.0,10.0,500,200.0,400.0,100.0,50.0,10,3.0\r\n"
    "cell,0,9,10.0,20.0,900,300.0,500.0,200.0,50.0,10,3.0\n"
    "cell,10,19,0.0,10.0,500,1200.0,1400.0,1100.0,50.0,10,3.0\n"
    "cell,10,19,10.0,20.0,900,1300.0,1500.0,1200.0,70.0,10,3.0\n"
    "bore_air,0,9,0,,100,,,90.0,40.0,,3.0\n";

void checkLevels(const Levels& l, double air, double epoxy, double glass, double noise = 50.0) {
    CHECK(l.air == doctest::Approx(air));
    CHECK(l.epoxy == doctest::Approx(epoxy));
    CHECK(l.glass == doctest::Approx(glass));
    CHECK(l.noise == doctest::Approx(noise));
}

}  // namespace

TEST_CASE("Local levels: read from the calibration table, interpolated between cell centres") {
    const std::vector<denoiser::LevelCell> cells = denoiser::parseLevelCells(kTable, "table");
    REQUIRE(cells.size() == 4);
    CHECK(cells[3].first_slice == 10);
    CHECK(cells[3].r_outer == 20.0);
    const LocalLevels levels(cells);
    // At the cell centres (slices 4.5 and 14.5, radii 5 and 15) the cells' own levels.
    checkLevels(levels.at(4.5, 5.0), 100, 200, 400);
    checkLevels(levels.at(14.5, 15.0), 1200, 1300, 1500, 70.0);
    // Halfway between all four centres: their mean.
    checkLevels(levels.at(9.5, 10.0), 650, 750, 950, 55.0);
    // Beyond the outermost centres the levels are held.
    checkLevels(levels.at(-5.0, 100.0), 200, 300, 500);
    checkLevels(levels.at(30.0, 100.0), 1200, 1300, 1500, 70.0);
    checkLevels(levels.at(30.0, 0.0), 1100, 1200, 1400);

    // A missing cell or one without levels takes those of the nearest ring;
    // a slab without any levels, two cells in one place and a header without
    // the levels are refused.
    std::vector<denoiser::LevelCell> three(cells.begin(), cells.begin() + 3);
    checkLevels(LocalLevels{three}.at(14.5, 15.0), 1100, 1200, 1400);
    std::vector<denoiser::LevelCell> missing = cells;
    missing[0].peaks.epoxy_found = false;
    checkLevels(LocalLevels{missing}.at(4.5, 5.0), 200, 300, 500);
    missing[1].peaks.epoxy_found = false;
    CHECK_THROWS_AS(LocalLevels{missing}, std::invalid_argument);
    std::vector<denoiser::LevelCell> twice = cells;
    twice.push_back(cells[0]);
    CHECK_THROWS_AS(LocalLevels{twice}, std::invalid_argument);
    CHECK_THROWS_AS(denoiser::parseLevelCells("kind,first_slice\ncell,0\n", "t"), std::invalid_argument);
    CHECK_THROWS_AS(denoiser::parseLevelCells(
                        "kind,first_slice,last_slice,r_inner,r_outer,voxels,epoxy,glass,air,noise\n"
                        "cell,0,9,0,10,5,x,400,100,50\n",
                        "t"),
                    std::invalid_argument);

    // Sectors around the axis: two of 180 degrees, centres at 90 and 270;
    // between them the levels are interpolated all the way round.
    std::vector<denoiser::LevelCell> halves;
    for (const double a : {0.0, 180.0}) {
        denoiser::LevelCell c = cells[0];
        c.a_inner = a;
        c.a_outer = a + 180.0;
        c.peaks.epoxy = a == 0.0 ? 200.0 : 600.0;
        halves.push_back(c);
    }
    const LocalLevels round(halves);
    CHECK(round.at(4.5, 5.0, 90.0).epoxy == doctest::Approx(200.0));
    CHECK(round.at(4.5, 5.0, 270.0).epoxy == doctest::Approx(600.0));
    CHECK(round.at(4.5, 5.0, 135.0).epoxy == doctest::Approx(300.0));
    CHECK(round.at(4.5, 5.0, 0.0).epoxy == doctest::Approx(400.0));
    CHECK(round.at(4.5, 5.0, 315.0).epoxy == doctest::Approx(500.0));
    CHECK(round.at(4.5, 5.0, 45.0).epoxy == doctest::Approx(300.0));
    CHECK(round.sectorIndex(179.9) == 0);
    CHECK(round.sectorIndex(180.0) == 1);
    CHECK(denoiser::angleAround(0.0, -1.0) == doctest::Approx(270.0));
    const std::vector<denoiser::LevelCell> read_back = denoiser::parseLevelCells(
        "kind,first_slice,last_slice,r_inner,r_outer,a_inner,a_outer,voxels,epoxy,glass,air,noise\n"
        "cell,0,9,0,10,180,360,5,200,400,100,50\n",
        "t");
    CHECK(read_back[0].a_inner == 180.0);
    CHECK(read_back[0].a_outer == 360.0);

    // The thresholds lie halfway between the levels.
    const Levels l{100.0, 200.0, 400.0};
    CHECK(denoiser::classifyValue(300.0, l) == Label::kGlass);
    CHECK(denoiser::classifyValue(299.9, l) == Label::kEpoxy);
    CHECK(denoiser::classifyValue(150.0, l) == Label::kEpoxy);
    CHECK(denoiser::classifyValue(149.9, l) == Label::kAir);
}

TEST_CASE("classify: counts per cell and the label volume, for a whole scan and for a box of it") {
    // Levels air 100, epoxy 200, glass 400 everywhere; voxel values cycle
    // through the three, so every voxel's label is known.
    const VolumeSize size{40, 40, 20};
    AnalysisRegion region;
    region.first_slice = 2;
    region.last_slice = 17;
    region.rod = Axis{20.0, 20.0, 0.1, 0.0};  // tilted, so the region moves with z
    region.rod_radius = 20.0;
    region.surface_band = 2.0;
    region.bore = Axis{20.0, 20.0, 0.0, 0.0};
    region.bore_exclusion_radius = 4.0;
    std::vector<denoiser::LevelCell> cells;
    for (const auto& slab : {std::pair<int, int>{2, 9}, std::pair<int, int>{10, 17}}) {
        for (const double r : {0.0, 9.0}) {
            denoiser::LevelCell c;
            c.first_slice = slab.first;
            c.last_slice = slab.second;
            c.r_inner = r;
            c.r_outer = r + 9.0;
            c.peaks = {200.0, 400.0, true, true};
            c.air = 100.0;
            cells.push_back(c);
        }
    }
    const float value[3] = {100.0f, 200.0f, 400.0f};
    const auto labelAt = [](int x, int y, int z) { return 1 + (x + 2 * y + z) % 3; };
    std::vector<float> volume(static_cast<std::size_t>(size.width) * size.height * size.depth);
    for (int z = 0; z < size.depth; ++z) {
        for (int y = 0; y < size.height; ++y) {
            for (int x = 0; x < size.width; ++x) {
                volume[(static_cast<std::size_t>(z) * size.height + y) * size.width + x] =
                    value[labelAt(x, y, z) - 1];
            }
        }
    }
    const std::string folder = "build/test_tmp/classification";
    std::filesystem::create_directories(folder);
    ScanInfo scan;
    scan.volume_path = folder + "/scan.vol";
    scan.size = size;
    denoiser::writeVolume(scan, volume);

    // The box x 5-34, y 10-29, all slices, as a scan of its own.
    const int box[3] = {5, 10, 0};
    const VolumeSize box_size{30, 20, 20};
    std::vector<float> box_values;
    for (int z = 0; z < box_size.depth; ++z) {
        for (int y = 0; y < box_size.height; ++y) {
            for (int x = 0; x < box_size.width; ++x) {
                box_values.push_back(value[labelAt(x + box[0], y + box[1], z) - 1]);
            }
        }
    }
    ScanInfo part = scan;
    part.volume_path = folder + "/box.vol";
    part.size = box_size;
    denoiser::writeVolume(part, box_values);

    const int whole[3] = {0, 0, 0};
    for (const bool is_box : {false, true}) {
        CAPTURE(is_box);
        const ScanInfo& in = is_box ? part : scan;
        const int* origin = is_box ? box : whole;
        const std::string labels_path = folder + (is_box ? "/box_labels.vol" : "/labels.vol");
        const denoiser::Classification c = denoiser::classify(in, origin, region, cells, labels_path);

        // Expected: every voxel of the region within the scan, its label and cell.
        std::int64_t expected[4][4] = {};  // cell, label
        std::vector<float> expected_labels(static_cast<std::size_t>(in.size.width) * in.size.height *
                                           in.size.depth, 0.0f);
        for (int z = 0; z < in.size.depth; ++z) {
            for (int y = 0; y < in.size.height; ++y) {
                for (int x = 0; x < in.size.width; ++x) {
                    const int gx = x + origin[0], gy = y + origin[1], gz = z + origin[2];
                    if (!denoiser::inAnalysisRegion(region, gx, gy, gz)) {
                        continue;
                    }
                    const double r = std::hypot(gx - (20.0 + 0.1 * gz), gy - 20.0);
                    const int cell = (gz >= 10 ? 2 : 0) + (r >= 9.0 ? 1 : 0);
                    ++expected[cell][labelAt(gx, gy, gz)];
                    expected_labels[(static_cast<std::size_t>(z) * in.size.height + y) * in.size.width + x] =
                        static_cast<float>(labelAt(gx, gy, gz));
                }
            }
        }
        REQUIRE(c.cells.size() == 4);
        std::int64_t total = 0;
        for (int i = 0; i < 4; ++i) {
            CHECK(c.cells[i].air == expected[i][1]);
            CHECK(c.cells[i].epoxy == expected[i][2]);
            CHECK(c.cells[i].glass == expected[i][3]);
            total += c.cells[i].voxels();
        }
        CHECK(total > 100);
        if (is_box) {
            CHECK(total < denoiser::analysisRegionVoxels(region, size));
        } else {
            CHECK(total == denoiser::analysisRegionVoxels(region, size));
        }
        const ScanInfo labels = denoiser::openScan(labels_path);
        CHECK(labels.sample_type == denoiser::SampleType::kUInt8);
        CHECK(denoiser::readVolume(labels) == expected_labels);
    }

    const std::string csv = denoiser::classificationCsv(denoiser::classify(scan, whole, region, cells, ""));
    CHECK(csv.rfind("kind,first_slice,last_slice,r_inner,r_outer,a_inner,a_outer,voxels,air,epoxy,glass,"
                    "glass_share,air_share\n",
                    0) == 0);
    CHECK(csv.find("\ntotal,,,,,,,") != std::string::npos);
}
