// Tests of the analysis region (include/analysis_region.hpp).

#include "doctest/doctest.h"

#include "analysis_region.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using denoiser::AnalysisRegion;
using denoiser::Axis;
using denoiser::Span;
using denoiser::VolumeSize;

namespace {

const char* const kText =
    "# a comment\n"
    "slices = 250 2000\r\n"
    "  Bore Axis = 1119.06 1106.69 0.020035 0.007838\n"
    "\n"
    "bore exclusion radius = 260\n"
    "rod axis = 1133.61 1065.17 0.014944 0.005735\n"
    "rod radius = 1038.5\n"
    "surface band = 100\n";

/// Every voxel of a slice checked one by one, as spans.
std::vector<Span> spansByVoxel(const AnalysisRegion& r, const VolumeSize& size, int z) {
    std::vector<Span> out;
    for (int y = 0; y < size.height; ++y) {
        int x = 0;
        while (x < size.width) {
            if (!denoiser::inAnalysisRegion(r, x, y, z)) {
                ++x;
                continue;
            }
            const int begin = x;
            while (x < size.width && denoiser::inAnalysisRegion(r, x, y, z)) {
                ++x;
            }
            out.push_back(Span{y, begin, x});
        }
    }
    return out;
}

bool sameSpans(const std::vector<Span>& a, const std::vector<Span>& b) {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i].y != b[i].y || a[i].x_begin != b[i].x_begin || a[i].x_end != b[i].x_end) {
            return false;
        }
    }
    return true;
}

}  // namespace

TEST_CASE("analysis region file: read, written and read back") {
    const AnalysisRegion r = denoiser::parseAnalysisRegion(kText, "region.txt");
    CHECK(r.first_slice == 250);
    CHECK(r.last_slice == 2000);
    CHECK(r.bore.x0 == 1119.06);
    CHECK(r.bore.dy == 0.007838);
    CHECK(r.bore_exclusion_radius == 260.0);
    CHECK(r.rod.y0 == 1065.17);
    CHECK(r.rod_radius == 1038.5);
    CHECK(r.surface_band == 100.0);

    const AnalysisRegion back =
        denoiser::parseAnalysisRegion(denoiser::analysisRegionText(r), "again");
    CHECK(denoiser::analysisRegionText(back) == denoiser::analysisRegionText(r));
    CHECK(back.rod.dx == r.rod.dx);
    CHECK(back.bore.y0 == r.bore.y0);

    const std::string base = kText;
    const auto refused = [](const std::string& text) {
        CHECK_THROWS_AS(denoiser::parseAnalysisRegion(text, "bad.txt"), std::invalid_argument);
    };
    refused(base + "rod radius = 1000\n");                        // repeated
    refused(base + "colour = 3\n");                               // unknown key
    refused(base + "no equals sign\n");
    refused("slices = 250 2000\n");                               // keys missing
    std::string text = base;
    refused(text.replace(text.find("1038.5"), 6, "big"));        // not a number
    text = base;
    refused(text.replace(text.find("= 100"), 5, "= 100 1"));      // too many numbers
    text = base;
    refused(text.replace(text.find("250 2000"), 8, "250.5 2000")); // slice not whole
    text = base;
    refused(text.replace(text.find("250 2000"), 8, "2000 250"));   // first after last
    text = base;
    refused(text.replace(text.find("= 100"), 5, "= 2000"));       // band wider than rod
    CHECK_THROWS_AS(denoiser::readAnalysisRegion("build/test_tmp/no_such_region.txt"),
                    std::runtime_error);
}

TEST_CASE("analysis region: the test of one voxel") {
    AnalysisRegion r;
    r.first_slice = 2;
    r.last_slice = 5;
    r.bore = Axis{20.0, 20.0, 1.0, 0.0};  // moves one voxel along x per slice
    r.bore_exclusion_radius = 4.0;
    r.rod = Axis{20.0, 20.0, 0.0, 0.0};
    r.rod_radius = 15.0;
    r.surface_band = 5.0;
    // Slice 2: bore centre (22, 20). On its axis: outside; at exactly the
    // exclusion radius: inside.
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 22, 20, 2));
    CHECK(denoiser::inAnalysisRegion(r, 26, 20, 2));
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 25, 20, 2));
    // Slice 5: bore centre (25, 20).
    CHECK(denoiser::inAnalysisRegion(r, 21, 20, 5));
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 22, 20, 5));
    // Exactly at rod radius - band from the rod axis: inside; one further: out.
    CHECK(denoiser::inAnalysisRegion(r, 20, 30, 3));
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 20, 31, 3));
    // Slices outside the limits.
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 20, 30, 1));
    CHECK_FALSE(denoiser::inAnalysisRegion(r, 20, 30, 6));
}

TEST_CASE("analysis region: spans hold exactly the voxels inside") {
    // Tilted axes, a bore hole that reaches the band in some slices, a rod
    // that sticks out of the volume on one side, and fractional centres.
    AnalysisRegion r;
    r.first_slice = 1;
    r.last_slice = 10;
    r.bore = Axis{24.3, 21.7, 0.9, -0.4};
    r.bore_exclusion_radius = 6.5;
    r.rod = Axis{30.2, 24.9, -0.35, 0.25};
    r.rod_radius = 29.3;
    r.surface_band = 4.2;
    const VolumeSize size{50, 44, 12};
    std::int64_t total = 0;
    int split_rows = 0;
    for (int z = 0; z < size.depth; ++z) {
        const std::vector<Span> spans = denoiser::analysisRegionSpans(r, size, z);
        CHECK(sameSpans(spans, spansByVoxel(r, size, z)));
        for (std::size_t i = 0; i < spans.size(); ++i) {
            total += spans[i].x_end - spans[i].x_begin;
            if (i > 0 && spans[i].y == spans[i - 1].y) {
                ++split_rows;
            }
        }
    }
    CHECK(denoiser::analysisRegionSpans(r, size, 0).empty());
    CHECK(denoiser::analysisRegionSpans(r, size, 11).empty());
    CHECK(split_rows > 0);  // the bore hole did split rows
    CHECK(denoiser::analysisRegionVoxels(r, size) == total);
    // A region whose slices go beyond the volume is clipped to it.
    r.last_slice = 40;
    CHECK(denoiser::analysisRegionSpans(r, size, 12).empty());
    CHECK(denoiser::analysisRegionVoxels(r, size) >= total);
}
