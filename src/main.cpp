// denoiser - 3D Non-Local Means denoising of CT scans.
// Derived from the 3D C++ filter by Samuel Väisänen (2024) and, through it,
// from the ImageJ plugin by Pascal Behnel and Thorsten Wagner.
// Licensed under the GNU General Public License v3; see LICENSE.
//
// Command-line entry point: the commands "info" (step 1.1), "crop" and
// "profile" (step 1.3), "noise" (step 1.4), "run" (steps 1.7 and 1.8),
// "region" (step 4.2), "calibrate" (step 4.3), "classify" (step 4.4) and
// "pockets" (step 4.5).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis_region.hpp"
#include "calibration.hpp"
#include "classification.hpp"
#include "nlm_scan.hpp"
#include "pocket_search.hpp"
#include "noise_estimate.hpp"
#include "preprocess.hpp"
#include "radial_profile.hpp"
#include "scan_reader.hpp"
#include "version.hpp"
#include "z_mean.hpp"

namespace {

/// Exit codes of the program.
enum ExitCode {
    kOk = 0,              ///< The command succeeded.
    kUsageError = 1,      ///< Unknown or missing command, or wrong options.
    kFailed = 3,          ///< The command was understood but could not be carried out.
};

/// Distance in z, in voxels, of the differences that give the sigma for
/// scans whose neighbouring voxels have correlated noise. At this distance
/// the correlation has died out in the scans examined (docs/log.md chapter 11).
const int kSigmaDistance = 4;

/**
 * @brief Print the command summary.
 * @param out Stream to print to.
 */
void print_usage(std::ostream& out) {
    out << "denoiser " << denoiser::version()
        << " - 3D Non-Local Means denoising of CT scans\n"
           "\n"
           "Usage:\n"
           "  denoiser info    <scan>                    show what the scan contains\n"
           "  denoiser crop    <scan> <region> --out DIR write a region as a scan of its own\n"
           "  denoiser profile <scan> [options]          brightness against distance from the axis\n"
           "  denoiser noise   <scan> [options]          estimate the noise sigma\n"
           "  denoiser run     <scan> --out DIR [options]    denoise the scan\n"
           "  denoiser region  <scan> --region FILE      voxels in the analysis region\n"
           "  denoiser calibrate <filtered> --raw <scan> --region FILE --out FILE.csv\n"
           "                                             epoxy, glass, air and noise levels\n"
           "  denoiser classify <filtered> --levels FILE.csv --region FILE --out FILE.csv\n"
           "                                             air, epoxy and glass per voxel\n"
           "  denoiser pockets <raw> --levels FILE.csv --region FILE --out FILE.csv\n"
           "                                             air pockets in the raw scan\n"
           "  denoiser --version\n"
           "  denoiser --help\n"
           "\n"
           "<scan> is a scan folder as delivered by the CT lab, its .vgi file or its\n"
           ".vol file. A raw voxel file without a .vgi file is described by hand:\n"
           "  --raw W H D        volume size in voxels (required for such a file)\n"
           "  --type T           u8, u16 (default) or f32\n"
           "  --big-endian       samples are stored highest byte first\n"
           "  --header N         bytes to skip before the first voxel (default 0)\n"
           "\n"
           "crop: <region> is one of\n"
           "  --roi X0 Y0 Z0 W H D   first voxel (counted from 0) and size\n"
           "  --centre-cube N        cube of N voxels in the middle of the scan\n"
           "The result is DIR/<name>.vol and .vgi, <name> being the last part of DIR,\n"
           "and DIR/crop_record.txt with the source and the region.\n"
           "\n"
           "profile: prints a table (CSV) with one line per ring around the axis\n"
           "  --centre X Y       the axis, in voxels (default: middle of the x-y plane)\n"
           "  --ring W           ring width in voxels (default 8)\n"
           "  --slices Z0 N      use N slices from slice Z0 (default: all)\n"
           "  --out FILE         write the table to FILE instead of the screen\n"
           "\n"
           "noise: prints sigma on the working scale 0-255 and in stored units\n"
           "  --roi ... or --centre-cube N   use a region only (default: whole scan)\n"
           "  --slices N         number of slices examined (default 20)\n"
           "  --scale LO HI      stored values mapped to 0 and 255 (default 0 65535;\n"
           "                     0 255 for 8-bit and float scans)\n"
           "  --lags N           largest distance in the table of estimates from\n"
           "                     differences between voxels 1 to N apart (default 6;\n"
           "                     0 leaves the table out)\n"
           "\n"
           "run: filters the scan, or a region of it, and writes DIR/<name>.vol and\n"
           ".vgi and DIR/run_record.txt with every setting\n"
           "  --method M         zmean (default): each voxel becomes the mean of itself\n"
           "                     and R neighbours above and below along z; or nlm\n"
           "  --roi ... or --centre-cube N   filter a region only (default: whole scan)\n"
           "  zmean:  --radius R           neighbours on each side along z (default 8)\n"
           "  nlm:    --sigma S            noise in stored units (default: estimated\n"
           "                               from z differences 4 apart in the region)\n"
           "          --patch PX PY PZ     patch radii (default 0 0 8)\n"
           "          --search SX SY SZ    search radii (default 3 3 30)\n"
           "          --h-factor F         h = F * sigma (default 0.4)\n"
           "          --double             distances in double precision (default single)\n"
           "          --block N            block edge of the filter (default 32)\n"
           "          --tile X Y Z         size of the pieces read at a time\n"
           "                               (default 256 256 64)\n"
           "\n"
           "region: reads an analysis region file (written by run/outlines.py) and\n"
           "prints its limits and how many voxels of the scan lie inside it\n"
           "  --region FILE      the region file (required)\n"
           "\n"
           "calibrate: epoxy and glass levels from the histogram peaks of the filtered\n"
           "scan, noise of the raw scan and the air level that follows, in slabs of\n"
           "slices times rings around the rod axis within the analysis region\n"
           "  --raw <scan>       the raw scan (required)\n"
           "  --region FILE      the analysis region (required)\n"
           "  --out FILE         the table, CSV (required)\n"
           "  --slabs N          number of slabs (default 14)\n"
           "  --ring W           ring width in voxels (default 100)\n"
           "  --sectors N        sectors of equal angle around the rod axis (default 1)\n"
           "  --air measured|ratio   air level from the air in the bore hole and around\n"
           "                     the rod (default), or from epoxy, glass and k\n"
           "  --ratio-slices Z0 Z1   measure the contrast ratio k only in the slabs\n"
           "                     within these slices (default: all)\n"
           "\n"
           "classify: labels every voxel of the analysis region in the filtered scan\n"
           "as air, epoxy or glass, by thresholds halfway between the local levels of\n"
           "the calibration (interpolated between the cells), and counts them per cell\n"
           "  --levels FILE      the calibration table of 'calibrate' (required)\n"
           "  --region FILE      the analysis region (required)\n"
           "  --out FILE         the counts, CSV (required)\n"
           "  --labels FILE.vol  also write a label volume (8-bit: 0 outside the region,\n"
           "                     1 air, 2 epoxy, 3 glass)\n"
           "  --origin X Y Z     where the filtered scan's first voxel lies in the scan,\n"
           "                     for a scan of a box (default 0 0 0)\n"
           "\n"
           "pockets: searches the raw scan for air pockets: seeds where the mean of a\n"
           "7x7x7 cube lies far below the local epoxy level, grown by the voxels whose\n"
           "3x3x3 mean lies below the midpoint between air and epoxy, joined into\n"
           "pockets. Writes the list (largest first), a summary at several volume\n"
           "limits (<out>.summary.csv) and a record (<out>.record.txt)\n"
           "  --levels FILE      the calibration table of 'calibrate' (required)\n"
           "  --region FILE      the analysis region (required)\n"
           "  --out FILE         the list of pockets, CSV (required)\n"
           "  --sigmas S         seed test: noise units below epoxy (default 6)\n"
           "  --noise-factor F   noise of a 7x7x7 mean / noise of one voxel (default 0.155)\n"
           "  --volume-limits V1,V2,...   volume limits of the summary, voxels\n"
           "  --voxels FILE      also write the voxels of the pockets (id,x,y,z)\n"
           "  --voxels-min N     only of pockets of at least N voxels (default 1)\n"
           "                     (default 500,1000,2000,4000,8000,16000,32000,64000)\n";
}

/**
 * @brief Read a number from a command-line word.
 * @tparam Number std::int64_t or double.
 * @param word The word, e.g. "64".
 * @param what What the number is, for the error message.
 * @return The number.
 * @throws std::invalid_argument if the word is not such a number.
 */
template <typename Number>
Number to_number(const std::string& word, const std::string& what) {
    std::istringstream stream(word);
    Number number = 0;
    std::string rest;
    if (!(stream >> number) || (stream >> rest)) {
        throw std::invalid_argument(what + " must be a number, found '" + word + "'");
    }
    return number;
}

/**
 * @brief Read a voxel count or voxel coordinate from a command-line word.
 * @param word The word, e.g. "64".
 * @param what What the number is, for the error message.
 * @param lowest Smallest allowed value (0 for coordinates, 1 for sizes).
 * @return The number, between `lowest` and 1 000 000.
 * @throws std::invalid_argument if the word is not a whole number in range.
 */
int to_voxels(const std::string& word, const std::string& what, int lowest) {
    const std::int64_t number = to_number<std::int64_t>(word, what);
    if (number < lowest || number > 1000000) {
        throw std::invalid_argument(what + " must be between " + std::to_string(lowest) +
                                    " and 1000000, found '" + word + "'");
    }
    return static_cast<int>(number);
}

/**
 * @brief Take an option and its values out of the command-line words.
 *
 * @param words The command-line words; the option and its values are removed.
 * @param name The option, e.g. "--roi".
 * @param count Number of values that follow the option.
 * @param values Receives the values if the option is present.
 * @return true if the option was present.
 * @throws std::invalid_argument if the option is given twice or values are
 *         missing.
 */
bool take_option(std::vector<std::string>& words, const std::string& name, std::size_t count,
                 std::vector<std::string>& values) {
    bool found = false;
    for (std::size_t i = 0; i < words.size();) {
        if (words[i] != name) {
            ++i;
            continue;
        }
        if (found) {
            throw std::invalid_argument(name + " is given twice");
        }
        if (count > 0 && i + count >= words.size()) {
            throw std::invalid_argument(name + " needs " + std::to_string(count) +
                                        (count == 1 ? " value" : " values"));
        }
        values.assign(words.begin() + static_cast<std::ptrdiff_t>(i + 1),
                      words.begin() + static_cast<std::ptrdiff_t>(i + 1 + count));
        words.erase(words.begin() + static_cast<std::ptrdiff_t>(i),
                    words.begin() + static_cast<std::ptrdiff_t>(i + 1 + count));
        found = true;
    }
    return found;
}

/**
 * @brief Open the scan named on the command line.
 *
 * Takes the raw-file options and the scan path out of the words. Without
 * --raw the scan is opened through its .vgi file; with --raw the description
 * is taken from the options. Any word left over is an error, so the caller
 * takes its own options out first.
 *
 * @param words The command-line words after the command's own options were
 *        removed.
 * @return The scan description, checked against the voxel file.
 * @throws std::invalid_argument if the words are not a valid combination.
 * @throws std::runtime_error if the scan cannot be opened.
 */
denoiser::ScanInfo take_scan(std::vector<std::string> words) {
    std::vector<std::string> values;
    denoiser::VolumeSize size;
    const bool raw = take_option(words, "--raw", 3, values);
    if (raw) {
        size.width = to_voxels(values[0], "the width", 1);
        size.height = to_voxels(values[1], "the height", 1);
        size.depth = to_voxels(values[2], "the depth", 1);
    }

    bool raw_option_seen = false;
    denoiser::SampleType type = denoiser::SampleType::kUInt16;
    if (take_option(words, "--type", 1, values)) {
        raw_option_seen = true;
        if (values[0] == "u8") {
            type = denoiser::SampleType::kUInt8;
        } else if (values[0] == "u16") {
            type = denoiser::SampleType::kUInt16;
        } else if (values[0] == "f32") {
            type = denoiser::SampleType::kFloat32;
        } else {
            throw std::invalid_argument("--type must be u8, u16 or f32, found '" + values[0] + "'");
        }
    }
    denoiser::ByteOrder order = denoiser::ByteOrder::kLittleEndian;
    if (take_option(words, "--big-endian", 0, values)) {
        raw_option_seen = true;
        order = denoiser::ByteOrder::kBigEndian;
    }
    std::int64_t header = 0;
    if (take_option(words, "--header", 1, values)) {
        raw_option_seen = true;
        header = to_number<std::int64_t>(values[0], "the header size");
    }

    std::string path;
    for (const std::string& word : words) {
        if (!word.empty() && word[0] == '-') {
            throw std::invalid_argument("unknown option '" + word + "'");
        }
        if (!path.empty()) {
            throw std::invalid_argument("more than one scan given: '" + path + "' and '" + word + "'");
        }
        path = word;
    }
    if (path.empty()) {
        throw std::invalid_argument("no scan given");
    }
    if (!raw) {
        if (raw_option_seen) {
            throw std::invalid_argument("--type, --big-endian and --header need --raw W H D");
        }
        return denoiser::openScan(path);
    }
    return denoiser::describeRaw(path, size, type, order, header);
}

/**
 * @brief Take the region options out of the command-line words.
 *
 * @param words The command-line words; --roi or --centre-cube and their
 *        values are removed.
 * @param roi Receives the six values of --roi if it is present.
 * @param cube Receives the value of --centre-cube if it is present.
 * @return true if a region was given.
 * @throws std::invalid_argument if both options are given.
 */
bool take_region_options(std::vector<std::string>& words, std::vector<std::string>& roi,
                         std::vector<std::string>& cube) {
    const bool has_roi = take_option(words, "--roi", 6, roi);
    const bool has_cube = take_option(words, "--centre-cube", 1, cube);
    if (has_roi && has_cube) {
        throw std::invalid_argument("give the region with either --roi or --centre-cube");
    }
    if (!has_roi) {
        roi.clear();
    }
    if (!has_cube) {
        cube.clear();
    }
    return has_roi || has_cube;
}

/**
 * @brief Turn the region options into a region of a scan.
 *
 * @param roi The six values of --roi, or empty.
 * @param cube The value of --centre-cube, or empty.
 * @param size Size of the scan.
 * @return The region; the whole scan if both are empty.
 * @throws std::invalid_argument if the region does not fit the scan.
 */
denoiser::Region to_region(const std::vector<std::string>& roi,
                           const std::vector<std::string>& cube,
                           const denoiser::VolumeSize& size) {
    if (!cube.empty()) {
        return denoiser::centredCube(size, to_voxels(cube[0], "the cube size", 1));
    }
    if (roi.empty()) {
        return denoiser::wholeVolume(size);
    }
    const denoiser::Region region{to_voxels(roi[0], "X0", 0), to_voxels(roi[1], "Y0", 0),
                                  to_voxels(roi[2], "Z0", 0), to_voxels(roi[3], "W", 1),
                                  to_voxels(roi[4], "H", 1),  to_voxels(roi[5], "D", 1)};
    if (!denoiser::regionFits(region, size)) {
        throw std::invalid_argument("the region does not fit the scan of " +
                                    std::to_string(size.width) + " x " +
                                    std::to_string(size.height) + " x " +
                                    std::to_string(size.depth) + " voxels");
    }
    return region;
}

/**
 * @brief Print the description of a scan.
 * @param out Stream to print to.
 * @param info The scan description.
 */
void print_description(std::ostream& out, const denoiser::ScanInfo& info) {
    const bool little = info.byte_order == denoiser::ByteOrder::kLittleEndian;
    out << "Voxel file:   " << info.volume_path << "\n"
        << "Size:         " << info.size.width << " x " << info.size.height << " x "
        << info.size.depth << " voxels (" << denoiser::voxelCount(info.size) << ")\n"
        << "Sample type:  " << denoiser::sampleTypeName(info.sample_type);
    if (info.sample_type != denoiser::SampleType::kUInt8) {
        out << ", " << (little ? "little-endian" : "big-endian");
    }
    out << "\nHeader:       " << info.header_bytes << " bytes\n"
        << "Voxel size:   ";
    if (info.voxel_size[0] > 0.0) {
        out << info.voxel_size[0] << " x " << info.voxel_size[1] << " x " << info.voxel_size[2]
            << " " << info.unit << "\n";
    } else {
        out << "not stated\n";
    }
}

/**
 * @brief The command "info": print what a scan contains.
 *
 * Prints the description, confirms the file size and prints the value
 * statistics of the whole volume, including how many voxels sit at the ends
 * of the storable range.
 *
 * @param words The command-line words after "info".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line.
 * @throws std::runtime_error if the scan cannot be read.
 */
int run_info(const std::vector<std::string>& words) {
    const denoiser::ScanInfo info = take_scan(words);
    print_description(std::cout, info);
    std::cout << "File size:    " << denoiser::expectedFileSize(info) << " bytes, as expected\n";

    const denoiser::ScanStatistics stats = denoiser::scanStatistics(info);
    std::cout << std::setprecision(8)
              << "Minimum:      " << stats.minimum << "\n"
              << "Maximum:      " << stats.maximum << "\n"
              << "Mean:         " << stats.mean << "\n"
              << "Std. dev.:    " << stats.std_dev << "\n";
    if (info.sample_type == denoiser::SampleType::kFloat32) {
        std::cout << "NaN or Inf:   " << stats.non_finite << " voxels\n";
    } else {
        const double percent = 100.0 / static_cast<double>(stats.voxels);
        const int top = info.sample_type == denoiser::SampleType::kUInt8 ? 255 : 65535;
        std::cout << std::setprecision(3)
                  << "At 0:         " << stats.at_low_limit << " voxels ("
                  << static_cast<double>(stats.at_low_limit) * percent << " %)\n"
                  << "At " << std::left << std::setw(11) << (std::to_string(top) + ":")
                  << stats.at_high_limit << " voxels ("
                  << static_cast<double>(stats.at_high_limit) * percent << " %)\n";
    }
    return kOk;
}

/**
 * @brief The command "crop": write a region of a scan as a scan of its own.
 *
 * Writes DIR/<name>.vol, DIR/<name>.vgi and DIR/crop_record.txt, where
 * <name> is the last part of DIR. The record states the source and the
 * region, so that the crop can be placed back into the source's voxel grid.
 *
 * @param words The command-line words after "crop".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line.
 * @throws std::runtime_error if a file cannot be read or written.
 */
/**
 * @brief Create the output folder DIR and return DIR/<name>, <name> being
 *        the last part of DIR, without extension.
 * @param out The folder given with --out.
 * @return The path of the output files without extension.
 * @throws std::invalid_argument if DIR has no usable name.
 * @throws std::runtime_error if the folder cannot be created.
 */
std::filesystem::path output_folder(const std::string& out) {
    namespace fs = std::filesystem;
    const fs::path folder = fs::path(out).lexically_normal();
    fs::path name = folder.filename();
    if (name.empty()) {
        name = folder.parent_path().filename();  // DIR was given with a trailing slash
    }
    if (name.empty() || name == "." || name == "..") {
        throw std::invalid_argument("--out needs a folder name, found '" + out + "'");
    }
    std::error_code error;
    fs::create_directories(folder, error);
    if (error) {
        throw std::runtime_error(out + ": cannot create the folder (" + error.message() + ")");
    }
    return folder / name;
}

int run_crop(std::vector<std::string> words) {
    std::vector<std::string> roi;
    std::vector<std::string> cube;
    std::vector<std::string> out;
    const bool has_region = take_region_options(words, roi, cube);
    if (!take_option(words, "--out", 1, out)) {
        throw std::invalid_argument("--out DIR is required");
    }
    if (!has_region) {
        throw std::invalid_argument("give the region with either --roi or --centre-cube");
    }
    const denoiser::ScanInfo source = take_scan(words);
    const denoiser::Region region = to_region(roi, cube, source.size);

    const std::filesystem::path stem = output_folder(out[0]);
    const std::string volume_path = stem.generic_string() + ".vol";
    const denoiser::ScanInfo result = denoiser::cropScan(source, region, volume_path);

    const std::string record_path = (stem.parent_path() / "crop_record.txt").generic_string();
    std::ofstream record(record_path, std::ios::binary);
    record << "denoiser " << denoiser::version() << " crop\n"
           << "source = " << source.volume_path << "\n"
           << "source size = " << source.size.width << " " << source.size.height << " "
           << source.size.depth << "\n"
           << "first voxel (x y z, counted from 0) = " << region.x0 << " " << region.y0 << " "
           << region.z0 << "\n"
           << "size (x y z) = " << region.width << " " << region.height << " " << region.depth << "\n";
    if (!record) {
        throw std::runtime_error(record_path + ": cannot write the record");
    }

    print_description(std::cout, result);
    std::cout << "First voxel:  " << region.x0 << " " << region.y0 << " " << region.z0
              << " of the source\n";
    return kOk;
}

/**
 * @brief The command "profile": brightness against distance from the axis.
 *
 * Prints one CSV line per ring: radii, voxel count, mean, 10th, 50th and
 * 90th percentile, and the number of voxels at either end of the value
 * range.
 *
 * @param words The command-line words after "profile".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line.
 * @throws std::runtime_error if a file cannot be read or written.
 */
int run_profile(std::vector<std::string> words) {
    std::vector<std::string> centre;
    std::vector<std::string> ring;
    std::vector<std::string> slices;
    std::vector<std::string> out;
    const bool has_centre = take_option(words, "--centre", 2, centre);
    const bool has_ring = take_option(words, "--ring", 1, ring);
    const bool has_slices = take_option(words, "--slices", 2, slices);
    const bool has_out = take_option(words, "--out", 1, out);
    const denoiser::ScanInfo info = take_scan(words);

    denoiser::ProfileSettings settings = denoiser::defaultProfileSettings(info);
    if (has_centre) {
        settings.centre_x = to_number<double>(centre[0], "the centre's x");
        settings.centre_y = to_number<double>(centre[1], "the centre's y");
    }
    if (has_ring) {
        settings.ring_width = to_number<double>(ring[0], "the ring width");
    }
    if (has_slices) {
        settings.z0 = to_voxels(slices[0], "the first slice", 0);
        settings.depth = to_voxels(slices[1], "the number of slices", 1);
    }

    const std::vector<denoiser::RadialRing> rings = denoiser::radialProfile(info, settings);

    std::ofstream file;
    if (has_out) {
        file.open(out[0], std::ios::binary);
        if (!file) {
            throw std::runtime_error(out[0] + ": cannot write the table");
        }
    }
    std::ostream& table = has_out ? file : std::cout;
    table << "r_inner,r_outer,voxels,mean,p10,p50,p90,at_low,at_high\n" << std::setprecision(8);
    for (const denoiser::RadialRing& r : rings) {
        table << r.r_inner << "," << r.r_outer << "," << r.voxels << "," << r.mean << "," << r.p10
              << "," << r.p50 << "," << r.p90 << "," << r.at_low << "," << r.at_high << "\n";
    }
    if (has_out) {
        file.flush();
        if (!file) {
            throw std::runtime_error(out[0] + ": cannot write the table");
        }
        std::cout << rings.size() << " rings written to " << out[0] << "\n";
    }
    return kOk;
}

/**
 * @brief The command "noise": estimate the noise sigma of a scan.
 *
 * Prints the six estimators of noise_estimate.hpp, summarised over the
 * examined slices, on the working scale 0-255, then the estimate from
 * differences between voxels 1 to N apart along each axis, and last the
 * sigma values in working-scale and stored units: the earlier method, z
 * neighbours, and z differences kSigmaDistance voxels apart. The last one
 * is the value to use when the noise of neighbouring voxels is correlated
 * (docs/log.md chapter 11).
 *
 * @param words The command-line words after "noise".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line.
 * @throws std::runtime_error if the scan cannot be read.
 */
int run_noise(std::vector<std::string> words) {
    std::vector<std::string> roi;
    std::vector<std::string> cube;
    std::vector<std::string> slices_words;
    std::vector<std::string> scale;
    std::vector<std::string> lags_words;
    take_region_options(words, roi, cube);
    const bool has_slices = take_option(words, "--slices", 1, slices_words);
    const bool has_scale = take_option(words, "--scale", 2, scale);
    const bool has_lags = take_option(words, "--lags", 1, lags_words);
    const denoiser::ScanInfo info = take_scan(words);
    const denoiser::Region region = to_region(roi, cube, info.size);

    const int slices = has_slices ? to_voxels(slices_words[0], "the number of slices", 1) : 20;
    denoiser::IntensityMap map = denoiser::defaultMap(info.sample_type);
    if (has_scale) {
        map.low = to_number<double>(scale[0], "the lower end of the scale");
        map.high = to_number<double>(scale[1], "the upper end of the scale");
        denoiser::checkMap(map);
    }
    // A difference of one stored unit is this much on the working scale.
    const double to_work = 255.0 / (map.high - map.low);

    const denoiser::NoiseEstimate estimate = denoiser::estimateNoise(info, region, slices);

    std::cout << "Voxel file:   " << info.volume_path << "\n"
              << "Region:       first voxel " << region.x0 << " " << region.y0 << " " << region.z0
              << ", size " << region.width << " x " << region.height << " x " << region.depth
              << "\n"
              << "Slices:       " << estimate.slices.size() << ", from " << estimate.slices.front()
              << " to " << estimate.slices.back() << "\n"
              << "Scale:        " << map.low << " ... " << map.high << " stored -> 0 ... 255\n\n"
              << "Estimator      median     mean       Q1       Q3   (working scale)\n";
    const auto line = [to_work](const char* name, const denoiser::NoiseSummary& s) {
        std::cout << std::left << std::setw(12) << name << std::right << std::fixed
                  << std::setprecision(3);
        if (s.count == 0) {
            std::cout << "   (needs a next slice)\n";
            return;
        }
        std::cout << std::setw(9) << s.median * to_work << std::setw(9) << s.mean * to_work
                  << std::setw(9) << s.q1 * to_work << std::setw(9) << s.q3 * to_work << "\n";
    };
    line("std_dev", estimate.std_dev);
    line("mad", estimate.mad);
    line("diff", estimate.diff);
    line("resid", estimate.resid);
    line("zdiff", estimate.zdiff);
    line("zdiff_robust", estimate.zdiff_robust);

    // Table by distance. The region's depth limits the largest distance.
    int max_lag = has_lags ? to_voxels(lags_words[0], "the largest distance", 0) : 6;
    max_lag = std::min(max_lag, region.depth - 1);
    std::vector<denoiser::LagSigma> lags;
    if (max_lag >= 1) {
        lags = denoiser::differenceByLag(info, region, slices, max_lag);
        std::cout << "\nSigma from differences between voxels a distance apart (working scale)\n"
                  << "distance        x        y        z\n";
        const auto cell = [to_work](double value) {
            if (std::isnan(value)) {
                std::cout << std::setw(9) << "-";
            } else {
                std::cout << std::setw(9) << value * to_work;
            }
        };
        for (const denoiser::LagSigma& l : lags) {
            std::cout << std::setw(8) << l.lag;
            cell(l.x);
            cell(l.y);
            cell(l.z);
            std::cout << "\n";
        }
    }

    std::cout << "\nSigma, earlier method (diff and resid): " << std::setw(8)
              << estimate.recommended * to_work << "   (" << estimate.recommended
              << " stored units)\n";
    if (estimate.zdiff_robust.count > 0) {
        std::cout << "Sigma, z neighbours (zdiff_robust):     " << std::setw(8)
                  << estimate.zdiff_robust.median * to_work << "   ("
                  << estimate.zdiff_robust.median << " stored units)\n";
    }
    if (static_cast<int>(lags.size()) >= kSigmaDistance) {
        const double sigma = lags[static_cast<std::size_t>(kSigmaDistance - 1)].z;
        std::cout << "Sigma, z differences " << kSigmaDistance << " apart:           " << std::setw(8)
                  << sigma * to_work << "   (" << sigma << " stored units)\n";
    }
    return kOk;
}

}  // namespace

/**
 * @brief The command "run": filter a scan, or a region of it, and record
 *        every setting.
 *
 * Writes DIR/<name>.vol, DIR/<name>.vgi and DIR/run_record.txt. The method
 * is the mean along z or Non-Local Means; NLM works on the stored values,
 * with sigma either given or estimated from the region.
 *
 * @param words The command-line words after "run".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line.
 * @throws std::runtime_error if a file cannot be read or written.
 */
int run_run(std::vector<std::string> words) {
    std::string command_line = "denoiser run";
    for (const std::string& word : words) {
        command_line += " " + word;
    }
    std::vector<std::string> roi, cube, out, method_word, radius_word, sigma_word, patch, search,
        h_word, block_word, tile_word, flag;
    take_region_options(words, roi, cube);
    if (!take_option(words, "--out", 1, out)) {
        throw std::invalid_argument("--out DIR is required");
    }
    const bool has_method = take_option(words, "--method", 1, method_word);
    const bool has_radius = take_option(words, "--radius", 1, radius_word);
    const bool has_sigma = take_option(words, "--sigma", 1, sigma_word);
    const bool has_patch = take_option(words, "--patch", 3, patch);
    const bool has_search = take_option(words, "--search", 3, search);
    const bool has_h = take_option(words, "--h-factor", 1, h_word);
    const bool has_double = take_option(words, "--double", 0, flag);
    const bool has_block = take_option(words, "--block", 1, block_word);
    const bool has_tile = take_option(words, "--tile", 3, tile_word);
    const std::string method = has_method ? method_word[0] : "zmean";
    if (method != "zmean" && method != "nlm") {
        throw std::invalid_argument("--method must be zmean or nlm");
    }
    const bool nlm_option = has_sigma || has_patch || has_search || has_h || has_double ||
                            has_block || has_tile;
    if (method == "zmean" && nlm_option) {
        throw std::invalid_argument("--sigma, --patch, --search, --h-factor, --double, --block "
                                    "and --tile belong to --method nlm");
    }
    if (method == "nlm" && has_radius) {
        throw std::invalid_argument("--radius belongs to --method zmean");
    }
    const denoiser::ScanInfo source = take_scan(words);
    const denoiser::Region region = to_region(roi, cube, source.size);
    const std::filesystem::path stem = output_folder(out[0]);
    const std::string volume_path = stem.generic_string() + ".vol";

    std::ostringstream settings;
    const auto start = std::chrono::steady_clock::now();
    if (method == "zmean") {
        const int radius = has_radius ? to_voxels(radius_word[0], "the radius", 0) : 8;
        settings << "method = zmean (mean along z)\n"
                 << "radius = " << radius << " (window of " << 2 * radius + 1 << " slices)\n";
        denoiser::meanAlongZScan(source, region, radius, volume_path);
    } else {
        denoiser::NlmParams params;
        const int patch_default[3] = {0, 0, 8};
        const int search_default[3] = {3, 3, 30};
        for (int a = 0; a < 3; ++a) {
            params.patch_radius[a] = has_patch ? to_voxels(patch[a], "a patch radius", 0) : patch_default[a];
            params.search_radius[a] =
                has_search ? to_voxels(search[a], "a search radius", 0) : search_default[a];
        }
        std::string sigma_source = "given";
        if (has_sigma) {
            params.sigma = to_number<double>(sigma_word[0], "sigma");
        } else {
            if (region.depth <= kSigmaDistance) {
                throw std::invalid_argument("the region is too thin to estimate sigma; give --sigma");
            }
            const std::vector<denoiser::LagSigma> lags =
                denoiser::differenceByLag(source, region, 20, kSigmaDistance);
            params.sigma = lags.back().z;
            sigma_source = "estimated from z differences " + std::to_string(kSigmaDistance) +
                           " apart, 20 slices of the region";
        }
        const double h_factor = has_h ? to_number<double>(h_word[0], "the h factor") : 0.4;
        params.h = h_factor * params.sigma;
        denoiser::NlmFastOptions options;
        options.single_precision = !has_double;
        options.block_size = has_block ? to_voxels(block_word[0], "the block size", 1) : 32;
        denoiser::Region tile{0, 0, 0, 256, 256, 64};
        if (has_tile) {
            tile.width = to_voxels(tile_word[0], "the tile width", 1);
            tile.height = to_voxels(tile_word[1], "the tile height", 1);
            tile.depth = to_voxels(tile_word[2], "the tile depth", 1);
        }
        settings << std::setprecision(6) << "method = nlm (Non-Local Means, fast version)\n"
                 << "sigma = " << params.sigma << " stored units (" << sigma_source << ")\n"
                 << "h = " << params.h << " stored units (" << h_factor << " * sigma)\n"
                 << "patch radius (x y z) = " << params.patch_radius[0] << " " << params.patch_radius[1]
                 << " " << params.patch_radius[2] << "\n"
                 << "search radius (x y z) = " << params.search_radius[0] << " "
                 << params.search_radius[1] << " " << params.search_radius[2] << "\n"
                 << "distance = summed over the patch; weight = rational\n"
                 << "precision = " << (options.single_precision ? "single" : "double") << "\n"
                 << "block = " << options.block_size << "\n"
                 << "tile (x y z) = " << tile.width << " " << tile.height << " " << tile.depth << "\n";
        denoiser::nlmScan(source, region, params, options, tile, volume_path);
    }
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const denoiser::ScanInfo result = denoiser::openScan(volume_path);

    const std::string record_path = (stem.parent_path() / "run_record.txt").generic_string();
    std::ofstream record(record_path, std::ios::binary);
    record << "denoiser " << denoiser::version() << " run\n"
           << "command = " << command_line << "\n"
           << "source = " << source.volume_path << "\n"
           << "source size = " << source.size.width << " " << source.size.height << " "
           << source.size.depth << "\n"
           << "first voxel (x y z, counted from 0) = " << region.x0 << " " << region.y0 << " "
           << region.z0 << "\n"
           << "size (x y z) = " << region.width << " " << region.height << " " << region.depth << "\n"
           << settings.str() << "output = " << volume_path << "\n"
           << std::fixed << std::setprecision(1) << "seconds = " << seconds << "\n";
    if (!record) {
        throw std::runtime_error(record_path + ": cannot write the record");
    }

    print_description(std::cout, result);
    std::cout << settings.str() << std::fixed << std::setprecision(1) << "Time:         " << seconds
              << " s\n";
    return kOk;
}

/**
 * @brief The command "region": the analysis region on a scan.
 *
 * Prints the limits of the region, the number of voxels inside it, those of
 * a few slices, and how close the rod surface comes to the border of a
 * slice (a rod that leaves the field of view would be cut).
 *
 * @param words The command-line words after "region".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line or region file.
 * @throws std::runtime_error if a file cannot be read.
 */
int run_region(std::vector<std::string> words) {
    std::vector<std::string> file;
    if (!take_option(words, "--region", 1, file)) {
        throw std::invalid_argument("--region FILE is required");
    }
    const denoiser::ScanInfo info = take_scan(words);
    const denoiser::AnalysisRegion region = denoiser::readAnalysisRegion(file[0]);
    const denoiser::VolumeSize& size = info.size;
    if (region.last_slice >= size.depth) {
        throw std::invalid_argument(file[0] + ": the last slice lies beyond the scan (" +
                                    std::to_string(size.depth) + " slices)");
    }

    // Smallest distance from the rod surface to the border of a slice.
    double margin = 1e300;
    int margin_slice = region.first_slice;
    for (int z = region.first_slice; z <= region.last_slice; ++z) {
        const double x = region.rod.x0 + region.rod.dx * z;
        const double y = region.rod.y0 + region.rod.dy * z;
        const double m = std::min({x, y, size.width - 1 - x, size.height - 1 - y}) - region.rod_radius;
        if (m < margin) {
            margin = m;
            margin_slice = z;
        }
    }
    const std::int64_t total = denoiser::analysisRegionVoxels(region, size);
    const auto slice_voxels = [&](int z) {
        std::int64_t n = 0;
        for (const denoiser::Span& s : denoiser::analysisRegionSpans(region, size, z)) {
            n += s.x_end - s.x_begin;
        }
        return n;
    };
    const int middle = (region.first_slice + region.last_slice) / 2;

    std::cout << "Voxel file:   " << info.volume_path << "\n"
              << "Size:         " << size.width << " x " << size.height << " x " << size.depth << "\n"
              << "Region file:  " << file[0] << "\n"
              << denoiser::analysisRegionText(region) << std::fixed << std::setprecision(1)
              << "Rod surface to slice border: at least " << margin << " voxels (slice "
              << margin_slice << ")\n"
              << "Voxels in the region: " << total << " ("
              << 100.0 * static_cast<double>(total) / static_cast<double>(denoiser::voxelCount(size))
              << " % of the scan)\n"
              << "  slice " << region.first_slice << ": " << slice_voxels(region.first_slice) << "\n"
              << "  slice " << middle << ": " << slice_voxels(middle) << "\n"
              << "  slice " << region.last_slice << ": " << slice_voxels(region.last_slice) << "\n";
    return kOk;
}

/**
 * @brief The command "calibrate": local epoxy, glass and air levels.
 *
 * Writes the table of calibrate() as CSV, a record next to it, and prints
 * a summary.
 *
 * @param words The command-line words after "calibrate".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line or region file.
 * @throws std::runtime_error if a file cannot be read or written.
 */
int run_calibrate(std::vector<std::string> words) {
    std::string command_line = "denoiser calibrate";
    for (const std::string& word : words) {
        command_line += " " + word;
    }
    std::vector<std::string> raw_words, region_words, out, slabs_words, ring_words, ratio_words, sector_words,
        air_words;
    if (!take_option(words, "--raw", 1, raw_words)) {
        throw std::invalid_argument("--raw <scan> is required");
    }
    if (!take_option(words, "--region", 1, region_words)) {
        throw std::invalid_argument("--region FILE is required");
    }
    if (!take_option(words, "--out", 1, out)) {
        throw std::invalid_argument("--out FILE is required");
    }
    denoiser::CalibrationSettings settings;
    if (take_option(words, "--slabs", 1, slabs_words)) {
        settings.slabs = to_voxels(slabs_words[0], "the number of slabs", 1);
    }
    if (take_option(words, "--ring", 1, ring_words)) {
        settings.ring_width = to_voxels(ring_words[0], "the ring width", 1);
    }
    if (take_option(words, "--sectors", 1, sector_words)) {
        settings.sectors = to_voxels(sector_words[0], "the number of sectors", 1);
    }
    if (take_option(words, "--air", 1, air_words)) {
        if (air_words[0] != "measured" && air_words[0] != "ratio") {
            throw std::invalid_argument("--air takes measured or ratio");
        }
        settings.measured_air = air_words[0] == "measured";
    }
    const bool has_ratio = take_option(words, "--ratio-slices", 2, ratio_words);
    if (has_ratio) {
        settings.ratio_first_slice = to_voxels(ratio_words[0], "the first slice for k", 0);
        settings.ratio_last_slice = to_voxels(ratio_words[1], "the last slice for k", 0);
    }
    const denoiser::ScanInfo filtered = take_scan(words);
    const denoiser::ScanInfo raw = denoiser::openScan(raw_words[0]);
    const denoiser::AnalysisRegion region = denoiser::readAnalysisRegion(region_words[0]);

    const auto start = std::chrono::steady_clock::now();
    const denoiser::Calibration c = denoiser::calibrate(filtered, raw, region, settings);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    std::ofstream table(out[0], std::ios::binary);
    table << denoiser::calibrationCsv(c);
    if (!table) {
        throw std::runtime_error(out[0] + ": cannot write the table");
    }
    std::ostringstream air_line;
    air_line << std::fixed << std::setprecision(1);
    if (settings.measured_air) {
        air_line << "air = measured: bore-hole air " << c.inner_air << " at radius " << c.inner_radius
                 << ", air outside the rod " << settings.outside_band_inner << "-" << settings.outside_band_outer
                 << " voxels beyond its surface (field-of-view margin " << settings.fov_margin
                 << "), linear in radius\n";
    } else {
        air_line << "air = epoxy - (glass - epoxy) / (k - 1)\n";
    }
    const std::string air_text = air_line.str();
    const std::string record_path = out[0] + ".record.txt";
    std::ofstream record(record_path, std::ios::binary);
    record << "denoiser " << denoiser::version() << " calibrate\n"
           << "command = " << command_line << "\n"
           << "filtered = " << filtered.volume_path << "\n"
           << "raw = " << raw.volume_path << "\n"
           << "region file = " << region_words[0] << "\n"
           << denoiser::analysisRegionText(region) << "slabs = " << settings.slabs << "\n"
           << "ring width = " << settings.ring_width << "\n"
           << "sectors = " << settings.sectors << "\n"
           << "noise: every " << settings.noise_step << "th slice, z differences " << settings.noise_distance
           << " apart\n"
           << "bore-hole air: within " << settings.bore_air_radius << " voxels of the bore axis\n"
           << "ratio k measured in slices = "
           << (has_ratio ? ratio_words[0] + " " + ratio_words[1] : std::string("all")) << "\n"
           << std::setprecision(5) << "ratio k = " << c.ratio << "\n"
           << air_text
           << std::fixed << std::setprecision(1) << "seconds = " << seconds << "\n";
    if (!record) {
        throw std::runtime_error(record_path + ": cannot write the record");
    }

    std::cout << "Cells:        " << c.cells.size() << " (" << c.bore.size() << " slabs)\n"
              << std::setprecision(4) << "Ratio k:      " << c.ratio << " (glass - air) / (epoxy - air)\n"
              << std::fixed << std::setprecision(1) << "Time:         " << seconds << " s\n"
              << "Table:        " << out[0] << "\n";
    return kOk;
}

/**
 * @brief The command "classify": air, epoxy and glass per voxel.
 *
 * Writes the counts of classify() as CSV, a record next to it, optionally
 * a label volume, and prints a summary.
 *
 * @param words The command-line words after "classify".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line, region file or table.
 * @throws std::runtime_error if a file cannot be read or written.
 */
int run_classify(std::vector<std::string> words) {
    std::string command_line = "denoiser classify";
    for (const std::string& word : words) {
        command_line += " " + word;
    }
    std::vector<std::string> levels_words, region_words, out, labels_words, origin_words;
    if (!take_option(words, "--levels", 1, levels_words)) {
        throw std::invalid_argument("--levels FILE is required");
    }
    if (!take_option(words, "--region", 1, region_words)) {
        throw std::invalid_argument("--region FILE is required");
    }
    if (!take_option(words, "--out", 1, out)) {
        throw std::invalid_argument("--out FILE is required");
    }
    const std::string labels = take_option(words, "--labels", 1, labels_words) ? labels_words[0] : "";
    int origin[3] = {0, 0, 0};
    if (take_option(words, "--origin", 3, origin_words)) {
        origin[0] = to_voxels(origin_words[0], "the origin x", 0);
        origin[1] = to_voxels(origin_words[1], "the origin y", 0);
        origin[2] = to_voxels(origin_words[2], "the origin z", 0);
    }
    const denoiser::ScanInfo filtered = take_scan(words);
    const denoiser::AnalysisRegion region = denoiser::readAnalysisRegion(region_words[0]);
    const std::vector<denoiser::LevelCell> cells = denoiser::readLevelCells(levels_words[0]);

    const auto start = std::chrono::steady_clock::now();
    const denoiser::Classification c = denoiser::classify(filtered, origin, region, cells, labels);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    std::ofstream table(out[0], std::ios::binary);
    table << denoiser::classificationCsv(c);
    if (!table) {
        throw std::runtime_error(out[0] + ": cannot write the table");
    }
    const std::int64_t n = c.voxels();
    const auto share = [n](std::int64_t k) { return n > 0 ? 100.0 * static_cast<double>(k) / n : 0.0; };
    const std::string record_path = out[0] + ".record.txt";
    std::ofstream record(record_path, std::ios::binary);
    record << "denoiser " << denoiser::version() << " classify\n"
           << "command = " << command_line << "\n"
           << "filtered = " << filtered.volume_path << "\n"
           << "origin = " << origin[0] << " " << origin[1] << " " << origin[2] << "\n"
           << "levels = " << levels_words[0] << "\n"
           << "region file = " << region_words[0] << "\n"
           << denoiser::analysisRegionText(region)
           << "thresholds = halfway between air and epoxy, and between epoxy and glass; levels interpolated "
              "between the cell centres\n"
           << "labels = " << (labels.empty() ? std::string("not written") : labels) << "\n"
           << "voxels = " << n << "\n"
           << std::fixed << std::setprecision(2) << "air % = " << share(c.air()) << "\n"
           << "epoxy % = " << share(c.epoxy()) << "\n"
           << "glass % = " << share(c.glass()) << "\n"
           << std::setprecision(1) << "seconds = " << seconds << "\n";
    if (!record) {
        throw std::runtime_error(record_path + ": cannot write the record");
    }

    std::cout << "Voxels:       " << n << "\n"
              << std::fixed << std::setprecision(2) << "Air:          " << share(c.air()) << " %\n"
              << "Epoxy:        " << share(c.epoxy()) << " %\n"
              << "Glass:        " << share(c.glass()) << " %\n"
              << std::setprecision(1) << "Time:         " << seconds << " s\n"
              << "Table:        " << out[0] << "\n";
    if (!labels.empty()) {
        std::cout << "Labels:       " << labels << "\n";
    }
    return kOk;
}

/**
 * @brief The command "pockets": air pockets in the raw scan.
 *
 * Writes the list of pockets, the summary at the volume limits and a record,
 * and prints the summary.
 *
 * @param words The command-line words after "pockets".
 * @return kOk.
 * @throws std::invalid_argument for a wrong command line, region file or table.
 * @throws std::runtime_error if a file cannot be read or written.
 */
int run_pockets(std::vector<std::string> words) {
    std::string command_line = "denoiser pockets";
    for (const std::string& word : words) {
        command_line += " " + word;
    }
    std::vector<std::string> levels_words, region_words, out, sigma_words, factor_words, limit_words, voxel_words,
        voxel_min_words;
    if (!take_option(words, "--levels", 1, levels_words)) {
        throw std::invalid_argument("--levels FILE is required");
    }
    if (!take_option(words, "--region", 1, region_words)) {
        throw std::invalid_argument("--region FILE is required");
    }
    if (!take_option(words, "--out", 1, out)) {
        throw std::invalid_argument("--out FILE is required");
    }
    denoiser::PocketSettings settings;
    if (take_option(words, "--sigmas", 1, sigma_words)) {
        settings.seed_sigmas = to_number<double>(sigma_words[0], "the seed test in noise units");
    }
    if (take_option(words, "--noise-factor", 1, factor_words)) {
        settings.seed_noise_factor = to_number<double>(factor_words[0], "the noise factor");
    }
    if (take_option(words, "--volume-limits", 1, limit_words)) {
        settings.volume_limits.clear();
        std::istringstream list(limit_words[0]);
        std::string item;
        while (std::getline(list, item, ',')) {
            settings.volume_limits.push_back(to_voxels(item, "a volume limit", 1));
        }
        std::sort(settings.volume_limits.begin(), settings.volume_limits.end());
    }
    const bool keep_voxels = take_option(words, "--voxels", 1, voxel_words);
    if (take_option(words, "--voxels-min", 1, voxel_min_words)) {
        if (!keep_voxels) {
            throw std::invalid_argument("--voxels-min needs --voxels FILE");
        }
        settings.keep_voxels_min = to_voxels(voxel_min_words[0], "the least pocket size of --voxels", 1);
    } else if (keep_voxels) {
        settings.keep_voxels_min = 1;
    }
    const denoiser::ScanInfo raw = take_scan(words);
    const denoiser::AnalysisRegion region = denoiser::readAnalysisRegion(region_words[0]);
    const std::vector<denoiser::LevelCell> cells = denoiser::readLevelCells(levels_words[0]);
    double voxel_um = 0.0;
    if (raw.voxel_size[0] > 0.0 && raw.voxel_size[0] == raw.voxel_size[1] &&
        raw.voxel_size[0] == raw.voxel_size[2]) {
        if (raw.unit == "mm") {
            voxel_um = raw.voxel_size[0] * 1000.0;
        } else if (raw.unit == "um" || raw.unit == "�m") {
            voxel_um = raw.voxel_size[0];
        }
    }

    const auto start = std::chrono::steady_clock::now();
    const denoiser::PocketSearch search = denoiser::findPockets(raw, region, cells, settings);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    const std::string summary = denoiser::pocketSummaryCsv(search, settings, voxel_um);
    const std::string summary_path = out[0] + ".summary.csv";
    std::vector<std::pair<std::string, std::string>> files = {{out[0], denoiser::pocketsCsv(search, voxel_um)},
                                                              {summary_path, summary}};
    if (keep_voxels) {
        files.emplace_back(voxel_words[0], denoiser::pocketVoxelsCsv(search));
    }
    for (const auto& file : files) {
        std::ofstream stream(file.first, std::ios::binary);
        stream << file.second;
        if (!stream) {
            throw std::runtime_error(file.first + ": cannot write the table");
        }
    }
    const std::string record_path = out[0] + ".record.txt";
    std::ofstream record(record_path, std::ios::binary);
    record << "denoiser " << denoiser::version() << " pockets\n"
           << "command = " << command_line << "\n"
           << "raw = " << raw.volume_path << "\n"
           << "levels = " << levels_words[0] << "\n"
           << "region file = " << region_words[0] << "\n"
           << denoiser::analysisRegionText(region)
           << "seed = mean of 7x7x7 raw voxels at least " << settings.seed_sigmas
           << " noise units below the local epoxy level; noise of the mean = " << settings.seed_noise_factor
           << " * noise of one voxel\n"
           << "extent = voxels within the cube of a seed whose 3x3x3 mean lies below (air + epoxy) / 2\n"
           << "pockets = 26-connected, holding at least one seed\n"
           << (keep_voxels ? "voxels of pockets of at least " + std::to_string(settings.keep_voxels_min) +
                                 " voxels = " + voxel_words[0] + "\n"
                           : std::string())
           << "voxel edge (um) = " << voxel_um << "\n"
           << "voxels searched = " << search.region_voxels << "\n"
           << "seed voxels = " << search.seed_voxels << "\n"
           << "pockets = " << search.pockets.size() << "\n"
           << std::fixed << std::setprecision(1) << "seconds = " << seconds << "\n";
    if (!record) {
        throw std::runtime_error(record_path + ": cannot write the record");
    }

    std::cout << "Voxels searched: " << search.region_voxels << "\n"
              << "Seed voxels:     " << search.seed_voxels << "\n"
              << "Pockets:         " << search.pockets.size() << "\n"
              << std::fixed << std::setprecision(1) << "Time:            " << seconds << " s\n"
              << "List:            " << out[0] << "\n"
              << "Summary:         " << summary_path << "\n"
              << summary;
    return kOk;
}

/**
 * @brief Program entry point.
 * @param argc Number of command-line words, including the program name.
 * @param argv The command-line words.
 * @return An ExitCode value.
 */
int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_usage(std::cerr);
        return kUsageError;
    }

    const std::string command = argv[1];
    const std::vector<std::string> words(argv + 2, argv + argc);

    if (command == "--help" || command == "-h") {
        print_usage(std::cout);
        return kOk;
    }
    if (command == "--version") {
        std::cout << denoiser::version() << "\n";
        return kOk;
    }

    try {
        if (command == "info") {
            return run_info(words);
        }
        if (command == "crop") {
            return run_crop(words);
        }
        if (command == "profile") {
            return run_profile(words);
        }
        if (command == "noise") {
            return run_noise(words);
        }
        if (command == "run") {
            return run_run(words);
        }
        if (command == "region") {
            return run_region(words);
        }
        if (command == "calibrate") {
            return run_calibrate(words);
        }
        if (command == "classify") {
            return run_classify(words);
        }
        if (command == "pockets") {
            return run_pockets(words);
        }
    } catch (const std::invalid_argument& error) {
        std::cerr << "denoiser " << command << ": " << error.what() << "\n";
        return kUsageError;
    } catch (const std::runtime_error& error) {
        std::cerr << "denoiser " << command << ": " << error.what() << "\n";
        return kFailed;
    }

    std::cerr << "denoiser: unknown command '" << command << "'\n\n";
    print_usage(std::cerr);
    return kUsageError;
}
