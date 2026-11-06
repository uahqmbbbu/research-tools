module;

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <istream>
#include <sstream>
#include <string>

module format.orca;

import base.geometry;
import base.result;
import base.text;

namespace format {

using base::ErrorKind;
using base::failure;
using base::Result;
using base::Vec3;
namespace text = base::text;

auto ReadOrcaD4(std::istream &input) -> Result<OrcaD4> {
    OrcaD4 result;
    bool has_energy = false;
    bool found_gradient = false;
    bool reading_gradient = false;
    std::string line;
    std::size_t line_number = 0;

    while (std::getline(input, line)) {
        ++line_number;

        if (line.find("Dispersion correction") != std::string::npos &&
            line.find("... done") == std::string::npos) {
            std::istringstream stream{line};
            std::string label1;
            std::string label2;
            double energy = 0.0;
            if (!(stream >> label1 >> label2 >> energy)) {
                return failure<OrcaD4>(ErrorKind::InvalidNumber,
                                       "Invalid ORCA dispersion correction",
                                       line_number);
            }
            result.energy_hartree = energy;
            has_energy = true;
        }

        if (line.find("DISPERSION GRADIENT") != std::string::npos) {
            found_gradient = true;
            reading_gradient = true;
            for (int skipped = 0; skipped < 2; ++skipped) {
                if (!std::getline(input, line)) {
                    return failure<OrcaD4>(
                        ErrorKind::UnexpectedEnd,
                        "Incomplete ORCA dispersion gradient header",
                        line_number);
                }
                ++line_number;
            }
            continue;
        }

        if (!reading_gradient) continue;

        if (text::Trim(line).empty() ||
            line.find("Difference to") != std::string::npos) {
            if (!result.gradients_hartree_per_bohr.empty()) {
                reading_gradient = false;
            }
            continue;
        }

        std::istringstream stream{line};
        int index = 0;
        std::string element;
        std::string colon;
        double gx = 0.0;
        double gy = 0.0;
        double gz = 0.0;
        if (!(stream >> index >> element >> colon >> gx >> gy >> gz) ||
            colon != ":") {
            return failure<OrcaD4>(ErrorKind::InvalidFormat,
                                   "Invalid ORCA dispersion gradient row",
                                   line_number);
        }
        result.gradients_hartree_per_bohr.push_back(
            Vec3{.x = gx, .y = gy, .z = gz});
    }

    if (!has_energy) {
        return failure<OrcaD4>(ErrorKind::InvalidFormat,
                               "Missing ORCA dispersion correction");
    }
    if (!found_gradient || result.gradients_hartree_per_bohr.empty()) {
        return failure<OrcaD4>(ErrorKind::InvalidFormat,
                               "Missing ORCA dispersion gradient");
    }
    return result;
}

auto LoadOrcaD4(const std::filesystem::path &path) -> Result<OrcaD4> {
    std::ifstream input{path};
    if (!input) {
        return failure<OrcaD4>(
            ErrorKind::Io, "Unable to open ORCA output file: " + path.string());
    }
    return ReadOrcaD4(input);
}

} // namespace format
