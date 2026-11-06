module;

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <istream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

export module format.engrad;

import base.text;
import base.geometry;
import base.result;

namespace format {

using base::ErrorKind;
using base::failure;
using base::Result;
using base::Vec3;
namespace text = base::text;

export struct Engrad {
    double energy_hartree = 0.0;
    std::vector<int> atomic_numbers;
    std::vector<Vec3> pos_bohr;
    std::vector<Vec3> gradients_hartree_per_bohr;
};

auto IsEngradBlockHeader(std::string_view line) -> bool {
    return line.find("# Number of atoms") != std::string_view::npos ||
           line.find("# The current total energy in Eh") !=
               std::string_view::npos ||
           line.find("# The current gradient in Eh/bohr") !=
               std::string_view::npos ||
           line.find("# The atomic numbers and current coordinates in Bohr") !=
               std::string_view::npos;
}

auto NextDataLine(std::istream &input, std::string &line,
                  std::size_t &lineNumber) -> bool {
    while (std::getline(input, line)) {
        ++lineNumber;
        const auto content = text::Trim(line);
        if (content.empty()) continue;
        if (IsEngradBlockHeader(content)) return false;
        if (content.front() == '#') continue;
        return true;
    }
    return false;
}

export auto ReadEngrad(std::istream &input) -> Result<Engrad> {
    Engrad result;
    std::optional<std::size_t> natoms;
    std::optional<double> energy;
    bool has_gradient = false;
    bool has_coordinates = false;

    std::string line;
    std::size_t lineNumber = 0;
    while (std::getline(input, line)) {
        ++lineNumber;

        if (line.find("# Number of atoms") != std::string::npos) {
            if (natoms) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Duplicate Engrad atom-count block",
                                       lineNumber);
            }
            if (!NextDataLine(input, line, lineNumber)) {
                return failure<Engrad>(ErrorKind::UnexpectedEnd,
                                       "Missing Engrad atom count", lineNumber);
            }

            natoms = text::ParseSize(line);
            if (!natoms || *natoms == 0) {
                return failure<Engrad>(ErrorKind::InvalidNumber,
                                       "Invalid Engrad atom count", lineNumber);
            }

            result.atomic_numbers.resize(*natoms);
            result.pos_bohr.resize(*natoms);
            result.gradients_hartree_per_bohr.resize(*natoms);
            continue;
        }

        if (line.find("# The current total energy in Eh") !=
            std::string::npos) {
            if (energy) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Duplicate Engrad energy block",
                                       lineNumber);
            }
            if (!NextDataLine(input, line, lineNumber)) {
                return failure<Engrad>(ErrorKind::UnexpectedEnd,
                                       "Missing Engrad energy", lineNumber);
            }

            energy = text::ParseDouble(line);
            if (!energy) {
                return failure<Engrad>(ErrorKind::InvalidNumber,
                                       "Invalid Engrad energy", lineNumber);
            }
            continue;
        }

        if (line.find("# The current gradient in Eh/bohr") !=
            std::string::npos) {
            if (!natoms) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Engrad gradient precedes atom count",
                                       lineNumber);
            }
            if (has_gradient) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Duplicate Engrad gradient block",
                                       lineNumber);
            }

            std::vector<double> values;
            values.reserve(*natoms * 3);
            for (std::size_t index = 0; index < *natoms * 3; ++index) {
                if (!NextDataLine(input, line, lineNumber)) {
                    return failure<Engrad>(ErrorKind::UnexpectedEnd,
                                           "Incomplete Engrad gradient block",
                                           lineNumber);
                }

                const auto value = text::ParseDouble(line);
                if (!value) {
                    return failure<Engrad>(ErrorKind::InvalidNumber,
                                           "Invalid Engrad gradient",
                                           lineNumber);
                }
                values.push_back(*value);
            }

            for (std::size_t index = 0; index < *natoms; ++index) {
                result.gradients_hartree_per_bohr[index] =
                    Vec3{.x = values[index * 3 + 0],
                         .y = values[index * 3 + 1],
                         .z = values[index * 3 + 2]};
            }
            has_gradient = true;
            continue;
        }

        if (line.find("# The atomic numbers and current coordinates in Bohr") !=
            std::string::npos) {
            if (!natoms) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Engrad coordinates precede atom count",
                                       lineNumber);
            }
            if (has_coordinates) {
                return failure<Engrad>(ErrorKind::InvalidFormat,
                                       "Duplicate Engrad coordinate block",
                                       lineNumber);
            }

            for (std::size_t index = 0; index < *natoms; ++index) {
                if (!NextDataLine(input, line, lineNumber)) {
                    return failure<Engrad>(ErrorKind::UnexpectedEnd,
                                           "Incomplete Engrad coordinate block",
                                           lineNumber);
                }

                const auto fields = text::SplitWhitespace(line);
                if (fields.size() != 4) {
                    return failure<Engrad>(ErrorKind::InvalidFormat,
                                           "Invalid Engrad coordinate line",
                                           lineNumber);
                }

                const auto atomic_number = text::ParseInt(fields[0]);
                const auto x = text::ParseDouble(fields[1]);
                const auto y = text::ParseDouble(fields[2]);
                const auto z = text::ParseDouble(fields[3]);
                if (!atomic_number || *atomic_number <= 0 || !x || !y || !z) {
                    return failure<Engrad>(ErrorKind::InvalidNumber,
                                           "Invalid Engrad coordinate line",
                                           lineNumber);
                }

                result.atomic_numbers[index] = *atomic_number;
                result.pos_bohr[index] = Vec3{.x = *x, .y = *y, .z = *z};
            }
            has_coordinates = true;
            continue;
        }

        const auto content = text::Trim(line);
        if (!content.empty() && content.front() != '#') {
            return failure<Engrad>(ErrorKind::InvalidFormat,
                                   "Unexpected data outside Engrad blocks",
                                   lineNumber);
        }
    }

    if (!natoms) {
        return failure<Engrad>(ErrorKind::InvalidFormat,
                               "Missing Engrad atom-count block");
    }
    if (!energy) {
        return failure<Engrad>(ErrorKind::InvalidFormat,
                               "Missing Engrad energy block");
    }
    if (!has_gradient) {
        return failure<Engrad>(ErrorKind::InvalidFormat,
                               "Missing Engrad gradient block");
    }
    if (!has_coordinates) {
        return failure<Engrad>(ErrorKind::InvalidFormat,
                               "Missing Engrad coordinate block");
    }
    result.energy_hartree = *energy;
    return result;
}

export auto LoadEngrad(const std::filesystem::path &path) -> Result<Engrad> {
    std::ifstream input{path};
    if (!input) {
        return failure<Engrad>(ErrorKind::Io,
                               "Unable to open Engrad file: " + path.string());
    }
    return ReadEngrad(input);
}

} // namespace format
