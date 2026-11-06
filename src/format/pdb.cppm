module;

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <istream>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

export module format.pdb;

import base.text;
import base.element;
import base.geometry;
import base.result;

namespace format {

using base::ErrorKind;
using base::failure;
using base::Result;
using base::Vec3;
namespace text = base::text;

export struct PdbAtom {
    int serial = 0;
    std::string name;
    char alternate_location = ' ';
    std::string residue_name;
    char chain = ' ';
    int residue_seq = 0;
    char insertion_code = ' ';
    Vec3 pos_angstrom;
    std::optional<double> occupancy;
    std::optional<double> temperature_factor;
    std::string element;
    bool is_HETatom = false;
};

export struct PdbTerminator {
    int serial = 0;
    std::string residue_name;
    char chain = ' ';
    int residue_seq = 0;
    std::size_t atom_count = 0;
};

export struct PdbDocument {
    std::vector<PdbAtom> atoms;
    std::vector<PdbTerminator> terminators;
};

auto CharacterAt(const std::string &line, std::size_t index) -> char {
    return index < line.size() ? line[index] : ' ';
}

auto OneLetterElement(char c) -> std::string { return {text::ToUpper(c)}; }

auto InferElement(std::string_view name) -> std::string {
    if (name.empty()) return {};

    if (text::IsSpace(name.front())) {
        for (const char c : name.substr(1)) {
            if (text::IsAlpha(c)) return OneLetterElement(c);
        }
        return {};
    }

    std::size_t start = 0;
    bool numbered = false;
    while (start < name.size() &&
           (text::IsSpace(name[start]) || text::IsDigit(name[start]))) {
        numbered = numbered || text::IsDigit(name[start]);
        ++start;
    }
    if (start == name.size() || !text::IsAlpha(name[start])) return {};
    if (numbered) return OneLetterElement(name[start]);

    if (start + 1 < name.size() && text::IsAlpha(name[start + 1])) {
        const auto first = text::ToUpper(name[start]);
        if (start + 2 < name.size() && !text::IsAlpha(name[start + 2]) &&
            !text::IsSpace(name[start + 2]) &&
            std::string_view{"HCNOPS"}.find(first) != std::string_view::npos) {
            return OneLetterElement(name[start]);
        }
        std::string candidate;
        candidate.push_back(text::ToUpper(name[start]));
        candidate.push_back(text::ToLower(name[start + 1]));
        if (base::AtomicNumberFromElement(candidate) != 0) return candidate;
    }
    return OneLetterElement(name[start]);
}

export auto ReadPdb(std::istream &input) -> Result<PdbDocument> {
    PdbDocument document;
    std::string line;
    std::size_t num_line = 0;

    while (std::getline(input, line)) {
        ++num_line;
        if (!line.empty() && line.back() == '\r') line.pop_back();

        const bool is_atom = text::StartsWith(line, "ATOM");
        const bool is_HETatom = text::StartsWith(line, "HETATM");

        if (is_atom || is_HETatom) {
            PdbAtom atom;
            atom.is_HETatom = is_HETatom;

            const auto serial = text::ParseInt(text::Field(line, 6, 5));
            const auto residue_seq = text::ParseInt(text::Field(line, 22, 4));

            const auto x = text::ParseDouble(text::Field(line, 30, 8));
            const auto y = text::ParseDouble(text::Field(line, 38, 8));
            const auto z = text::ParseDouble(text::Field(line, 46, 8));

            if (!serial || !residue_seq || !x || !y || !z) {
                return failure<PdbDocument>(
                    ErrorKind::InvalidNumber,
                    "Invalid numeric field in PDB atom record", num_line);
            }

            atom.serial = *serial;
            const auto atom_name = std::string_view{line}.substr(12, 4);
            atom.name = std::string{text::Trim(atom_name)};
            atom.alternate_location = CharacterAt(line, 16);
            atom.residue_name = std::string{text::Field(line, 17, 3)};
            atom.chain = CharacterAt(line, 21);
            atom.residue_seq = *residue_seq;
            atom.insertion_code = CharacterAt(line, 26);
            atom.pos_angstrom = Vec3{.x = *x, .y = *y, .z = *z};

            const auto occupancyText = text::Field(line, 54, 6);
            if (!occupancyText.empty()) {
                atom.occupancy = text::ParseDouble(occupancyText);
                if (!atom.occupancy) {
                    return failure<PdbDocument>(ErrorKind::InvalidNumber,
                                                "Invalid PDB occupancy",
                                                num_line);
                }
            }

            const auto temperatureText = text::Field(line, 60, 6);
            if (!temperatureText.empty()) {
                atom.temperature_factor = text::ParseDouble(temperatureText);
                if (!atom.temperature_factor) {
                    return failure<PdbDocument>(
                        ErrorKind::InvalidNumber,
                        "Invalid PDB temperature factor", num_line);
                }
            }

            const auto element = text::Field(line, 76, 2);
            atom.element = element.empty() ? InferElement(atom_name)
                                           : std::string{element};
            document.atoms.push_back(std::move(atom));
            continue;
        }

        if (text::StartsWith(line, "TER")) {
            PdbTerminator terminator;
            terminator.atom_count = document.atoms.size();
            terminator.residue_name = std::string{text::Field(line, 17, 3)};
            terminator.chain = CharacterAt(line, 21);

            const auto serial_text = text::Field(line, 6, 5);
            if (!serial_text.empty()) {
                const auto serial = text::ParseInt(serial_text);
                if (!serial) {
                    return failure<PdbDocument>(ErrorKind::InvalidNumber,
                                                "Invalid PDB TER serial",
                                                num_line);
                }
                terminator.serial = *serial;
            }

            const auto residue_text = text::Field(line, 22, 4);
            if (!residue_text.empty()) {
                const auto residue = text::ParseInt(residue_text);
                if (!residue) {
                    return failure<PdbDocument>(
                        ErrorKind::InvalidNumber,
                        "Invalid PDB TER residue sequence", num_line);
                }
                terminator.residue_seq = *residue;
            }
            document.terminators.push_back(std::move(terminator));
        }
    }

    if (document.atoms.empty()) {
        return failure<PdbDocument>(ErrorKind::InvalidFormat,
                                    "PDB input contains no atoms");
    }
    return document;
}

export auto LoadPdb(const std::filesystem::path &path) -> Result<PdbDocument> {
    std::ifstream input{path};
    if (!input) {
        return failure<PdbDocument>(ErrorKind::Io, "Unable to open PDB file: " +
                                                       path.string());
    }
    return ReadPdb(input);
}

export auto WritePdb(std::ostream &output, const PdbDocument &document)
    -> void {
    const auto format_atom_name = [](const PdbAtom &atom) -> std::string {
        const auto &name = atom.name;
        std::string formatted = "    ";
        if (name.size() >= 4) return name.substr(0, 4);
        if (name.empty()) return formatted;

        if (text::IsDigit(name.front())) {
            for (std::size_t index = 0; index < name.size() && index < 4;
                 ++index) {
                formatted[index] = name[index];
            }
        } else if (atom.element.size() == 1) {
            for (std::size_t index = 0; index < name.size() && index < 3;
                 ++index) {
                formatted[index + 1] = name[index];
            }
        } else {
            for (std::size_t index = 0; index < name.size() && index < 4;
                 ++index) {
                formatted[index] = name[index];
            }
        }
        return formatted;
    };

    const auto write_terminator = [&output](const PdbTerminator &terminator) {
        output << std::left << std::setw(6) << "TER";
        output << std::right << std::setw(5) << terminator.serial << ' ';
        output << "     ";
        output << std::right << std::setw(3) << terminator.residue_name << ' ';
        output << terminator.chain;
        output << std::right << std::setw(4) << terminator.residue_seq << " \n";
    };

    output << std::fixed;
    std::size_t terminator_index = 0;
    for (std::size_t atom_index = 0; atom_index <= document.atoms.size();
         ++atom_index) {
        while (terminator_index < document.terminators.size() &&
               document.terminators[terminator_index].atom_count ==
                   atom_index) {
            write_terminator(document.terminators[terminator_index]);
            ++terminator_index;
        }
        if (atom_index == document.atoms.size()) break;

        const auto &atom = document.atoms[atom_index];
        output << std::left << std::setw(6)
               << (atom.is_HETatom ? "HETATM" : "ATOM");
        output << std::right << std::setw(5) << atom.serial << ' ';
        output << format_atom_name(atom) << atom.alternate_location;
        output << std::right << std::setw(3) << atom.residue_name << ' ';
        output << atom.chain;
        output << std::right << std::setw(4) << atom.residue_seq;
        output << atom.insertion_code << "   ";
        output << std::right << std::setw(8) << std::setprecision(3)
               << atom.pos_angstrom.x;
        output << std::right << std::setw(8) << std::setprecision(3)
               << atom.pos_angstrom.y;
        output << std::right << std::setw(8) << std::setprecision(3)
               << atom.pos_angstrom.z;
        if (atom.occupancy) {
            output << std::right << std::setw(6) << std::setprecision(2)
                   << *atom.occupancy;
        } else {
            output << "      ";
        }
        if (atom.temperature_factor) {
            output << std::right << std::setw(6) << std::setprecision(2)
                   << *atom.temperature_factor;
        } else {
            output << "      ";
        }
        output << "          ";
        output << std::right << std::setw(2) << atom.element << "  \n";
    }
    output << "END   \n";
}

} // namespace format
