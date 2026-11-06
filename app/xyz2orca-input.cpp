#include "CLI11.hpp"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

import base.geometry;
import format.xyz;

static auto distance(const format::XyzAtom &a, const format::XyzAtom &b)
    -> double {
    return base::Distance(a.position, b.position);
}

static auto uppercase(std::string value) -> std::string {
    std::transform(
        value.begin(), value.end(), value.begin(),
        [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return value;
}

int main(int argc, char *argv[]) {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);

    CLI::App app{"XYZ to ORCA input with diffuse basis on anionic non-bridging "
                 "phosphate oxygens"};
    std::string input_path;
    std::string method;
    std::string basis;
    std::string diffuse_basis;
    std::string ri;
    std::string job;
    std::string extra;
    int charge = 0;
    int multiplicity = 1;
    int nprocs = 24;
    int maxcore = 2500;

    app.add_option("--input", input_path,
                   "Input XYZ file; use 'stdin' for standard input")
        ->required();
    app.add_option("--method", method, "Electronic-structure method")
        ->required();
    app.add_option("--basis", basis, "Default orbital basis")->required();
    app.add_option(
        "--diffuse-basis", diffuse_basis,
        "Basis for non-bridging phosphate O atoms; default: ma-<basis>");
    app.add_option("--ri", ri,
                   "RI/auxiliary-basis keywords, e.g. 'RIJCOSX def2/J'")
        ->required();
    app.add_option("--charge", charge, "Molecular charge")->required();
    app.add_option("--sp,--multiplicity", multiplicity, "Spin multiplicity")
        ->required();
    app.add_option(
        "--job", job,
        "Optional job keyword such as Engrad; omit for a single point");
    app.add_option("--extra", extra,
                   "Additional simple-input keywords, e.g. 'CPCM(Water)'");
    app.add_option("--nprocs", nprocs, "PAL process count");
    app.add_option("--maxcore", maxcore, "Memory per process in MB");

    CLI11_PARSE(app, argc, argv);

    if (diffuse_basis.empty()) { diffuse_basis = "ma-" + basis; }

    auto input = input_path == "stdin" ? format::ReadXyz(std::cin)
                                       : format::LoadXyz(input_path);
    if (!input) {
        std::cerr << "ERROR: " << input.error().message;
        if (input.error().line != 0) {
            std::cerr << " at line " << input.error().line;
        }
        std::cerr << '\n';
        return 2;
    }

    auto atoms = std::move(input.value().atoms);
    for (auto &atom : atoms) atom.element = uppercase(atom.element);
    const std::size_t atom_count = atoms.size();

    // A negatively charged phosphate non-bridging oxygen is P-bound but has
    // neither a C neighbour nor an O-bound proton.  The latter exclusion is
    // needed for the protonated OHE/OP3 oxygen in terminal phosphates: it is a
    // P-OH oxygen, not one of the two anionic OP1/OP2 sites.  The generous
    // cutoffs tolerate structures from force-field or xTB geometry.
    constexpr double max_po = 1.90;
    constexpr double max_co = 1.75;
    constexpr double max_ho = 1.25;
    std::set<std::size_t> diffuse_oxygen_indices;
    std::size_t phosphorus_count = 0;

    for (std::size_t p = 0; p < atoms.size(); ++p) {
        if (atoms[p].element != "P") { continue; }
        ++phosphorus_count;

        std::vector<std::size_t> candidates;
        for (std::size_t o = 0; o < atoms.size(); ++o) {
            if (atoms[o].element != "O" ||
                distance(atoms[p], atoms[o]) > max_po) {
                continue;
            }
            bool carbon_bound = false;
            for (std::size_t c = 0; c < atoms.size(); ++c) {
                if (atoms[c].element == "C" &&
                    distance(atoms[o], atoms[c]) <= max_co) {
                    carbon_bound = true;
                    break;
                }
            }
            bool hydrogen_bound = false;
            for (std::size_t h = 0; h < atoms.size(); ++h) {
                if (atoms[h].element == "H" &&
                    distance(atoms[o], atoms[h]) <= max_ho) {
                    hydrogen_bound = true;
                    break;
                }
            }
            if (!carbon_bound && !hydrogen_bound) { candidates.push_back(o); }
        }
        if (candidates.size() != 2) {
            std::cerr
                << "ERROR: phosphorus atom " << (p + 1) << " has "
                << candidates.size()
                << " P-bound, non-C/H-bound oxygen candidates (expected 2)\n";
            return 3;
        }
        diffuse_oxygen_indices.insert(candidates.begin(), candidates.end());
    }

    if (diffuse_oxygen_indices.size() != 2 * phosphorus_count) {
        std::cerr << "ERROR: selected " << diffuse_oxygen_indices.size()
                  << " unique diffuse-basis oxygens for " << phosphorus_count
                  << " phosphorus atoms (expected " << 2 * phosphorus_count
                  << "); check for a shared P-O-P oxygen\n";
        return 3;
    }

    if (phosphorus_count == 0 && atom_count > 100) {
        std::cerr << "WARNING: no phosphorus atoms found; no local diffuse "
                     "basis assigned\n";
    }

    const bool global_autoaux =
        uppercase(ri).find("AUTOAUX") != std::string::npos;

    std::cout << "! " << method << " " << basis;
    if (!ri.empty()) std::cout << " " << ri;
    if (!job.empty()) std::cout << " " << job;
    if (!extra.empty()) std::cout << " " << extra;
    std::cout << " StrongSCF NoAutoStart MiniPrint\n";
    std::cout << "%pal nprocs " << nprocs << " end\n";
    std::cout << "%maxcore " << maxcore << "\n";
    std::cout << "* xyz " << charge << " " << multiplicity << "\n";
    std::cout << std::fixed << std::setprecision(10);

    for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto &position = atoms[i].position;
        std::cout << "  " << std::left << std::setw(2) << atoms[i].element
                  << std::right << std::setw(18) << position.x << std::setw(18)
                  << position.y << std::setw(18) << position.z;
        if (diffuse_oxygen_indices.count(i) != 0) {
            std::cout << "  NewGTO \"" << diffuse_basis << "\" end";
        }
        std::cout << "\n";
        if (diffuse_oxygen_indices.count(i) != 0) {
            // ORCA's manual requires atom-local AutoAux regeneration when the
            // orbital basis on an individual atom is replaced.
            if (global_autoaux) {
                std::cout << "    NewAuxJGTO\n"
                          << "      \"AutoAux\"\n"
                          << "    end\n"
                          << "    NewAuxJKGTO\n"
                          << "      \"AutoAux\"\n"
                          << "    end\n"
                          << "    NewAuxCGTO\n"
                          << "      \"AutoAux\"\n"
                          << "    end\n";
            }
        }
    }
    std::cout << "*\n";

    std::cerr << "Detected " << phosphorus_count << " P atoms and assigned "
              << diffuse_basis << " to " << diffuse_oxygen_indices.size()
              << " non-bridging phosphate O atoms.\n";
    return 0;
}
