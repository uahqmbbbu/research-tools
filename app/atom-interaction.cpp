#include "CLI11.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

import base.geometry;
import base.result;
import base.units;
import format.amber;
import format.pdb;
import format.xyz;
import nonbonded;

using base::ErrorKind;
using base::failure;
using base::Result;
using base::Vec3;

auto LoadCoordinates(const std::filesystem::path &path)
    -> Result<std::vector<Vec3>>;

auto LoadAtomIndices(const std::filesystem::path &path, std::size_t atom_count)
    -> Result<std::vector<std::size_t>>;

struct PairResult {
    std::size_t pair_count = 0;
    double coul = 0.0;
    double vdwl = 0.0;
    std::vector<Vec3> forces;
};

auto CalculateEnergy(const format::AmberPrmtop &prmtop,
                     const std::vector<Vec3> &coordinates,
                     const std::vector<std::size_t> &atoms)
    -> Result<PairResult>;

auto main(int argc, char *argv[]) -> int {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cerr.tie(nullptr);

    CLI::App app{"Calculate electrostatic and Lennard-Jones interactions "
                 "within an atom group"};
    std::string prmtop_file;
    std::string coordinate_file;
    std::string atom_group_file;
    std::string unit = "kcal";
    app.add_option("prmtop", prmtop_file, "Amber prmtop/parm7 file")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("coordinates", coordinate_file, "PDB or XYZ coordinates")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("atoms", atom_group_file,
                   "1-based atom indices, separated by whitespace or commas")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--unit", unit, "Output energy unit: kcal or hartree")
        ->check(CLI::IsMember({"kcal", "hartree"}));
    CLI11_PARSE(app, argc, argv);

    auto prmtop = format::LoadPrmtop(prmtop_file);
    if (!prmtop) {
        std::cerr << "atom-interaction: " << prmtop.error().message << '\n';
        return 1;
    }

    auto coordinates_in_au = LoadCoordinates(coordinate_file);
    if (!coordinates_in_au) {
        std::cerr << "atom-interaction: " << coordinates_in_au.error().message;
        if (coordinates_in_au.error().line != 0) {
            std::cerr << " at line " << coordinates_in_au.error().line;
        }
        std::cerr << '\n';
        return 1;
    }
    if (coordinates_in_au.value().size() != prmtop.value().atom_count) {
        std::cerr << "atom-interaction: prmtop has "
                  << prmtop.value().atom_count
                  << " atoms, but coordinates have "
                  << coordinates_in_au.value().size() << '\n';
        return 1;
    }

    auto atoms = LoadAtomIndices(atom_group_file, prmtop.value().atom_count);
    if (!atoms) {
        std::cerr << "atom-interaction: " << atoms.error().message;
        if (atoms.error().line != 0) {
            std::cerr << " at line " << atoms.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    auto energy = CalculateEnergy(prmtop.value(), coordinates_in_au.value(),
                                  atoms.value());
    if (!energy) {
        std::cerr << "atom-interaction: " << energy.error().message << '\n';
        return 1;
    }

    const double scale =
        unit == "kcal" ? base::unit::HARTREE2KCAL : 1.0;
    const std::string suffix = unit == "hartree" ? "hartree" : "kcal_per_mol";
    const auto &value = energy.value();
    std::cout << "atoms,pairs,electrostatic_" << suffix << ",van_der_waals_"
              << suffix << ",total_" << suffix << '\n'
              << std::setprecision(12) << atoms.value().size() << ','
              << value.pair_count << ',' << value.coul * scale << ','
              << value.vdwl * scale << ','
              << (value.coul + value.vdwl) * scale << '\n';
    return 0;
}

auto LoadCoordinates(const std::filesystem::path &path)
    -> Result<std::vector<Vec3>> {
    auto extension = path.extension().string();
    std::transform(extension.begin(), extension.end(), extension.begin(),
                   [](unsigned char c) { return std::tolower(c); });

    std::vector<Vec3> coordinates;
    if (extension == ".pdb") {
        auto pdb = format::LoadPdb(path);
        if (!pdb) return pdb.error();
        coordinates.reserve(pdb.value().atoms.size());
        for (const auto &atom : pdb.value().atoms) {
            coordinates.push_back(atom.pos_angstrom *
                                  base::unit::ANGSTROM2BOHR);
        }
        return coordinates;
    }
    if (extension == ".xyz") {
        auto xyz = format::LoadXyz(path);
        if (!xyz) return xyz.error();
        coordinates.reserve(xyz.value().atoms.size());
        for (const auto &atom : xyz.value().atoms) {
            coordinates.push_back(atom.position * base::unit::ANGSTROM2BOHR);
        }
        return coordinates;
    }
    return failure<std::vector<Vec3>>(
        ErrorKind::Unsupported,
        "Coordinate file must have a .pdb or .xyz extension: " + path.string());
}

auto LoadAtomIndices(const std::filesystem::path &path, std::size_t atom_count)
    -> Result<std::vector<std::size_t>> {
    std::ifstream input{path};
    if (!input) {
        return failure<std::vector<std::size_t>>(
            ErrorKind::Io, "Unable to open atom index file: " + path.string());
    }

    std::vector<bool> selected(atom_count, false);
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        line = line.substr(0, line.find('#'));
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream tokens{line};
        std::string token;
        while (tokens >> token) {
            int index = 0;
            const auto *first = token.data();
            const auto *last = first + token.size();
            const auto parsed = std::from_chars(first, last, index);
            if (parsed.ec != std::errc{} || parsed.ptr != last) {
                return failure<std::vector<std::size_t>>(
                    ErrorKind::InvalidNumber,
                    "Invalid atom index '" + token + "' in " + path.string(),
                    line_number);
            }
            if (index < 1 || static_cast<std::size_t>(index) > atom_count) {
                return failure<std::vector<std::size_t>>(
                    ErrorKind::InvalidFormat,
                    "Atom index " + token + " is outside 1.." +
                        std::to_string(atom_count) + " in " + path.string(),
                    line_number);
            }
            selected[static_cast<std::size_t>(index - 1)] = true;
        }
    }

    std::vector<std::size_t> indices;
    for (std::size_t index = 0; index < atom_count; ++index) {
        if (selected[index]) indices.push_back(index);
    }
    if (indices.empty()) {
        return failure<std::vector<std::size_t>>(
            ErrorKind::InvalidFormat,
            "Atom index file contains no indices: " + path.string());
    }
    return indices;
}

auto CalculateEnergy(const format::AmberPrmtop &prmtop,
                     const std::vector<Vec3> &coordinates,
                     const std::vector<std::size_t> &atoms)
    -> Result<PairResult> {
    const double lj_a_to_atomic_units =
        std::pow(base::unit::ANGSTROM2BOHR, 12) / base::unit::HARTREE2KCAL;
    const double lj_b_to_atomic_units =
        std::pow(base::unit::ANGSTROM2BOHR, 6) / base::unit::HARTREE2KCAL;

    PairResult energy;
    energy.forces.resize(coordinates.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto a = atoms[i];
        for (std::size_t j = i + 1; j < atoms.size(); ++j) {
            const auto b = atoms[j];
            const auto pos_a_au = coordinates[a];
            const auto pos_b_au = coordinates[b];
            if (base::SquaredDistance(pos_a_au, pos_b_au) == 0.0) {
                return failure<PairResult>(
                    ErrorKind::InvalidFormat,
                    "Zero distance between atoms " + std::to_string(a + 1) +
                        " and " + std::to_string(b + 1));
            }

            const double qa = prmtop.raw_charges[a] / base::unit::Q2AMBERCHARGE;
            const double qb = prmtop.raw_charges[b] / base::unit::Q2AMBERCHARGE;
            const auto coul =
                nonbonded::ComputeCoulombinAU(qa, qb, pos_a_au, pos_b_au);
            energy.coul += coul.energy;
            energy.forces[a] += coul.force_a;
            energy.forces[b] += coul.force_b;

            auto lj = format::GetLennardJonesParameters(prmtop, a, b);
            if (!lj) {
                return failure<PairResult>(lj.error().kind, lj.error().message);
            }
            const double lj3 = lj.value().a_coefficient * lj_a_to_atomic_units;
            const double lj4 = lj.value().b_coefficient * lj_b_to_atomic_units;
            const auto vdwl =
                nonbonded::ComputeLJinAU(lj3, lj4, pos_a_au, pos_b_au);
            energy.vdwl += vdwl.energy;
            energy.forces[a] += vdwl.force_a;
            energy.forces[b] += vdwl.force_b;

            ++energy.pair_count;
        }
    }
    return energy;
}
