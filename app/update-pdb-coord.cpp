#include "CLI11.hpp"

#include <iostream>
#include <string>
#include <vector>

import base.geometry;
import base.units;
import format.engrad;
import format.pdb;
import format.xyz;

int main(int argc, char *argv[]) {
    CLI::App app{"Update coordinates in PDB file"};
    std::string pdb_path;
    std::string coord_path;
    std::string coord_format;

    app.add_option("--pdb", pdb_path, "PDB file to update")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--coord", coord_path, "File containing coordinates")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--format", coord_format, "Coordinate format: xyz or engrad")
        ->required()
        ->check(CLI::IsMember({"xyz", "engrad"}));
    CLI11_PARSE(app, argc, argv);

    auto pdb = format::LoadPdb(pdb_path);
    if (!pdb) {
        std::cerr << "update-pdb-coord: " << pdb.error().message;
        if (pdb.error().line != 0) {
            std::cerr << " at line " << pdb.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    std::vector<base::Vec3> positions;
    if (coord_format == "engrad") {
        auto coord = format::LoadEngrad(coord_path);
        if (!coord) {
            std::cerr << "update-pdb-coord: " << coord.error().message;
            if (coord.error().line != 0) {
                std::cerr << " at line " << coord.error().line;
            }
            std::cerr << '\n';
            return 1;
        }
        positions.reserve(coord.value().pos_bohr.size());
        for (const auto &position : coord.value().pos_bohr) {
            positions.push_back(base::Vec3{
                .x = position.x * base::unit::BOHR2ANGSTROM,
                .y = position.y * base::unit::BOHR2ANGSTROM,
                .z = position.z * base::unit::BOHR2ANGSTROM,
            });
        }
    } else {
        auto coord = format::LoadXyz(coord_path);
        if (!coord) {
            std::cerr << "update-pdb-coord: " << coord.error().message;
            if (coord.error().line != 0) {
                std::cerr << " at line " << coord.error().line;
            }
            std::cerr << '\n';
            return 1;
        }
        positions.reserve(coord.value().atoms.size());
        for (const auto &atom : coord.value().atoms) {
            positions.push_back(atom.position);
        }
    }

    auto &document = pdb.value();
    if (positions.size() != document.atoms.size()) {
        std::cerr << "update-pdb-coord: atom count mismatch between PDB ("
                  << document.atoms.size() << ") and coordinates ("
                  << positions.size() << ")\n";
        return 1;
    }

    for (std::size_t index = 0; index < document.atoms.size(); ++index) {
        document.atoms[index].pos_angstrom = positions[index];
    }

    format::WritePdb(std::cout, document);
    return 0;
}
