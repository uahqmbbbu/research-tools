#include "CLI11.hpp"

#include <iostream>
#include <string>

import format.pdb;
import format.xyz;

int main(int argc, char *argv[]) {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cerr.tie(nullptr);

    CLI::App app{"Convert PDB to XYZ"};
    std::string input_file;
    app.add_option("input", input_file, "Input PDB file")
        ->required()
        ->check(CLI::ExistingFile);
    CLI11_PARSE(app, argc, argv);

    auto pdb = format::LoadPdb(input_file);
    if (!pdb) {
        std::cerr << "pdb2xyz: " << pdb.error().message;
        if (pdb.error().line != 0) {
            std::cerr << " at line " << pdb.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    format::XyzFrame frame{.comment = "Extracted by meika", .atoms = {}};
    frame.atoms.reserve(pdb.value().atoms.size());
    for (const auto &atom : pdb.value().atoms) {
        frame.atoms.push_back(format::XyzAtom{
            .element = atom.element,
            .position = atom.pos_angstrom,
            .force = {},
            .extra = "",
        });
    }

    format::WriteXyz(std::cout, frame, {.coordinate_width = 8, .precision = 3});
    return 0;
}
