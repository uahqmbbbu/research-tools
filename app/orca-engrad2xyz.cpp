#include "CLI11.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

import base.element;
import base.units;
import format.engrad;
import format.xyz;

int main(int argc, char *argv[]) {
    CLI::App app{"Convert ORCA engrad output to XYZ"};
    std::string input_file;
    app.add_option("input", input_file, "Input ORCA engrad file")
        ->required()
        ->check(CLI::ExistingFile);
    CLI11_PARSE(app, argc, argv);

    auto engrad = format::LoadEngrad(input_file);
    if (!engrad) {
        std::cerr << "orca-engrad2xyz: " << engrad.error().message;
        if (engrad.error().line != 0) {
            std::cerr << " at line " << engrad.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    const auto &input = engrad.value();
    format::XyzFrame frame;
    frame.atoms.reserve(input.atomic_numbers.size());

    std::ostringstream comment;
    comment << std::fixed << std::setprecision(12)
            << input.energy_hartree * base::unit::HARTREE2EV;
    frame.comment = comment.str();

    for (std::size_t index = 0; index < input.atomic_numbers.size(); ++index) {
        const auto element =
            base::ElementFromAtomicNumber(input.atomic_numbers[index]);
        if (element.empty()) {
            std::cerr << "orca-engrad2xyz: unsupported atomic number "
                      << input.atomic_numbers[index] << " at atom " << index + 1
                      << '\n';
            return 1;
        }

        const auto &position = input.pos_bohr[index];
        frame.atoms.push_back(format::XyzAtom{
            .element = std::string{element},
            .position = {.x = position.x * base::unit::BOHR2ANGSTROM,
                         .y = position.y * base::unit::BOHR2ANGSTROM,
                         .z = position.z * base::unit::BOHR2ANGSTROM},
            .force = {},
            .extra = "",
        });
    }

    format::WriteXyz(
        std::cout, frame,
        {.element_width = 2, .coordinate_width = 15, .precision = 7});
    return 0;
}
