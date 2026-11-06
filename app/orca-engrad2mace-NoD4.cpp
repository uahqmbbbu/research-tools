#include "CLI11.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

import base.element;
import base.units;
import format.engrad;
import format.orca;
import format.xyz;

int main(int argc, char *argv[]) {
    CLI::App app{
        "Convert ORCA engrad output to extended XYZ for MACE without D4"};
    std::string input_file;
    app.add_option("input", input_file, "Input ORCA engrad file")
        ->required()
        ->check(CLI::ExistingFile);
    CLI11_PARSE(app, argc, argv);

    auto engrad = format::LoadEngrad(input_file);
    if (!engrad) {
        std::cerr << "orca-engrad2mace-NoD4: " << engrad.error().message;
        if (engrad.error().line != 0) {
            std::cerr << " at line " << engrad.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    const std::string out_file =
        (input_file.size() > 7 &&
         input_file.substr(input_file.size() - 7) == ".engrad")
            ? input_file.substr(0, input_file.size() - 7) + ".out"
            : input_file + ".out";
    auto d4 = format::LoadOrcaD4(out_file);
    if (!d4) {
        std::cerr << "orca-engrad2mace-NoD4: " << d4.error().message;
        if (d4.error().line != 0) {
            std::cerr << " at line " << d4.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    auto &input = engrad.value();
    const auto &correction = d4.value();
    if (correction.gradients_hartree_per_bohr.size() !=
        input.atomic_numbers.size()) {
        std::cerr
            << "orca-engrad2mace-NoD4: atom count mismatch between engrad ("
            << input.atomic_numbers.size() << ") and D4 gradient ("
            << correction.gradients_hartree_per_bohr.size() << ")\n";
        return 1;
    }

    input.energy_hartree -= correction.energy_hartree;
    for (std::size_t index = 0; index < input.atomic_numbers.size(); ++index) {
        auto &gradient = input.gradients_hartree_per_bohr[index];
        const auto &d4_gradient = correction.gradients_hartree_per_bohr[index];
        gradient.x -= d4_gradient.x;
        gradient.y -= d4_gradient.y;
        gradient.z -= d4_gradient.z;
    }

    format::XyzFrame frame;
    frame.atoms.reserve(input.atomic_numbers.size());

    std::ostringstream comment;
    comment << "Properties=species:S:1:pos:R:3:REF_forces:R:3 ";
    if (input.atomic_numbers.size() == 1) {
        comment << "config_type=IsolatedAtom ";
    }
    comment << "REF_energy=" << std::fixed << std::setprecision(12)
            << input.energy_hartree * base::unit::HARTREE2EV
            << " pbc=\"F F F\"";
    frame.comment = comment.str();

    for (std::size_t index = 0; index < input.atomic_numbers.size(); ++index) {
        const auto element =
            base::ElementFromAtomicNumber(input.atomic_numbers[index]);
        if (element.empty()) {
            std::cerr << "orca-engrad2mace-NoD4: unsupported atomic number "
                      << input.atomic_numbers[index] << " at atom " << index + 1
                      << '\n';
            return 1;
        }

        const auto &position = input.pos_bohr[index];
        const auto &gradient = input.gradients_hartree_per_bohr[index];
        frame.atoms.push_back(format::XyzAtom{
            .element = std::string{element},
            .position = {.x = position.x * base::unit::BOHR2ANGSTROM,
                         .y = position.y * base::unit::BOHR2ANGSTROM,
                         .z = position.z * base::unit::BOHR2ANGSTROM},
            .force = {.x = -gradient.x * base::unit::HARTREE_BOHR2EV_ANGSTROM,
                      .y = -gradient.y * base::unit::HARTREE_BOHR2EV_ANGSTROM,
                      .z = -gradient.z * base::unit::HARTREE_BOHR2EV_ANGSTROM},
            .extra = "",
        });
    }

    format::WriteXyz(std::cout, frame,
                     {.element_width = 2,
                      .coordinate_width = 15,
                      .precision = 7,
                      .include_forces = true,
                      .force_width = 20,
                      .force_precision = 12});
    return 0;
}
