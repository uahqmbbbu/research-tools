#include "CLI11.hpp"

#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

import format.dcd;
import format.pdb;
import format.xyz;

auto ParseIndices(const std::string &spec, std::size_t max_count)
    -> std::optional<std::vector<std::size_t>> {
    std::vector<std::size_t> indices;
    if (spec.empty()) {
        for (std::size_t index = 0; index < max_count; ++index) {
            indices.push_back(index);
        }
        return indices;
    }

    try {
        std::stringstream stream{spec};
        std::string item;
        while (std::getline(stream, item, ',')) {
            if (item.empty()) continue;
            const auto colon = item.find(':');
            long long start = 0;
            long long end = 0;
            long long step = 1;
            if (colon == std::string::npos) {
                start = end = std::stoll(item);
            } else {
                const auto colon2 = item.find(':', colon + 1);
                start = std::stoll(item.substr(0, colon));
                end = std::stoll(item.substr(colon + 1));
                if (colon2 != std::string::npos) {
                    end =
                        std::stoll(item.substr(colon + 1, colon2 - colon - 1));
                    step = std::stoll(item.substr(colon2 + 1));
                }
            }
            if (step <= 0) return std::nullopt;

            const auto append = [&](long long index) {
                if (index < 1 ||
                    static_cast<unsigned long long>(index) > max_count)
                    return false;
                indices.push_back(static_cast<std::size_t>(index - 1));
                return true;
            };
            if (start <= end) {
                for (long long index = start; index <= end; index += step) {
                    if (!append(index)) return std::nullopt;
                }
            } else {
                for (long long index = start; index >= end; index -= step) {
                    if (!append(index)) return std::nullopt;
                }
            }
        }
    } catch (...) { return std::nullopt; }
    if (indices.empty()) return std::nullopt;
    return indices;
}

auto SelectAtoms(const format::XyzFrame &input,
                 const std::vector<std::size_t> &indices)
    -> std::optional<format::XyzFrame> {
    format::XyzFrame output{.comment = "Extracted by meika", .atoms = {}};
    for (const auto index : indices) {
        if (index >= input.atoms.size()) return std::nullopt;
        const auto &atom = input.atoms[index];
        output.atoms.push_back({.element = atom.element,
                                .position = atom.position,
                                .force = {},
                                .extra = ""});
    }
    return output;
}

auto main(int argc, char *argv[]) -> int {
    CLI::App app{"Extract frames and atoms from multi-frame XYZ or DCD"};
    std::string input_file;
    std::string output_prefix = "./";
    std::string frame_number;
    std::string input_format = "xyz";
    std::string topology_file;
    std::string atom_number;

    app.add_option("--input", input_file, "Input XYZ/DCD file")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--output", output_prefix, "Output file prefix");
    app.add_option("--input-format", input_format, "Input format: xyz or dcd")
        ->check(CLI::IsMember({"xyz", "dcd"}));
    app.add_option("--topology", topology_file,
                   "Topology file (required for dcd format)")
        ->check(CLI::ExistingFile);
    app.add_option("--frame", frame_number, "Frame indices");
    app.add_option("--atom", atom_number, "Atom indices");
    CLI11_PARSE(app, argc, argv);

    format::XyzFrame topology;
    std::vector<format::XyzFrame> xyz_frames;
    format::DcdTrajectory dcd;
    std::size_t frame_count = 0;

    if (input_format == "xyz") {
        auto input = format::LoadXyzFrames(input_file);
        if (!input || input.value().empty()) {
            std::cerr << "extract-xyz: unable to read XYZ frames\n";
            return 1;
        }
        topology = input.value().front();
        frame_count = input.value().size();
        xyz_frames = std::move(input.value());
    } else {
        if (topology_file.empty()) {
            std::cerr << "extract-xyz: --topology is required for DCD input\n";
            return 1;
        }
        if (topology_file.size() >= 4 &&
            topology_file.substr(topology_file.size() - 4) == ".pdb") {
            auto pdb = format::LoadPdb(topology_file);
            if (!pdb) {
                std::cerr << "extract-xyz: " << pdb.error().message << '\n';
                return 1;
            }
            for (const auto &atom : pdb.value().atoms) {
                topology.atoms.push_back({.element = atom.element,
                                          .position = atom.pos_angstrom,
                                          .force = {},
                                          .extra = ""});
            }
        } else {
            auto xyz = format::LoadXyz(topology_file);
            if (!xyz) {
                std::cerr << "extract-xyz: " << xyz.error().message << '\n';
                return 1;
            }
            topology = std::move(xyz.value());
        }

        auto input = format::LoadDcd(input_file);
        if (!input) {
            std::cerr << "extract-xyz: " << input.error().message << '\n';
            return 1;
        }
        if (input.value().frames.empty() ||
            input.value().header.natoms != topology.atoms.size()) {
            std::cerr << "extract-xyz: DCD and topology atom counts differ\n";
            return 1;
        }
        frame_count = input.value().frames.size();
        dcd = std::move(input.value());
    }

    auto frame_indices = ParseIndices(frame_number, frame_count);
    auto atom_indices = ParseIndices(atom_number, topology.atoms.size());
    if (!frame_indices || !atom_indices) {
        std::cerr << "extract-xyz: invalid frame or atom selection\n";
        return 1;
    }
    auto selected = SelectAtoms(topology, *atom_indices);
    if (!selected) {
        std::cerr << "extract-xyz: invalid atom selection\n";
        return 1;
    }

    for (const auto frame_index : *frame_indices) {
        auto frame = *selected;

        for (std::size_t index = 0; index < atom_indices->size(); ++index) {
            const auto atom_index = (*atom_indices)[index];
            if (input_format == "xyz") {
                if (atom_index >= xyz_frames[frame_index].atoms.size()) {
                    std::cerr << "extract-xyz: atom selection exceeds frame "
                              << frame_index + 1 << '\n';
                    return 1;
                }
                frame.atoms[index].position =
                    xyz_frames[frame_index].atoms[atom_index].position;
            } else {
                frame.atoms[index].position =
                    dcd.frames[frame_index].pos_angstrom[atom_index];
            }
        }

        const auto path =
            output_prefix + std::to_string(frame_index + 1) + ".xyz";
        std::ofstream output{path};
        if (!output) {
            std::cerr << "extract-xyz: could not open " << path << '\n';
            return 1;
        }
        format::WriteXyz(output, frame,
                         {.coordinate_width = 15, .precision = 7});
        if (!output) return 1;
    }
    return 0;
}
