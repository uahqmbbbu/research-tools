#include "CLI11.hpp"

#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>

import format.dcd;
import format.xyz;

int main(int argc, char *argv[]) {
    CLI::App app{"Transform multi frame xyz to dcd."};
    std::string input_xyz;
    std::string frame_range;
    std::string output_dcd = "./output.dcd";
    app.add_option("--input", input_xyz, "Input xyz file")
        ->required()
        ->check(CLI::ExistingFile);
    app.add_option("--range", frame_range,
                   "Frame range, start from 1, example: \"1:11\"");
    app.add_option("--output", output_dcd, "Output dcd file");
    CLI11_PARSE(app, argc, argv);

    auto xyz = format::LoadXyzFrames(input_xyz);
    if (!xyz) {
        std::cerr << "xyz2dcd: " << xyz.error().message;
        if (xyz.error().line != 0) {
            std::cerr << " at line " << xyz.error().line;
        }
        std::cerr << '\n';
        return 1;
    }

    const auto &frames = xyz.value();
    if (frames.empty()) {
        std::cerr << "xyz2dcd: input contains no frames\n";
        return 1;
    }

    int begin = 1;
    int end = static_cast<int>(frames.size());
    if (frame_range.empty()) {
        std::cout << "No range specified. Converting all " << end << " frames."
                  << std::endl;
    } else if (std::sscanf(frame_range.c_str(), "%d:%d", &begin, &end) != 2) {
        std::cerr << "xyz2dcd: invalid frame range\n";
        return 1;
    }

    if (begin > end || begin < 1) {
        std::cerr << "xyz2dcd: invalid range; require 1 <= begin <= end\n";
        return 1;
    }
    if (begin > static_cast<int>(frames.size())) {
        std::cerr << "xyz2dcd: range begin exceeds total frames ("
                  << frames.size() << ")\n";
        return 1;
    }
    if (end > static_cast<int>(frames.size())) {
        std::cerr << "Warning: Range end (" << end << ") exceeds total frames ("
                  << frames.size() << "). Truncating." << std::endl;
        end = static_cast<int>(frames.size());
    }

    const auto natoms =
        frames[static_cast<std::size_t>(begin - 1)].atoms.size();
    if (natoms == 0) {
        std::cerr << "xyz2dcd: input frame contains no atoms\n";
        return 1;
    }

    format::DcdTrajectory trajectory;
    auto &header = trajectory.header;
    header.frame_count = static_cast<std::uint32_t>(end - begin + 1);
    header.initial_step = 1;
    header.steps_between_frames = 1;
    header.version = 24;
    header.is_charmm = true;
    header.titles = {"meika Created from XYZ file", "Frame range applied"};
    header.natoms = natoms;
    trajectory.frames.reserve(header.frame_count);

    for (int frame_index = begin - 1; frame_index < end; ++frame_index) {
        const auto &xyz_frame = frames[static_cast<std::size_t>(frame_index)];
        if (xyz_frame.atoms.size() != natoms) {
            std::cerr << "xyz2dcd: atom count mismatch at frame "
                      << frame_index + 1 << "\n";
            return 1;
        }

        format::DcdFrame dcd_frame;
        dcd_frame.pos_angstrom.reserve(natoms);
        for (const auto &atom : xyz_frame.atoms) {
            dcd_frame.pos_angstrom.push_back(atom.position);
        }
        trajectory.frames.push_back(std::move(dcd_frame));
    }

    std::ofstream output{output_dcd, std::ios::binary};
    if (!output) {
        std::cerr << "xyz2dcd: could not open output file " << output_dcd
                  << '\n';
        return 1;
    }
    format::WriteDcd(output, trajectory);
    if (!output) {
        std::cerr << "xyz2dcd: failed while writing output file " << output_dcd
                  << '\n';
        return 1;
    }
    return 0;
}
