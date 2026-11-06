module;

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <istream>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

module format.xyz;

import base.geometry;
import base.result;
import base.text;

namespace format {

using base::Error;
using base::ErrorKind;
using base::failure;
using base::Result;
using base::Vec3;
namespace text = base::text;

auto ReadFrame(std::istream &input, std::size_t &lineNumber)
    -> std::optional<Result<XyzFrame>> {
    std::string line;
    std::optional<std::size_t> natoms;

    while (std::getline(input, line)) {
        ++lineNumber;

        if (text::Trim(line).empty()) continue;
        natoms = text::ParseSize(line);
        if (!natoms) {
            return Result<XyzFrame>{Error{.kind = ErrorKind::InvalidNumber,
                                          .message = "Invalid XYZ atom count",
                                          .line = lineNumber}};
        }
        break;
    }
    if (!natoms) return std::nullopt;

    XyzFrame frame;
    if (!std::getline(input, frame.comment)) {
        return Result<XyzFrame>{Error{.kind = ErrorKind::UnexpectedEnd,
                                      .message = "Missing XYZ comment line",
                                      .line = lineNumber}};
    }
    ++lineNumber;
    if (!frame.comment.empty() && frame.comment.back() == '\r') {
        frame.comment.pop_back();
    }

    frame.atoms.reserve(*natoms);
    for (std::size_t index = 0; index < *natoms; ++index) {
        if (!std::getline(input, line)) {
            return Result<XyzFrame>{
                Error{.kind = ErrorKind::UnexpectedEnd,
                      .message = "Incomplete XYZ atom block",
                      .line = lineNumber}};
        }
        ++lineNumber;

        const auto fields = text::SplitWhitespace(line);
        if (fields.size() < 4) {
            return Result<XyzFrame>{Error{.kind = ErrorKind::InvalidFormat,
                                          .message = "Invalid XYZ atom line",
                                          .line = lineNumber}};
        }

        const auto x = text::ParseDouble(fields[1]);
        const auto y = text::ParseDouble(fields[2]);
        const auto z = text::ParseDouble(fields[3]);
        if (!x || !y || !z) {
            return Result<XyzFrame>{Error{.kind = ErrorKind::InvalidNumber,
                                          .message = "Invalid XYZ coordinate",
                                          .line = lineNumber}};
        }

        std::string extra;
        for (std::size_t field_idx = 4; field_idx < fields.size();
             ++field_idx) {
            if (!extra.empty()) extra.push_back(' ');
            extra += fields[field_idx];
        }
        frame.atoms.push_back(
            XyzAtom{.element = std::string{fields[0]},
                    .position = Vec3{.x = *x, .y = *y, .z = *z},
                    .force = {},
                    .extra = std::move(extra)});
    }
    return frame;
}

auto ReadXyz(std::istream &input) -> Result<XyzFrame> {
    std::size_t line_num = 0;
    auto frame = ReadFrame(input, line_num);
    if (!frame) {
        return failure<XyzFrame>(ErrorKind::UnexpectedEnd, "Empty XYZ input");
    }
    return std::move(*frame);
}

auto ReadXyzFrames(std::istream &input) -> Result<std::vector<XyzFrame>> {
    std::vector<XyzFrame> frames;
    std::size_t line_num = 0;
    while (true) {
        auto frame = ReadFrame(input, line_num);
        if (!frame) break;
        if (!*frame) return frame->error();
        frames.push_back(std::move(frame->value()));
    }
    return frames;
}

auto LoadXyz(const std::filesystem::path &path) -> Result<XyzFrame> {
    std::ifstream input{path};
    if (!input) {
        return failure<XyzFrame>(ErrorKind::Io,
                                 "Unable to open XYZ file: " + path.string());
    }
    return ReadXyz(input);
}

auto LoadXyzFrames(const std::filesystem::path &path)
    -> Result<std::vector<XyzFrame>> {
    std::ifstream input{path};
    if (!input) {
        return failure<std::vector<XyzFrame>>(
            ErrorKind::Io, "Unable to open XYZ file: " + path.string());
    }
    return ReadXyzFrames(input);
}

auto WriteXyz(std::ostream &output, const XyzFrame &frame,
              const XyzWriteOptions &options) -> void {
    std::size_t max_element_width = 0;
    for (const auto &atom : frame.atoms) {
        max_element_width = std::max(max_element_width, atom.element.size());
    }
    const auto element_width = options.element_width > 0
                                   ? options.element_width
                                   : static_cast<int>(max_element_width);

    output << frame.atoms.size() << '\n';
    output << frame.comment << '\n';
    for (const auto &atom : frame.atoms) {
        output << std::fixed << std::setprecision(options.precision);
        output << std::left << std::setw(element_width) << atom.element << ' ';
        output << std::right << std::setw(options.coordinate_width)
               << atom.position.x << ' ';
        output << std::right << std::setw(options.coordinate_width)
               << atom.position.y << ' ';
        output << std::right << std::setw(options.coordinate_width)
               << atom.position.z;
        if (options.include_forces) {
            output << std::setprecision(options.force_precision);
            output << ' ' << std::right << std::setw(options.force_width)
                   << atom.force.x;
            output << ' ' << std::right << std::setw(options.force_width)
                   << atom.force.y;
            output << ' ' << std::right << std::setw(options.force_width)
                   << atom.force.z;
        }
        if (!atom.extra.empty()) output << ' ' << atom.extra;
        output << '\n';
    }
}

} // namespace format
