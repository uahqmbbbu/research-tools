module;

#include <cstddef>
#include <filesystem>
#include <istream>
#include <ostream>
#include <string>
#include <vector>

export module format.xyz;

import base.geometry;
import base.result;

namespace format {

using base::Result;
using base::Vec3;

export struct XyzAtom {
    std::string element;
    Vec3 position;
    Vec3 force;
    std::string extra;
};

export struct XyzFrame {
    std::string comment;
    std::vector<XyzAtom> atoms;
};

export struct XyzWriteOptions {
    int element_width = 0;
    int coordinate_width = 15;
    int precision = 7;
    bool include_forces = false;
    int force_width = 20;
    int force_precision = 12;
};

export auto ReadXyz(std::istream &input) -> Result<XyzFrame>;
export auto ReadXyzFrames(std::istream &input) -> Result<std::vector<XyzFrame>>;
export auto LoadXyz(const std::filesystem::path &path) -> Result<XyzFrame>;
export auto LoadXyzFrames(const std::filesystem::path &path)
    -> Result<std::vector<XyzFrame>>;

export auto WriteXyz(std::ostream &output, const XyzFrame &frame,
                     const XyzWriteOptions &options = {}) -> void;

} // namespace format
