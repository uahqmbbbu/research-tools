module;

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

export module format.dcd;

import base.geometry;
import base.result;

namespace format {

using base::Result;
using base::UnitCell;
using base::Vec3;

export struct DcdHeader {
    std::uint32_t frame_count = 0;
    std::uint32_t initial_step = 0;
    std::uint32_t steps_between_frames = 0;
    std::uint32_t version = 0;
    double delta = 0.0;
    bool is_charmm = false;
    bool has_unitcell = false;
    bool has_4dims = false;
    std::vector<std::string> titles;
    std::size_t natoms = 0;
    std::size_t nfixed = 0;
    std::vector<int> free_indices;
};

export struct DcdFrame {
    std::vector<Vec3> pos_angstrom;
    std::optional<UnitCell> unitcell;
};

export struct DcdTrajectory {
    DcdHeader header;
    std::vector<DcdFrame> frames;
};

export auto ReadDcd(std::istream &input) -> Result<DcdTrajectory>;
export auto LoadDcd(const std::filesystem::path &path) -> Result<DcdTrajectory>;
export auto WriteDcd(std::ostream &output, const DcdTrajectory &trajectory)
    -> void;

} // namespace format
