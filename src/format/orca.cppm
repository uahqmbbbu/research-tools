module;

#include <filesystem>
#include <istream>
#include <vector>

export module format.orca;

import base.geometry;
import base.result;

namespace format {

using base::Result;
using base::Vec3;

export struct OrcaD4 {
    double energy_hartree = 0.0;
    std::vector<Vec3> gradients_hartree_per_bohr;
};

export auto ReadOrcaD4(std::istream &input) -> Result<OrcaD4>;
export auto LoadOrcaD4(const std::filesystem::path &path) -> Result<OrcaD4>;

} // namespace format
