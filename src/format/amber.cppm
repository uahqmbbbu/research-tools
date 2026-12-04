module;

#include <cstddef>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>

export module format.amber;

import base.result;

namespace format {

using base::Result;

export struct AmberPrmtop {
    std::size_t atom_count = 0;
    std::size_t atom_type_count = 0;
    std::vector<std::string> atom_names;
    std::vector<double> raw_charges;
    std::vector<int> atom_type_indices;
    std::vector<int> nonbonded_parameter_indices;
    std::vector<double> lennard_jones_a_coefficients;
    std::vector<double> lennard_jones_b_coefficients;
};

export auto ReadPrmtop(std::istream &input) -> Result<AmberPrmtop>;
export auto LoadPrmtop(const std::filesystem::path &path)
    -> Result<AmberPrmtop>;

export struct AmberLennardJonesParameters {
    double a_coefficient = 0.0;
    double b_coefficient = 0.0;
};

export auto GetLennardJonesParameters(const AmberPrmtop &prmtop,
                                      std::size_t atom_a, std::size_t atom_b)
    -> Result<AmberLennardJonesParameters>;

} // namespace format
