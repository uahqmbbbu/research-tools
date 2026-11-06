module;

#include <cstdint>
#include <utility>
#include <vector>

export module fragment.nucleic;

import base.geometry;
import base.result;
import format.pdb;

namespace fragment {

export enum class FragmentType : std::uint8_t {
    CHAIN_MAIN,
    CHAIN_OVERLAP,
    TWO_BODY,
    THREE_BODY
};

export struct GhostH {
    int root;
    std::vector<int> con;
    double blength;
};

export struct FragUnit {
    FragmentType type;
    int region;
    int residue_id;
    int residue_id2 = -1;

    std::vector<int> atoms;
    std::vector<GhostH> addh;
};

export auto CapHydrogenPosition(const base::Vec3 &pos_main,
                                const base::Vec3 &pos_con, double length)
    -> base::Vec3;

export auto
BuildNucleicFragments(const format::PdbDocument &document,
                      const std::vector<std::pair<int, int>> &regions)
    -> base::Result<std::vector<FragUnit>>;

} // namespace fragment
