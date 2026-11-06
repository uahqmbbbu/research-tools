module;

#include <algorithm>
#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

module fragment.nucleic;

import base.geometry;
import base.result;
import format.pdb;

namespace fragment {

struct GroupBoundaryAtoms {
    int c3 = -1;
    int o3 = -1;
    int p = -1;
};

struct Chain {
    std::vector<std::vector<int>> groups;
    std::vector<GroupBoundaryAtoms> boundary_atoms;
    std::vector<int> residue_ids;
};

auto FindAtom(const format::PdbDocument &document,
              const std::vector<int> &group, const std::string &name) -> int {
    for (const int atom : group) {
        if (document.atoms[atom].name == name) return atom;
    }
    return -1;
}

auto BuildChain(const format::PdbDocument &document,
                const std::vector<std::pair<int, int>> &regions, int region)
    -> base::Result<Chain> {
    std::map<int, std::vector<int>> residue_groups;
    const auto begin = regions[region].first;
    const auto end = regions[region].second;
    for (int atom = begin; atom <= end; ++atom) {
        residue_groups[document.atoms[atom].residue_seq].push_back(atom);
    }

    if (residue_groups.size() < 3) {
        return base::failure<Chain>(base::ErrorKind::InvalidFormat,
                                    "NucleicFragment: region " +
                                        std::to_string(region + 1) +
                                        " needs at least three nucleotides");
    }

    Chain chain;
    for (const auto &residue : residue_groups) {
        const auto &atoms = residue.second;
        GroupBoundaryAtoms boundary;
        boundary.c3 = FindAtom(document, atoms, "C3'");
        boundary.o3 = FindAtom(document, atoms, "O3'");
        boundary.p = FindAtom(document, atoms, "P");
        if (boundary.c3 < 0 || boundary.o3 < 0) {
            return base::failure<Chain>(base::ErrorKind::InvalidFormat,
                                        "NucleicFragment: residue " +
                                            std::to_string(residue.first) +
                                            " lacks C3' or O3'");
        }
        chain.residue_ids.push_back(residue.first);
        chain.groups.push_back(atoms);
        chain.boundary_atoms.push_back(boundary);
    }
    return chain;
}

auto BuildNucleicChains(const format::PdbDocument &document,
                        const std::vector<std::pair<int, int>> &regions)
    -> base::Result<std::vector<Chain>> {
    const int atom_count = static_cast<int>(document.atoms.size());
    if (atom_count == 0) {
        return base::failure<std::vector<Chain>>(
            base::ErrorKind::InvalidFormat, "NucleicFragment: empty PDB file");
    }
    if (regions.empty()) {
        return base::failure<std::vector<Chain>>(
            base::ErrorKind::InvalidFormat,
            "NucleicFragment: empty nucleic acid region");
    }

    std::vector<int> coverage(atom_count, 0);
    for (std::size_t region = 0; region < regions.size(); ++region) {
        const auto begin = regions[region].first;
        const auto end = regions[region].second;
        if (begin < 0 || end < begin || end >= atom_count) {
            return base::failure<std::vector<Chain>>(
                base::ErrorKind::InvalidFormat,
                "NucleicFragment: invalid atom region " +
                    std::to_string(region + 1));
        }
        for (int atom = begin; atom <= end; ++atom) ++coverage[atom];
    }
    for (const int count : coverage) {
        if (count != 1) {
            return base::failure<std::vector<Chain>>(
                base::ErrorKind::InvalidFormat,
                "NucleicFragment: regions must cover every atom exactly once");
        }
    }

    std::vector<Chain> chains;
    chains.reserve(regions.size());
    for (std::size_t region = 0; region < regions.size(); ++region) {
        auto chain = BuildChain(document, regions, static_cast<int>(region));
        if (!chain) return chain.error();
        chains.push_back(std::move(chain.value()));
    }
    return chains;
}

constexpr double OHLength = 0.98;
constexpr double CHLength = 1.09;
constexpr double PHLength = 1.42;
constexpr double TwoBodyCutoff2 = 64.0;

auto BuildRegionFragments(int region, const Chain &chain)
    -> std::vector<FragUnit> {
    std::vector<FragUnit> frags;
    const int count = static_cast<int>(chain.groups.size());

    auto append_residue = [](FragUnit &frag, const Chain &chain,
                             int residue) -> void {
        if (residue > 0) {
            frag.atoms.push_back(chain.boundary_atoms[residue - 1].o3);
        }
        const int o3 = chain.boundary_atoms[residue].o3;
        const bool is_last =
            residue + 1 == static_cast<int>(chain.groups.size());
        for (const int atom : chain.groups[residue]) {
            if (atom == o3 && !is_last) continue;
            frag.atoms.push_back(atom);
        }
    };

    for (int index = 1; index <= count - 2; ++index) {
        FragUnit frag{.type = FragmentType::CHAIN_MAIN,
                      .region = region,
                      .residue_id = chain.residue_ids[index],
                      .residue_id2 = -1,
                      .atoms = {},
                      .addh = {}};
        append_residue(frag, chain, index - 1);
        append_residue(frag, chain, index);
        append_residue(frag, chain, index + 1);
        std::sort(frag.atoms.begin(), frag.atoms.end());
        if (index != 1) {
            frag.addh.push_back({chain.boundary_atoms[index - 2].o3,
                                 {chain.boundary_atoms[index - 2].c3},
                                 OHLength});
        }
        if (index != count - 2) {
            frag.addh.push_back({chain.boundary_atoms[index + 1].c3,
                                 {chain.boundary_atoms[index + 1].o3},
                                 CHLength});
        }
        frags.push_back(std::move(frag));
    }

    for (int index = 1; index <= count - 3; ++index) {
        FragUnit frag{.type = FragmentType::CHAIN_OVERLAP,
                      .region = region,
                      .residue_id = chain.residue_ids[index],
                      .residue_id2 = -1,
                      .atoms = {},
                      .addh = {}};
        append_residue(frag, chain, index);
        append_residue(frag, chain, index + 1);
        std::sort(frag.atoms.begin(), frag.atoms.end());
        frag.addh.push_back({chain.boundary_atoms[index - 1].o3,
                             {chain.boundary_atoms[index - 1].c3},
                             OHLength});
        frag.addh.push_back({chain.boundary_atoms[index + 1].c3,
                             {chain.boundary_atoms[index + 1].o3},
                             CHLength});
        frags.push_back(std::move(frag));
    }
    return frags;
}

auto ResiduesClose(const format::PdbDocument &document, const Chain &first,
                   int residue_i, const Chain &second, int residue_j) -> bool {
    for (const int atom_i : first.groups[residue_i]) {
        for (const int atom_j : second.groups[residue_j]) {
            if (base::SquaredDistance(document.atoms[atom_i].pos_angstrom,
                                      document.atoms[atom_j].pos_angstrom) <
                TwoBodyCutoff2) {
                return true;
            }
        }
    }
    return false;
}

auto BuildTwoBodyFragment(int region, const Chain &first, int residue_i,
                          const Chain &second, int residue_j) -> FragUnit {
    FragUnit frag{.type = FragmentType::TWO_BODY,
                  .region = region,
                  .residue_id = first.residue_ids[residue_i],
                  .residue_id2 = -1,
                  .atoms = {},
                  .addh = {}};
    frag.residue_id2 = second.residue_ids[residue_j];
    frag.atoms = first.groups[residue_i];
    const auto &second_atoms = second.groups[residue_j];
    frag.atoms.insert(frag.atoms.end(), second_atoms.begin(),
                      second_atoms.end());
    std::sort(frag.atoms.begin(), frag.atoms.end());

    const auto append_residue_caps = [&](const Chain &chain, int residue) {
        if (residue > 0) {
            frag.addh.push_back({chain.boundary_atoms[residue].p,
                                 {chain.boundary_atoms[residue - 1].o3},
                                 PHLength});
        }
        if (residue + 1 < static_cast<int>(chain.groups.size())) {
            frag.addh.push_back({chain.boundary_atoms[residue].o3,
                                 {chain.boundary_atoms[residue + 1].p},
                                 OHLength});
        }
    };
    append_residue_caps(first, residue_i);
    append_residue_caps(second, residue_j);
    return frag;
}

auto BuildTwoBodyFragments(const format::PdbDocument &document,
                           const std::vector<Chain> &chains)
    -> std::vector<FragUnit> {
    std::vector<FragUnit> frags;
    for (std::size_t chain_i = 0; chain_i < chains.size(); ++chain_i) {
        for (std::size_t chain_j = chain_i; chain_j < chains.size();
             ++chain_j) {
            const bool same_chain = chain_i == chain_j;
            const auto &first = chains[chain_i];
            const auto &second = chains[chain_j];
            for (std::size_t i = 0; i < first.groups.size(); ++i) {
                const std::size_t j_begin = same_chain ? i + 1 : 0;
                for (std::size_t j = j_begin; j < second.groups.size(); ++j) {
                    if (same_chain &&
                        second.residue_ids[j] - first.residue_ids[i] < 3) {
                        continue;
                    }

                    if (!ResiduesClose(document, first, static_cast<int>(i),
                                       second, static_cast<int>(j))) {
                        continue;
                    }
                    frags.push_back(BuildTwoBodyFragment(
                        same_chain ? static_cast<int>(chain_i) : -1, first,
                        static_cast<int>(i), second, static_cast<int>(j)));
                }
            }
        }
    }
    return frags;
}

auto CapHydrogenPosition(const base::Vec3 &pos_main, const base::Vec3 &pos_con,
                         double length) -> base::Vec3 {
    const auto delta = pos_con - pos_main;
    return pos_main + delta * (length / base::Distance(pos_main, pos_con));
}

auto BuildNucleicFragments(const format::PdbDocument &document,
                           const std::vector<std::pair<int, int>> &regions)
    -> base::Result<std::vector<FragUnit>> {
    auto chains = BuildNucleicChains(document, regions);
    if (!chains) return chains.error();

    std::vector<FragUnit> frags;
    for (std::size_t region = 0; region < chains.value().size(); ++region) {
        auto region_frags = BuildRegionFragments(static_cast<int>(region),
                                                 chains.value()[region]);
        for (auto &frag : region_frags) frags.push_back(std::move(frag));
    }
    auto two_body_frags = BuildTwoBodyFragments(document, chains.value());
    for (auto &frag : two_body_frags) frags.push_back(std::move(frag));
    return frags;
}

} // namespace fragment
