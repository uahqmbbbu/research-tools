module;

#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <string_view>

export module base.element;

import base.result;
import base.text;

namespace base {

export struct ElementMass {
    double mass;
    int atomic_number;
};

export constexpr std::array<ElementMass, 9> ELEMENT_MASSES{{
    {.mass = 1.008, .atomic_number = 1},
    {.mass = 12.011, .atomic_number = 6},
    {.mass = 14.007, .atomic_number = 7},
    {.mass = 15.999, .atomic_number = 8},
    {.mass = 22.99, .atomic_number = 11},
    {.mass = 30.974, .atomic_number = 15},
    {.mass = 32.06, .atomic_number = 16},
    {.mass = 35.45, .atomic_number = 17},
    {.mass = 39.0983, .atomic_number = 19},
}};

export constexpr std::array<std::string_view, 119> ELEMENT_SYMBOLS{
    "Xx", "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na",
    "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",
    "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br",
    "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag",
    "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr",
    "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi",
    "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am",
    "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh",
    "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};

auto NormalizeSymbol(std::string_view symbol) -> std::string {
    if (symbol.empty()) return {};
    std::string normalized(1, text::ToUpper(symbol.front()));
    for (const char c : symbol.substr(1))
        normalized.push_back(text::ToLower(c));
    return normalized;
}

export auto AtomicNumberFromElement(std::string_view symbol) -> int {
    const auto normalized = NormalizeSymbol(symbol);
    for (std::size_t index = 1; index < ELEMENT_SYMBOLS.size(); ++index) {
        if (ELEMENT_SYMBOLS[index] == normalized)
            return static_cast<int>(index);
    }
    return 0;
}

export auto AtomicNumberFromMass(double mass, int atom) -> Result<int> {
    int atomic_number = 0;
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto &element : ELEMENT_MASSES) {
        const double difference = std::abs(mass - element.mass);
        if (difference < nearest) {
            nearest = difference;
            atomic_number = element.atomic_number;
        }
    }
    if (nearest > 0.05) {
        return failure<int>(ErrorKind::InvalidNumber,
                            "Cannot infer atomic number from mass " +
                                std::to_string(mass) + " at atom " +
                                std::to_string(atom));
    }
    return atomic_number;
}

export auto ElementFromAtomicNumber(int number) -> std::string_view {
    if (number < 1 || number >= static_cast<int>(ELEMENT_SYMBOLS.size())) {
        return {};
    }
    return ELEMENT_SYMBOLS[static_cast<std::size_t>(number)];
}

} // namespace base
