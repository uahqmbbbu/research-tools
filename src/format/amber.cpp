module;

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <istream>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

module format.amber;

import base.result;
import base.text;

namespace format {

using base::ErrorKind;
using base::failure;
using base::Result;
namespace text = base::text;

struct SectionFormat {
    std::size_t repeat;
    char kind;
    std::size_t width;
    std::optional<std::size_t> precision;
};

auto ParseFormat(const std::string &line) -> std::optional<SectionFormat> {
    const auto open = line.find('(');
    const auto close = line.find(')', open == std::string::npos ? 0 : open + 1);
    if (open == std::string::npos || close == std::string::npos) {
        return std::nullopt;
    }

    const auto body = std::string_view{line}.substr(open + 1, close - open - 1);
    const auto kind_position = body.find_first_of("IiEeDdFfAa");
    if (kind_position == std::string_view::npos) return std::nullopt;

    std::size_t repeat = 1;
    if (const auto repeat_text = body.substr(0, kind_position);
        !repeat_text.empty()) {
        const auto parsed = text::ParseSize(repeat_text);
        if (!parsed || *parsed == 0) return std::nullopt;
        repeat = *parsed;
    }

    auto width_text = body.substr(kind_position + 1);
    std::optional<std::size_t> precision;
    if (const auto decimal = width_text.find('.');
        decimal != std::string_view::npos) {
        precision = text::ParseSize(width_text.substr(decimal + 1));
        if (!precision) return std::nullopt;
        width_text = width_text.substr(0, decimal);
    }
    const auto width = text::ParseSize(width_text);
    if (!width || *width == 0) return std::nullopt;

    return SectionFormat{
        .repeat = repeat,
        .kind = text::ToUpper(body[kind_position]),
        .width = *width,
        .precision = precision,
    };
}

auto FindSection(std::istream &input, std::string_view name)
    -> Result<SectionFormat> {
    const auto flag = "%FLAG " + std::string{name};
    std::string line;
    while (std::getline(input, line)) {
        if (text::Trim(line) != flag) continue;
        if (!std::getline(input, line)) {
            return failure<SectionFormat>(ErrorKind::UnexpectedEnd,
                                          "Missing Amber format for " + flag);
        }
        auto format = ParseFormat(line);
        if (!format) {
            return failure<SectionFormat>(ErrorKind::InvalidFormat,
                                          "Invalid Amber format for " + flag);
        }
        return *format;
    }
    return failure<SectionFormat>(ErrorKind::InvalidFormat,
                                  "Missing Amber " + flag);
}

template <typename T>
auto ReadSection(std::istream &input, std::string_view name, std::size_t count)
    -> Result<std::vector<T>> {
    auto format = FindSection(input, name);
    if (!format) return format.error();

    const auto kind = format.value().kind;
    const bool valid_kind = [&] {
        if constexpr (std::is_same_v<T, int>) {
            return kind == 'I';
        } else if constexpr (std::is_same_v<T, double>) {
            return kind == 'E' || kind == 'D' || kind == 'F';
        } else {
            return kind == 'A';
        }
    }();
    if (!valid_kind) {
        return failure<std::vector<T>>(ErrorKind::InvalidFormat,
                                       "Unexpected Amber section type");
    }

    std::vector<T> values;
    values.reserve(count);
    std::string line;
    while (values.size() < count && std::getline(input, line)) {
        if (text::StartsWith(line, "%FLAG")) break;
        for (std::size_t index = 0;
             index < format.value().repeat && values.size() < count; ++index) {

            const auto offset = index * format.value().width;
            const auto field = text::Field(line, offset, format.value().width);
            if (field.empty()) continue;

            if constexpr (std::is_same_v<T, std::string>) {
                values.emplace_back(field);
            } else {
                std::optional<T> value;
                if constexpr (std::is_same_v<T, int>) {
                    value = text::ParseInt(field);
                } else {
                    value = text::ParseDouble(field);
                }
                if (!value) {
                    return failure<std::vector<T>>(
                        ErrorKind::InvalidNumber,
                        "Invalid value in Amber section " + std::string{name});
                }
                values.push_back(*value);
            }
        }
    }
    if (values.size() != count) {
        return failure<std::vector<T>>(ErrorKind::SizeMismatch,
                                       "Incomplete Amber section " +
                                           std::string{name});
    }
    return values;
}

auto ReadPrmtop(std::istream &input) -> Result<AmberPrmtop> {
    auto pointers = ReadSection<int>(input, "POINTERS", 2);
    if (!pointers) return pointers.error();
    if (pointers.value()[0] <= 0 || pointers.value()[1] <= 0) {
        return failure<AmberPrmtop>(ErrorKind::InvalidFormat,
                                    "Invalid Amber POINTERS section");
    }

    const auto atom_count = static_cast<std::size_t>(pointers.value()[0]);
    const auto type_count = static_cast<std::size_t>(pointers.value()[1]);

    auto names = ReadSection<std::string>(input, "ATOM_NAME", atom_count);
    auto charges = ReadSection<double>(input, "CHARGE", atom_count);
    auto types = ReadSection<int>(input, "ATOM_TYPE_INDEX", atom_count);
    auto nonbonded = ReadSection<int>(input, "NONBONDED_PARM_INDEX",
                                      type_count * type_count);
    const auto pair_count = type_count * (type_count + 1) / 2;
    auto a_coefficients =
        ReadSection<double>(input, "LENNARD_JONES_ACOEF", pair_count);
    auto b_coefficients =
        ReadSection<double>(input, "LENNARD_JONES_BCOEF", pair_count);

    if (!names) return names.error();
    if (!charges) return charges.error();
    if (!types) return types.error();
    if (!nonbonded) return nonbonded.error();
    if (!a_coefficients) return a_coefficients.error();
    if (!b_coefficients) return b_coefficients.error();

    return AmberPrmtop{
        .atom_count = atom_count,
        .atom_type_count = type_count,
        .atom_names = std::move(names.value()),
        .raw_charges = std::move(charges.value()),
        .atom_type_indices = std::move(types.value()),
        .nonbonded_parameter_indices = std::move(nonbonded.value()),
        .lennard_jones_a_coefficients = std::move(a_coefficients.value()),
        .lennard_jones_b_coefficients = std::move(b_coefficients.value()),
    };
}

auto LoadPrmtop(const std::filesystem::path &path) -> Result<AmberPrmtop> {
    std::ifstream input{path};
    if (!input) {
        return failure<AmberPrmtop>(ErrorKind::Io,
                                    "Unable to open Amber prmtop file: " +
                                        path.string());
    }
    return ReadPrmtop(input);
}

auto GetLennardJonesParameters(const AmberPrmtop &prmtop, std::size_t atom_a,
                               std::size_t atom_b)
    -> Result<AmberLennardJonesParameters> {
    if (atom_a >= prmtop.atom_count || atom_b >= prmtop.atom_count ||
        atom_a >= prmtop.atom_type_indices.size() ||
        atom_b >= prmtop.atom_type_indices.size()) {
        return failure<AmberLennardJonesParameters>(
            ErrorKind::InvalidFormat, "Amber atom index is out of range");
    }

    const int type_a = prmtop.atom_type_indices[atom_a];
    const int type_b = prmtop.atom_type_indices[atom_b];
    if (type_a < 1 || type_b < 1 ||
        static_cast<std::size_t>(type_a) > prmtop.atom_type_count ||
        static_cast<std::size_t>(type_b) > prmtop.atom_type_count) {
        return failure<AmberLennardJonesParameters>(
            ErrorKind::InvalidFormat, "Invalid Amber atom type index");
    }

    const auto nonbonded_index =
        static_cast<std::size_t>(type_a - 1) * prmtop.atom_type_count +
        static_cast<std::size_t>(type_b - 1);
    if (nonbonded_index >= prmtop.nonbonded_parameter_indices.size()) {
        return failure<AmberLennardJonesParameters>(
            ErrorKind::SizeMismatch,
            "Incomplete Amber nonbonded parameter table");
    }

    const int coefficient = prmtop.nonbonded_parameter_indices[nonbonded_index];
    if (coefficient < 1 ||
        static_cast<std::size_t>(coefficient) >
            prmtop.lennard_jones_a_coefficients.size() ||
        static_cast<std::size_t>(coefficient) >
            prmtop.lennard_jones_b_coefficients.size()) {
        return failure<AmberLennardJonesParameters>(
            ErrorKind::InvalidFormat,
            "Invalid Amber nonbonded parameter index");
    }

    const auto index = static_cast<std::size_t>(coefficient - 1);
    return AmberLennardJonesParameters{
        .a_coefficient = prmtop.lennard_jones_a_coefficients[index],
        .b_coefficient = prmtop.lennard_jones_b_coefficients[index],
    };
}

} // namespace format
