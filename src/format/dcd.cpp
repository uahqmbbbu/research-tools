module;

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <istream>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

module format.dcd;

import base.geometry;
import base.result;
import base.text;

namespace format {

using base::ErrorKind;
using base::failure;
using base::Result;
using base::UnitCell;
using base::Vec3;
namespace text = base::text;

using Bytes = std::vector<std::byte>;

enum class Endian : std::uint8_t { Little, Big };
enum class RecordWidth : std::uint8_t { Bit32, Bit64 };

struct DcdLayout {
    Endian endian;
    RecordWidth width;
};

struct DcdReadState {
    DcdLayout layout;
    DcdHeader header;
    std::vector<Vec3> fixed_positions;
};

template <typename T> auto Decode(const std::byte *data, Endian endian) -> T {
    std::array<std::byte, sizeof(T)> bytes;
    std::memcpy(bytes.data(), data, sizeof(T));
    if ((endian == Endian::Little) !=
        (std::endian::native == std::endian::little)) {
        std::ranges::reverse(bytes);
    }
    T value;
    std::memcpy(&value, bytes.data(), sizeof(T));
    return value;
}

template <typename T>
auto Decode(const Bytes &data, std::size_t offset, Endian endian) -> T {
    return Decode<T>(data.data() + offset, endian);
}

auto ReadDcdHeader(std::istream &input) -> Result<DcdReadState> {
    std::array<std::byte, 8> initial{};
    input.read(reinterpret_cast<char *>(initial.data()), initial.size());
    if (input.gcount() != static_cast<std::streamsize>(initial.size())) {
        return failure<DcdReadState>(ErrorKind::UnexpectedEnd,
                                     "Missing DCD header");
    }

    Endian endian;
    RecordWidth width;
    Bytes header_record;
    if (Decode<std::uint32_t>(initial.data(), Endian::Little) == 84 &&
        std::memcmp(initial.data() + 4, "CORD", 4) == 0) {
        endian = Endian::Little;
        width = RecordWidth::Bit32;
    } else if (Decode<std::uint32_t>(initial.data(), Endian::Big) == 84 &&
               std::memcmp(initial.data() + 4, "CORD", 4) == 0) {
        endian = Endian::Big;
        width = RecordWidth::Bit32;
    } else if (Decode<std::uint64_t>(initial.data(), Endian::Little) == 84) {
        endian = Endian::Little;
        width = RecordWidth::Bit64;
    } else if (Decode<std::uint64_t>(initial.data(), Endian::Big) == 84) {
        endian = Endian::Big;
        width = RecordWidth::Bit64;
    } else {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Unrecognized DCD header");
    }

    if (width == RecordWidth::Bit32) {
        header_record.resize(4);
        std::memcpy(header_record.data(), initial.data() + 4, 4);
    }

    const auto header_offset = header_record.size();
    header_record.resize(84);
    input.read(reinterpret_cast<char *>(header_record.data() + header_offset),
               84 - static_cast<std::streamsize>(header_offset));
    if (input.gcount() != static_cast<std::streamsize>(84 - header_offset)) {
        return failure<DcdReadState>(ErrorKind::UnexpectedEnd,
                                     "Incomplete DCD header");
    }

    const auto marker_width = width == RecordWidth::Bit32 ? 4 : 8;
    std::array<std::byte, 8> marker{};
    input.read(reinterpret_cast<char *>(marker.data()), marker_width);
    if (input.gcount() != static_cast<std::streamsize>(marker_width)) {
        return failure<DcdReadState>(ErrorKind::UnexpectedEnd,
                                     "Missing DCD header trailing marker");
    }

    const auto trailing = marker_width == 4
                              ? Decode<std::uint32_t>(marker.data(), endian)
                              : Decode<std::uint64_t>(marker.data(), endian);
    if (trailing != 84 || std::memcmp(header_record.data(), "CORD", 4) != 0) {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Invalid DCD header record");
    }

    DcdReadState state{.layout = DcdLayout{.endian = endian, .width = width},
                       .header = DcdHeader{},
                       .fixed_positions = {}};
    auto &header = state.header;

    std::array<std::int32_t, 20> control{};
    for (std::size_t index = 0; index < control.size(); ++index) {
        control[index] =
            Decode<std::int32_t>(header_record, 4 + index * 4, endian);
    }
    if (control[0] < 0 || control[1] < 0 || control[2] < 0 || control[8] < 0) {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Invalid DCD control values");
    }

    header.frame_count = static_cast<std::uint32_t>(control[0]);
    header.initial_step = static_cast<std::uint32_t>(control[1]);
    header.steps_between_frames = static_cast<std::uint32_t>(control[2]);
    header.is_charmm = control[19] != 0;
    header.version = static_cast<std::uint32_t>(control[19]);
    header.has_unitcell = header.is_charmm && control[10] != 0;
    header.has_4dims = header.is_charmm && control[11] == 1;
    header.nfixed = static_cast<std::size_t>(control[8]);
    header.delta =
        header.is_charmm
            ? static_cast<double>(Decode<float>(header_record, 40, endian))
            : Decode<double>(header_record, 40, endian);

    auto ReadRecord = [&]() -> Result<Bytes> {
        std::array<std::byte, 8> marker{};
        input.read(reinterpret_cast<char *>(marker.data()), marker_width);
        if (input.gcount() != static_cast<std::streamsize>(marker_width)) {
            return failure<Bytes>(ErrorKind::UnexpectedEnd,
                                  "Missing DCD record marker");
        }

        const auto length = marker_width == 4
                                ? Decode<std::uint32_t>(marker.data(), endian)
                                : Decode<std::uint64_t>(marker.data(), endian);

        Bytes data(static_cast<std::size_t>(length));
        if (length > 0) {
            input.read(reinterpret_cast<char *>(data.data()),
                       static_cast<std::streamsize>(length));
            if (input.gcount() != static_cast<std::streamsize>(length)) {
                return failure<Bytes>(ErrorKind::UnexpectedEnd,
                                      "Incomplete DCD record");
            }
        }

        input.read(reinterpret_cast<char *>(marker.data()), marker_width);
        if (input.gcount() != static_cast<std::streamsize>(marker_width)) {
            return failure<Bytes>(ErrorKind::UnexpectedEnd,
                                  "Missing DCD trailing marker");
        }

        const auto trailing =
            marker_width == 4 ? Decode<std::uint32_t>(marker.data(), endian)
                              : Decode<std::uint64_t>(marker.data(), endian);
        if (trailing != length) {
            return failure<Bytes>(ErrorKind::InvalidFormat,
                                  "Mismatched DCD record markers");
        }
        return data;
    };

    auto title_record = ReadRecord();
    if (!title_record) return title_record.error();
    if (title_record.value().size() < 4) {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Invalid DCD title record");
    }

    const auto title_count =
        Decode<std::int32_t>(title_record.value(), 0, endian);
    if (title_count < 0 || title_record.value().size() !=
                               4 + static_cast<std::size_t>(title_count) * 80) {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Invalid DCD title record");
    }

    header.titles.reserve(static_cast<std::size_t>(title_count));
    for (std::int32_t index = 0; index < title_count; ++index) {
        const auto offset = 4 + static_cast<std::size_t>(index) * 80;
        std::string title(80, '\0');
        std::memcpy(title.data(), title_record.value().data() + offset, 80);
        title.resize(std::strlen(title.c_str()));
        header.titles.emplace_back(text::Trim(title));
    }

    auto atom_record = ReadRecord();
    if (!atom_record) return atom_record.error();
    if (atom_record.value().size() != 4) {
        return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                     "Invalid DCD atom-count record");
    }

    const auto natoms = Decode<std::int32_t>(atom_record.value(), 0, endian);
    if (natoms <= 0 || header.nfixed > static_cast<std::size_t>(natoms)) {
        return failure<DcdReadState>(ErrorKind::InvalidNumber,
                                     "Invalid DCD atom counts");
    }
    header.natoms = static_cast<std::size_t>(natoms);

    const auto free_count = header.natoms - header.nfixed;
    if (header.nfixed != 0) {
        auto index_record = ReadRecord();
        if (!index_record) return index_record.error();
        if (index_record.value().size() != free_count * sizeof(std::int32_t)) {
            return failure<DcdReadState>(ErrorKind::SizeMismatch,
                                         "Invalid DCD free-index record");
        }

        header.free_indices.reserve(free_count);
        std::vector<bool> seen(header.natoms, false);
        for (std::size_t index = 0; index < free_count; ++index) {
            const auto free_index =
                Decode<std::int32_t>(index_record.value(), index * 4, endian);
            if (free_index <= 0 || free_index > natoms ||
                seen[static_cast<std::size_t>(free_index - 1)]) {
                return failure<DcdReadState>(ErrorKind::InvalidFormat,
                                             "Invalid DCD free-atom index");
            }
            seen[static_cast<std::size_t>(free_index - 1)] = true;
            header.free_indices.push_back(free_index);
        }
    }
    return state;
}

auto ReadDcdFrame(std::istream &input, DcdReadState &state)
    -> Result<std::optional<DcdFrame>> {
    const auto endian = state.layout.endian;
    const auto marker_width = state.layout.width == RecordWidth::Bit32 ? 4 : 8;

    auto ReadNextRecord = [&]() -> Result<std::optional<Bytes>> {
        std::array<std::byte, 8> marker{};
        input.read(reinterpret_cast<char *>(marker.data()), marker_width);
        const auto count = input.gcount();
        if (count == 0 && input.eof()) return std::optional<Bytes>{};
        if (count != static_cast<std::streamsize>(marker_width)) {
            return failure<std::optional<Bytes>>(
                ErrorKind::UnexpectedEnd, "Incomplete DCD record marker");
        }
        const auto length = marker_width == 4
                                ? Decode<std::uint32_t>(marker.data(), endian)
                                : Decode<std::uint64_t>(marker.data(), endian);
        Bytes data(static_cast<std::size_t>(length));
        if (length > 0) {
            input.read(reinterpret_cast<char *>(data.data()),
                       static_cast<std::streamsize>(length));
            if (input.gcount() != static_cast<std::streamsize>(length)) {
                return failure<std::optional<Bytes>>(ErrorKind::UnexpectedEnd,
                                                     "Incomplete DCD record");
            }
        }
        input.read(reinterpret_cast<char *>(marker.data()), marker_width);
        if (input.gcount() != static_cast<std::streamsize>(marker_width)) {
            return failure<std::optional<Bytes>>(ErrorKind::UnexpectedEnd,
                                                 "Missing DCD trailing marker");
        }
        const auto trailing =
            marker_width == 4 ? Decode<std::uint32_t>(marker.data(), endian)
                              : Decode<std::uint64_t>(marker.data(), endian);
        if (trailing != length) {
            return failure<std::optional<Bytes>>(
                ErrorKind::InvalidFormat, "Mismatched DCD record markers");
        }
        return std::optional<Bytes>{std::move(data)};
    };

    auto next = ReadNextRecord();
    if (!next) return next.error();
    if (!next.value()) return std::optional<DcdFrame>{};
    auto x = std::move(next.value().value());

    DcdFrame frame;
    if (state.header.has_unitcell) {
        if (x.size() != 48) {
            return failure<std::optional<DcdFrame>>(
                ErrorKind::SizeMismatch, "Invalid DCD unit-cell record");
        }
        UnitCell cell{};
        for (std::size_t index = 0; index < cell.size(); ++index) {
            cell[index] = Decode<double>(x, index * 8, endian);
        }
        frame.unitcell = cell;

        auto coordinates = ReadNextRecord();
        if (!coordinates) return coordinates.error();
        if (!coordinates.value()) {
            return failure<std::optional<DcdFrame>>(
                ErrorKind::UnexpectedEnd, "Missing DCD X coordinates");
        }
        x = std::move(coordinates.value().value());
    }

    auto y = ReadNextRecord();
    if (!y) return y.error();
    auto z = ReadNextRecord();
    if (!z) return z.error();
    if (!y.value() || !z.value()) {
        return failure<std::optional<DcdFrame>>(
            ErrorKind::UnexpectedEnd, "Incomplete DCD coordinate frame");
    }

    const auto &header = state.header;
    const auto free_count = header.natoms - header.nfixed;
    const bool first_frame =
        state.fixed_positions.empty() && header.nfixed != 0;
    const auto coordinate_count =
        header.nfixed == 0 || first_frame ? header.natoms : free_count;
    const auto coordinate_bytes = coordinate_count * sizeof(float);
    if (x.size() != coordinate_bytes || y.value()->size() != coordinate_bytes ||
        z.value()->size() != coordinate_bytes) {
        return failure<std::optional<DcdFrame>>(
            ErrorKind::SizeMismatch, "Invalid DCD coordinate record size");
    }

    std::vector<Vec3> coordinates(coordinate_count);
    for (std::size_t index = 0; index < coordinate_count; ++index) {
        coordinates[index] = Vec3{
            .x = Decode<float>(x, index * 4, endian),
            .y = Decode<float>(y.value().value(), index * 4, endian),
            .z = Decode<float>(z.value().value(), index * 4, endian),
        };
    }

    if (header.nfixed == 0 || first_frame) {
        frame.pos_angstrom = std::move(coordinates);
        if (header.nfixed != 0) state.fixed_positions = frame.pos_angstrom;
    } else {
        frame.pos_angstrom = state.fixed_positions;
        for (std::size_t index = 0; index < free_count; ++index) {
            frame.pos_angstrom[static_cast<std::size_t>(
                header.free_indices[index] - 1)] = coordinates[index];
        }
    }

    if (header.has_4dims) {
        auto fourth = ReadNextRecord();
        if (!fourth) return fourth.error();
        if (!fourth.value() ||
            fourth.value()->size() != coordinate_count * sizeof(float)) {
            return failure<std::optional<DcdFrame>>(
                ErrorKind::SizeMismatch, "Invalid DCD fourth-dimension record");
        }
    }
    return std::optional<DcdFrame>{std::move(frame)};
}

auto ReadDcd(std::istream &input) -> Result<DcdTrajectory> {
    auto state = ReadDcdHeader(input);
    if (!state) return state.error();

    DcdTrajectory trajectory;
    while (true) {
        auto frame = ReadDcdFrame(input, state.value());
        if (!frame) return frame.error();
        if (!frame.value()) break;
        trajectory.frames.push_back(std::move(frame.value().value()));
    }
    trajectory.header = std::move(state.value().header);
    return trajectory;
}

auto LoadDcd(const std::filesystem::path &path) -> Result<DcdTrajectory> {
    std::ifstream input{path, std::ios::binary};
    if (!input) {
        return failure<DcdTrajectory>(
            ErrorKind::Io, "Unable to open DCD file: " + path.string());
    }
    return ReadDcd(input);
}

template <typename T>
auto EncodeLittleEndian(const T &value) -> std::array<std::byte, sizeof(T)> {
    std::array<std::byte, sizeof(T)> bytes;
    std::memcpy(bytes.data(), &value, sizeof(T));
    if constexpr (std::endian::native == std::endian::big) {
        std::ranges::reverse(bytes);
    }
    return bytes;
}

template <typename T> auto AppendValue(Bytes &data, const T &value) -> void {
    const auto bytes = EncodeLittleEndian(value);
    data.insert(data.end(), bytes.begin(), bytes.end());
}

template <typename T>
auto SetValue(Bytes &data, std::size_t offset, const T &value) -> void {
    const auto bytes = EncodeLittleEndian(value);
    std::memcpy(data.data() + offset, bytes.data(), bytes.size());
}

template <typename T>
auto WriteValue(std::ostream &output, const T &value) -> void {
    const auto bytes = EncodeLittleEndian(value);
    output.write(reinterpret_cast<const char *>(bytes.data()), bytes.size());
}

auto WriteRecord(std::ostream &output, const Bytes &data) -> void {
    const auto size = static_cast<std::uint32_t>(data.size());
    WriteValue(output, size);
    if (!data.empty()) {
        output.write(reinterpret_cast<const char *>(data.data()),
                     static_cast<std::streamsize>(data.size()));
    }
    WriteValue(output, size);
}

auto WriteDcd(std::ostream &output, const DcdTrajectory &trajectory) -> void {
    const auto &header = trajectory.header;
    if (header.natoms == 0) {
        throw std::invalid_argument("DCD output requires at least one atom");
    }
    if (header.is_charmm != (header.version != 0)) {
        throw std::invalid_argument("Inconsistent DCD CHARMM version flags");
    }
    if (header.has_unitcell && !header.is_charmm) {
        throw std::invalid_argument("DCD unit cells require CHARMM format");
    }
    if (header.has_4dims) {
        throw std::invalid_argument("DCD 4D output is not supported");
    }
    if (header.nfixed > header.natoms) {
        throw std::invalid_argument("Invalid DCD fixed-atom count");
    }
    const auto free_count = header.natoms - header.nfixed;
    if (header.nfixed != 0 && header.free_indices.size() != free_count) {
        throw std::invalid_argument("Invalid DCD free-atom index count");
    }
    for (const int index : header.free_indices) {
        if (index <= 0 || static_cast<std::size_t>(index) > header.natoms) {
            throw std::invalid_argument("Invalid DCD free-atom index");
        }
    }
    for (const auto &frame : trajectory.frames) {
        if (frame.pos_angstrom.size() != header.natoms) {
            throw std::invalid_argument("DCD frame atom count mismatch");
        }
        if (header.has_unitcell && !frame.unitcell) {
            throw std::invalid_argument("Missing DCD frame unit cell");
        }
    }

    Bytes control_record(84);
    std::memcpy(control_record.data(), "CORD", 4);
    std::array<std::int32_t, 20> control{};
    control[0] = static_cast<std::int32_t>(trajectory.frames.size());
    control[1] = static_cast<std::int32_t>(header.initial_step);
    control[2] = static_cast<std::int32_t>(header.steps_between_frames);
    control[8] = static_cast<std::int32_t>(header.nfixed);
    control[10] = header.has_unitcell ? 1 : 0;
    control[11] = header.has_4dims ? 1 : 0;
    control[19] = static_cast<std::int32_t>(header.version);
    for (std::size_t index = 0; index < control.size(); ++index) {
        SetValue(control_record, 4 + index * 4, control[index]);
    }
    if (header.is_charmm) {
        SetValue(control_record, 40, static_cast<float>(header.delta));
    } else {
        SetValue(control_record, 40, header.delta);
    }
    WriteRecord(output, control_record);

    Bytes title_record;
    AppendValue(title_record, static_cast<std::int32_t>(header.titles.size()));
    for (const auto &title : header.titles) {
        std::array<char, 80> text{};
        std::memcpy(text.data(), title.data(),
                    std::min(title.size(), text.size()));
        const auto *begin = reinterpret_cast<const std::byte *>(text.data());
        title_record.insert(title_record.end(), begin, begin + text.size());
    }
    WriteRecord(output, title_record);

    Bytes atom_record;
    AppendValue(atom_record, static_cast<std::int32_t>(header.natoms));
    WriteRecord(output, atom_record);

    if (header.nfixed != 0) {
        Bytes index_record;
        for (const int index : header.free_indices) {
            AppendValue(index_record, static_cast<std::int32_t>(index));
        }
        WriteRecord(output, index_record);
    }

    for (std::size_t frame_index = 0; frame_index < trajectory.frames.size();
         ++frame_index) {
        const auto &frame = trajectory.frames[frame_index];
        if (header.has_unitcell) {
            Bytes cell_record;
            for (const double value : *frame.unitcell) {
                AppendValue(cell_record, value);
            }
            WriteRecord(output, cell_record);
        }

        const bool all_atoms = header.nfixed == 0 || frame_index == 0;
        const auto coordinate_count = all_atoms ? header.natoms : free_count;
        Bytes x;
        Bytes y;
        Bytes z;
        x.reserve(coordinate_count * sizeof(float));
        y.reserve(coordinate_count * sizeof(float));
        z.reserve(coordinate_count * sizeof(float));
        const auto append_atom = [&](std::size_t atom_index) {
            const auto &position = frame.pos_angstrom[atom_index];
            AppendValue(x, static_cast<float>(position.x));
            AppendValue(y, static_cast<float>(position.y));
            AppendValue(z, static_cast<float>(position.z));
        };
        if (all_atoms) {
            for (std::size_t index = 0; index < header.natoms; ++index) {
                append_atom(index);
            }
        } else {
            for (const int index : header.free_indices) {
                append_atom(static_cast<std::size_t>(index - 1));
            }
        }
        WriteRecord(output, x);
        WriteRecord(output, y);
        WriteRecord(output, z);
    }
}

} // namespace format
