module;

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

export module base.text;

namespace base::text {

export auto IsAlpha(char c) -> bool {
    return std::isalpha(static_cast<unsigned char>(c)) != 0;
}

export auto IsDigit(char c) -> bool {
    return std::isdigit(static_cast<unsigned char>(c)) != 0;
}

export auto IsSpace(char c) -> bool {
    return std::isspace(static_cast<unsigned char>(c)) != 0;
}

export auto ToUpper(char c) -> char {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
}

export auto ToLower(char c) -> char {
    return static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
}

export auto Trim(std::string_view value) -> std::string_view {
    while (!value.empty() && IsSpace(value.front())) value.remove_prefix(1);
    while (!value.empty() && IsSpace(value.back())) value.remove_suffix(1);
    return value;
}

export auto Field(const std::string &line, std::size_t start, std::size_t width)
    -> std::string_view {
    if (start >= line.size()) return {};
    return Trim(std::string_view{line}.substr(start, width));
}

export auto StartsWith(const std::string &line, std::string_view prefix)
    -> bool {
    return line.size() >= prefix.size() &&
           std::string_view{line}.substr(0, prefix.size()) == prefix;
}

export auto ParseInt(std::string_view text) -> std::optional<int> {
    text = Trim(text);
    if (text.empty()) return std::nullopt;

    int value = 0;
    const auto *first = text.data();
    const auto *last = first + text.size();
    const auto result = std::from_chars(first, last, value);

    if (result.ec != std::errc{} || result.ptr != last) return std::nullopt;
    return value;
}

export auto ParseSize(std::string_view text) -> std::optional<std::size_t> {
    text = Trim(text);
    if (text.empty() || text.front() == '-') return std::nullopt;

    std::size_t value = 0;
    const auto *first = text.data();
    const auto *last = first + text.size();
    const auto result = std::from_chars(first, last, value);

    if (result.ec != std::errc{} || result.ptr != last) return std::nullopt;
    return value;
}

export auto ParseDouble(std::string_view text) -> std::optional<double> {
    text = Trim(text);
    if (text.empty()) return std::nullopt;

    std::string buffer{text};
    std::replace(buffer.begin(), buffer.end(), 'D', 'E');
    std::replace(buffer.begin(), buffer.end(), 'd', 'e');

    char *end = nullptr;
    errno = 0;
    const double value = std::strtod(buffer.c_str(), &end);

    if (errno == ERANGE || end != buffer.c_str() + buffer.size() ||
        !std::isfinite(value)) {
        return std::nullopt;
    }
    return value;
}

export auto SplitWhitespace(std::string_view text)
    -> std::vector<std::string_view> {
    std::vector<std::string_view> fields;
    while (true) {
        text = Trim(text);
        if (text.empty()) break;

        const auto pos = text.find_first_of(" \t\r\n");
        if (pos == std::string_view::npos) {
            fields.push_back(text);
            break;
        }
        fields.push_back(text.substr(0, pos));
        text.remove_prefix(pos + 1);
    }
    return fields;
}

} // namespace base::text
