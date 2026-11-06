module;

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <variant>

export module base.result;

namespace base {

export enum class ErrorKind : std::uint8_t {
    Io,
    InvalidFormat,
    InvalidNumber,
    UnexpectedEnd,
    SizeMismatch,
    Unsupported,
};

export struct Error {
    ErrorKind kind;
    std::string message;
    std::size_t line = 0;
};

export template <typename T> class Result {
  public:
    Result(const T &value) : storage_(value) {}
    Result(T &&value) : storage_(std::move(value)) {}
    Result(const Error &error) : storage_(error) {}
    Result(Error &&error) : storage_(std::move(error)) {}

    [[nodiscard]] auto hasValue() const -> bool {
        return std::holds_alternative<T>(storage_);
    }

    explicit operator bool() const { return hasValue(); }

    auto value() & -> T & { return std::get<T>(storage_); }
    auto value() const & -> const T & { return std::get<T>(storage_); }
    auto value() && -> T && { return std::get<T>(std::move(storage_)); }

    auto error() & -> Error & { return std::get<Error>(storage_); }
    auto error() const & -> const Error & { return std::get<Error>(storage_); }

  private:
    std::variant<T, Error> storage_;
};

export template <typename T>
auto failure(ErrorKind kind, std::string message, std::size_t line = 0)
    -> Result<T> {
    return Error{.kind = kind, .message = std::move(message), .line = line};
}

} // namespace base
