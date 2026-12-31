#ifndef SPAN_HPP
#define SPAN_HPP

#include <cstddef> // size_t
#include <type_traits>
#include <vector>

namespace riptide {

/**
 * Minimal non-owning view of a contiguous array, a stand-in for `std::span`.
 *
 * The viewed memory must outlive the span.
 */
template <typename T> class Span {
  public:
    using value_type = std::remove_const_t<T>;

    constexpr Span() noexcept = default;

    constexpr Span(T *data, size_t size) noexcept : data_(data), size_(size) {}

    Span(std::vector<value_type> &v) noexcept : Span(v.data(), v.size()) {}

    // Only usable when `T` is const-qualified.
    Span(const std::vector<value_type> &v) noexcept : Span(v.data(), v.size()) {}

    constexpr T *data() const noexcept { return data_; }
    constexpr size_t size() const noexcept { return size_; }
    constexpr bool empty() const noexcept { return size_ == 0; }
    constexpr T *begin() const noexcept { return data_; }
    constexpr T *end() const noexcept { return data_ + size_; }
    constexpr T &operator[](size_t i) const noexcept { return data_[i]; }

  private:
    T *data_ = nullptr;
    size_t size_ = 0;
};

} // namespace riptide

#endif // SPAN_HPP
