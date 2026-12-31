#ifndef CHECKS_HPP
#define CHECKS_HPP

#include <stdexcept>

namespace riptide {
namespace detail {

/** Throw `std::invalid_argument` with message `errmsg` unless `condition` holds. */
inline void require(bool condition, const char *errmsg) {
    if (!condition)
        throw std::invalid_argument(errmsg);
}

} // namespace detail
} // namespace riptide

#endif // CHECKS_HPP
