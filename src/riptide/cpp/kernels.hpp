#ifndef KERNELS_HPP
#define KERNELS_HPP

#include <algorithm>
#include <cstddef> // size_t
#include <functional>

namespace riptide {

/** Add `x` and `y` elementwise, storing the result in `z`. */
void add(
    const float *__restrict__ x,
    const float *__restrict__ y,
    size_t size,
    float *__restrict__ z
) {
    std::transform(x, x + size, y, z, std::plus<float>());
}

/** Add `x` and `y` rolled left by `shift` elements, storing the result in `z`. */
void fused_rollback_add(
    const float *__restrict__ x,
    const float *__restrict__ y,
    size_t size,
    size_t shift,
    float *__restrict__ z
) {
    const size_t p = shift < size ? shift : shift % size;
    const size_t q = size - p;
    add(x, y + p, q, z);
    add(x + q, y, p, z + q);
}

/** Add scalar `a` to each element of `x`, storing the result in `out`. */
void add_scalar(
    const float *__restrict__ x, size_t size, const float a, float *__restrict__ out
) {
    std::transform(x, x + size, out, [a](float xi) { return xi + a; });
}

/** Return the maximum elementwise difference `x[i] - y[i]`. */
float diff_max(
    const float *__restrict__ x, const float *__restrict__ y, std::size_t size
) {
    float result = x[0] - y[0];
    for (std::size_t i = 1; i < size; ++i) {
        result = std::max(result, x[i] - y[i]);
    }
    return result;
}

/**
 * Calculate a prefix sum while treating the input as circularly repeating.
 *
 * @param x Input array with `size` elements.
 * @param size Number of input elements.
 * @param nsum Number of prefix-sum elements to calculate.
 * @param out Output buffer with capacity for `nsum` elements.
 */
void circular_prefix_sum(
    const float *__restrict__ x, size_t size, size_t nsum, float *__restrict__ out
) {
    // IMPORTANT: use a double precision accumulator
    double acc = 0;
    const size_t jmax = std::min(size, nsum);

    for (size_t j = 0; j < jmax; ++j) {
        acc += x[j];
        out[j] = acc;
    }

    if (nsum <= size)
        return;

    // We can now cast back the input sum to float, which results in faster
    // code and costs almost no numerical precision
    const float sumx = acc;
    const size_t q = nsum / size; // number of full summation wraps
    const size_t r = nsum % size; // additional elements to sum beyond last full wrap

    // We have already done a full summation wrap at this point,
    // hence starting at i = 1
    for (size_t i = 1; i < q; ++i)
        add_scalar(out, size, i * sumx, out + i * size);

    // Last incomplete wrap
    add_scalar(out, r, q * sumx, out + q * size);
}

} // namespace riptide

#endif // KERNELS_HPP