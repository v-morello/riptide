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

/**
 * Compute the fused rollback addition of hrow and trow with a given shift,
 * storing the cumulative sum in cpfsum. Returns the sum of the merged row.
 *
 * @tparam T Element type.
 * @param hrow Input array representing the head row.
 * @param trow Input array representing the tail row.
 * @param size Size of the input arrays.
 * @param shift Number of elements to roll trow backwards.
 * @param margin Additional elements beyond size to compute the circular prefix sum.
 *               Must be in range [0, size).
 * @param cpfsum Output array for the circular prefix sum of the merged row,
 *               with at least size + margin elements.
 * @return The sum of the merged row.
 */
template <typename T>
T fused_rollback_add_circular_prefix_sum(
    const T *__restrict__ hrow,
    const T *__restrict__ trow,
    size_t size,
    size_t shift,
    size_t margin,
    T *__restrict__ cpfsum
) {
    const size_t p = shift < size ? shift : shift % size;
    const size_t q = size - p;
    double acc = 0;

    for (size_t c = 0; c < q; ++c) {
        acc += hrow[c] + trow[c + p];
        cpfsum[c] = acc;
    }

    for (size_t c = q; c < size; ++c) {
        acc += hrow[c] + trow[c - q];
        cpfsum[c] = acc;
    }

    const float profile_sum = acc;

    // Extend the prefix sum circularly for the margin elements
    std::transform(cpfsum, cpfsum + margin, cpfsum + size, [profile_sum](float val) {
        return val + profile_sum;
    });

    return profile_sum;
}

/*
Rotate x backwards by shift elements and stored the result in out. shift must be
positive. In numpy that would equivalent to: out = roll(x, -shift)
*/
void rollback(
    const float *__restrict__ x, size_t size, size_t shift, float *__restrict__ out
) {
    const size_t p = shift % size;
    const size_t q = size - p;
    std::copy_n(x + p, q, out);
    std::copy_n(x, p, out + q);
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
 * @param data Input array with `size` elements.
 * @param size Number of input elements.
 * @param margin Number of additional elements to calculate beyond the input size.
 *               Must be < `size`.
 * @param out Output buffer with capacity for `size + margin` elements.
 * @return Sum of the input data elements.
 */
float circular_prefix_sum(
    const float *__restrict__ data, size_t size, size_t margin, float *__restrict__ out
) {
    double acc = 0;
    for (size_t i = 0; i < size; ++i) {
        acc += data[i];
        out[i] = acc;
    }

    const float data_sum = acc;
    add_scalar(out, margin, data_sum, out + size);
    return data_sum;
}

} // namespace riptide

#endif // KERNELS_HPP