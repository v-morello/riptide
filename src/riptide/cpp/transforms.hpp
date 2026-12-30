#ifndef TRANSFORMS_HPP
#define TRANSFORMS_HPP

#include <algorithm>
#include <cstddef> // size_t
#include <functional>

#include "float16.hpp"

namespace riptide {

/** Add `x` and `y` elementwise, storing the result in `z`. */
inline void
add(const float *__restrict__ x,
    const float *__restrict__ y,
    size_t size,
    float *__restrict__ z) {
    std::transform(x, x + size, y, z, std::plus<float>());
}

/** Add `x` and `y` rolled left by `shift` elements, storing the result in `z`. */
inline void rollback_add(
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

/** Merge head and tail transforms into the output rows. */
void merge(
    const float *head,
    size_t head_rows,
    const float *tail,
    size_t tail_rows,
    size_t rows,
    size_t cols,
    float *out
) {
    const float kh = (head_rows - 1.0f) / (rows - 1.0f);
    const float kt = (tail_rows - 1.0f) / (rows - 1.0f);

    for (size_t s = 0; s < rows; ++s) {
        const size_t h = kh * s + 0.5f;
        const size_t t = kt * s + 0.5f;
        const size_t shift = s - t;
        rollback_add(head + h * cols, tail + t * cols, cols, shift, out + s * cols);
    }
}

/**
 * Apply the Fast Folding Algorithm transform to a row-major matrix.
 *
 * @param input Input matrix containing `rows * cols` elements.
 * @param rows Number of input rows.
 * @param cols Number of columns per row.
 * @param temp Temporary buffer with capacity for `rows * cols` elements.
 * @param out Output buffer with capacity for `rows * cols` elements.
 *
 * The input, temporary, and output buffers must not overlap.
 */
void transform(const float *input, size_t rows, size_t cols, float *temp, float *out) {
    if (rows == 2) {
        add(input, input + cols, cols, out);
        rollback_add(input, input + cols, cols, 1, out + cols);
        return;
    } else if (rows == 1) {
        std::copy_n(input, cols, out);
        return;
    }

    const size_t head_rows = rows >> 1;
    const size_t tail_rows = rows - head_rows;
    const size_t tail_offset = head_rows * cols;

    transform(input, head_rows, cols, out, temp);
    transform(
        input + tail_offset, tail_rows, cols, out + tail_offset, temp + tail_offset
    );
    merge(temp, head_rows, temp + tail_offset, tail_rows, rows, cols, out);
}

/****************************************************************************
 * Float16 transforms (half-precision floating point)
 ****************************************************************************/

/** Add `x` and `y` elementwise, storing the result in `z`. */
inline void add_float16(
    const float16 *__restrict__ x,
    const float16 *__restrict__ y,
    size_t size,
    float16 *__restrict__ z
) {
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8; // 8 floats per __m256
    const size_t simd_end = size - (size % kWidth);

    for (; i < simd_end; i += kWidth) {
        // Unaligned loads of 8 half-precision values each
        const __m128i xh = _mm_loadu_si128(reinterpret_cast<const __m128i *>(x + i));
        const __m128i yh = _mm_loadu_si128(reinterpret_cast<const __m128i *>(y + i));

        // Widen to float32, add, then narrow back with round-to-nearest-even
        const __m256 sum = _mm256_add_ps(_mm256_cvtph_ps(xh), _mm256_cvtph_ps(yh));
        const __m128i zh = _mm256_cvtps_ph(sum, RIPTIDE_FLOAT16_ROUNDING);

        _mm_storeu_si128(reinterpret_cast<__m128i *>(z + i), zh);
    }
#endif

    // Scalar fallback, which also handles the SIMD tail
    for (; i < size; ++i) {
        z[i] = x[i] + y[i];
    }
}

/** Add `x` and `y` rolled left by `shift` elements, storing the result in `z`. */
inline void rollback_add_float16(
    const float16 *__restrict__ x,
    const float16 *__restrict__ y,
    size_t size,
    size_t shift,
    float16 *__restrict__ z
) {
    const size_t p = shift < size ? shift : shift % size;
    const size_t q = size - p;
    add_float16(x, y + p, q, z);
    add_float16(x + q, y, p, z + q);
}

/** Merge head and tail transforms into the output rows. */
void merge_float16(
    const float16 *__restrict__ head,
    size_t head_rows,
    const float16 *__restrict__ tail,
    size_t tail_rows,
    size_t rows,
    size_t cols,
    float16 *__restrict__ out
) {
    const float kh = (head_rows - 1.0f) / (rows - 1.0f);
    const float kt = (tail_rows - 1.0f) / (rows - 1.0f);

    for (size_t s = 0; s < rows; ++s) {
        const size_t h = kh * s + 0.5f;
        const size_t t = kt * s + 0.5f;
        const size_t shift = s - t;
        rollback_add_float16(
            head + h * cols, tail + t * cols, cols, shift, out + s * cols
        );
    }
}

/**
 * Apply the Fast Folding Algorithm transform to a row-major matrix in float16
 * precision.
 *
 * @param input Input matrix containing `rows * cols` elements.
 * @param rows Number of input rows.
 * @param cols Number of columns per row.
 * @param temp Temporary buffer with capacity for `rows * cols` elements.
 * @param out Output buffer with capacity for `rows * cols` elements.
 *
 * The input, temporary, and output buffers must not overlap.
 */
void transform_float16(
    const float16 *input, size_t rows, size_t cols, float16 *temp, float16 *out
) {
    if (rows == 2) {
        add_float16(input, input + cols, cols, out);
        rollback_add_float16(input, input + cols, cols, 1, out + cols);
        return;
    } else if (rows == 1) {
        std::copy_n(input, cols, out);
        return;
    }

    const size_t head_rows = rows >> 1;
    const size_t tail_rows = rows - head_rows;
    const size_t tail_offset = head_rows * cols;

    transform_float16(input, head_rows, cols, out, temp);
    transform_float16(
        input + tail_offset, tail_rows, cols, out + tail_offset, temp + tail_offset
    );
    merge_float16(temp, head_rows, temp + tail_offset, tail_rows, rows, cols, out);
}

} // namespace riptide

#endif // TRANSFORMS_HPP