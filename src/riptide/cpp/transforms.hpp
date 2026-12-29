#ifndef TRANSFORMS_HPP
#define TRANSFORMS_HPP

#include <algorithm>
#include <cstddef> // size_t
#include <functional>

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
inline void fused_rollback_add(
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
    const float *thead,
    size_t thead_rows,
    const float *ttail,
    size_t ttail_rows,
    size_t rows,
    size_t cols,
    float *out
) {
    const float kh = (thead_rows - 1.0f) / (rows - 1.0f);
    const float kt = (ttail_rows - 1.0f) / (rows - 1.0f);

    for (size_t s = 0; s < rows; ++s) {
        const size_t h = kh * s + 0.5f;
        const size_t t = kt * s + 0.5f;
        const size_t shift = s - t;
        fused_rollback_add(
            thead + h * cols, ttail + t * cols, cols, shift, out + s * cols
        );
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
        fused_rollback_add(input, input + cols, cols, 1, out + cols);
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

} // namespace riptide

#endif // TRANSFORMS_HPP