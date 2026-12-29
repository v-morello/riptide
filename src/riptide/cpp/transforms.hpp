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
inline void merge(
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
inline void
transform(const float *input, size_t rows, size_t cols, float *temp, float *out) {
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

/**
 * Compute `out = a + roll(b) + roll(c) + roll(d)`, where each roll is a left
 * rotation by the corresponding shift. Requires `size > 0`.
 */
inline void fused_rollback_add4(
    const float *__restrict__ a,
    const float *__restrict__ b,
    const float *__restrict__ c,
    const float *__restrict__ d,
    size_t size,
    size_t shift_b,
    size_t shift_c,
    size_t shift_d,
    float *__restrict__ out
) {
    size_t pos_b = shift_b % size;
    size_t pos_c = shift_c % size;
    size_t pos_d = shift_d % size;

    for (size_t i = 0; i < size;) {
        // Longest run in which none of the rolled inputs wraps around
        const size_t len =
            std::min({size - i, size - pos_b, size - pos_c, size - pos_d});
        const float *__restrict__ src_a = a + i;
        const float *__restrict__ src_b = b + pos_b;
        const float *__restrict__ src_c = c + pos_c;
        const float *__restrict__ src_d = d + pos_d;
        float *__restrict__ dst = out + i;

        // Same order of additions as two radix-2 levels
        for (size_t j = 0; j < len; ++j)
            dst[j] = (src_a[j] + src_b[j]) + (src_c[j] + src_d[j]);

        i += len;
        pos_b += len;
        pos_c += len;
        pos_d += len;
        if (pos_b == size) pos_b = 0;
        if (pos_c == size) pos_c = 0;
        if (pos_d == size) pos_d = 0;
    }
}

/**
 * Merge four quarter transforms into the output rows, equivalent to two levels
 * of `merge`. Each quarter must have at least one row.
 */
inline void merge4(
    const float *const quarter[4],
    const size_t quarter_rows[4],
    size_t rows,
    size_t cols,
    float *out
) {
    const size_t head_rows = quarter_rows[0] + quarter_rows[1];
    const size_t tail_rows = quarter_rows[2] + quarter_rows[3];

    const float k_head = (head_rows - 1.0f) / (rows - 1.0f);
    const float k_tail = (tail_rows - 1.0f) / (rows - 1.0f);
    const float k_a = (quarter_rows[0] - 1.0f) / (head_rows - 1.0f);
    const float k_b = (quarter_rows[1] - 1.0f) / (head_rows - 1.0f);
    const float k_c = (quarter_rows[2] - 1.0f) / (tail_rows - 1.0f);
    const float k_d = (quarter_rows[3] - 1.0f) / (tail_rows - 1.0f);

    for (size_t s = 0; s < rows; ++s) {
        const size_t head = k_head * s + 0.5f;
        const size_t tail = k_tail * s + 0.5f;
        const size_t row_a = k_a * head + 0.5f;
        const size_t row_b = k_b * head + 0.5f;
        const size_t row_c = k_c * tail + 0.5f;
        const size_t row_d = k_d * tail + 0.5f;

        fused_rollback_add4(
            quarter[0] + row_a * cols,
            quarter[1] + row_b * cols,
            quarter[2] + row_c * cols,
            quarter[3] + row_d * cols,
            cols,
            head - row_b,
            s - tail,
            s - row_d,
            out + s * cols
        );
    }
}

/**
 * Radix-4 version of `transform`, with the same arguments and buffer
 * requirements.
 *
 * @param cutoff inputs with at most this many elements use the radix-2
 * `transform`. Tuned to the typical L2 cache size of 1 MB.
 */
inline void transform_radix4(
    const float *input,
    size_t rows,
    size_t cols,
    float *temp,
    float *out,
    size_t cutoff = size_t(262144)
) {
    if (rows < 4 || rows * cols <= cutoff) {
        transform(input, rows, cols, temp, out);
        return;
    }

    // Split exactly as two levels of radix-2 would
    const size_t head_rows = rows >> 1;
    const size_t tail_rows = rows - head_rows;
    const size_t quarter_rows[4] = {
        head_rows >> 1,
        head_rows - (head_rows >> 1),
        tail_rows >> 1,
        tail_rows - (tail_rows >> 1),
    };

    const float *quarter[4];
    size_t offset = 0;
    for (size_t i = 0; i < 4; ++i) {
        // Result goes to `temp`, using `out` as scratch space
        transform_radix4(
            input + offset, quarter_rows[i], cols, out + offset, temp + offset
        );
        quarter[i] = temp + offset;
        offset += quarter_rows[i] * cols;
    }

    merge4(quarter, quarter_rows, rows, cols, out);
}

} // namespace riptide

#endif // TRANSFORMS_HPP