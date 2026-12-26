#ifndef TRANSFORMS_HPP
#define TRANSFORMS_HPP

#include <algorithm>
#include <cstddef> // size_t

#include "kernels.hpp"
#include "snr.hpp"

namespace riptide {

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

void merge_and_snr(
    const float *thead,
    size_t thead_rows,
    const float *ttail,
    size_t ttail_rows,
    size_t rows,
    size_t rows_eval,
    size_t cols,
    const FastSnr &fast_snr,
    float *snr,
    float *cpfsum
) {
    const float kh = (thead_rows - 1.0f) / (rows - 1.0f);
    const float kt = (ttail_rows - 1.0f) / (rows - 1.0f);

    for (size_t s = 0; s < rows_eval; ++s) {
        const size_t h = kh * s + 0.5f;
        const size_t t = kt * s + 0.5f;
        const size_t shift = s - t;
        const size_t p = shift < cols ? shift : shift % cols;
        const size_t q = cols - p;
        const float *x = thead + h * cols;
        const float *y = ttail + t * cols;
        double acc = 0.0;

        for (size_t c = 0; c < q; ++c) {
            acc += x[c] + y[c + p];
            cpfsum[c] = acc;
        }
        for (size_t c = q; c < cols; ++c) {
            acc += x[c] + y[c - q];
            cpfsum[c] = acc;
        }

        const float profile_sum = acc;
        const size_t nsum = cols + fast_snr.width_max();
        const size_t wraps = nsum / cols;
        const size_t remainder = nsum % cols;
        for (size_t i = 1; i < wraps; ++i) {
            const float offset = i * profile_sum;
            for (size_t c = 0; c < cols; ++c)
                cpfsum[i * cols + c] = cpfsum[c] + offset;
        }
        const float offset = wraps * profile_sum;
        for (size_t c = 0; c < remainder; ++c)
            cpfsum[wraps * cols + c] = cpfsum[c] + offset;

        snr_from_prefix(cpfsum, cols, fast_snr, snr);
        snr += fast_snr.num_widths();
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

void transform_and_snr(
    const float *input,
    size_t rows,
    size_t cols,
    size_t rows_eval,
    const FastSnr &fast_snr,
    float *snr,
    float *temp,
    float *out
) {
    if (rows_eval == 0)
        return;

    float cpfsum[cols + fast_snr.width_max()];

    if (rows == 1) {
        circular_prefix_sum(input, cols, cols + fast_snr.width_max(), cpfsum);
        snr_from_prefix(cpfsum, cols, fast_snr, snr);
        return;
    }

    if (rows == 2) {
        merge_and_snr(
            input, 1, input + cols, 1, rows, rows_eval, cols, fast_snr, snr, cpfsum
        );
        return;
    }

    const size_t head_rows = rows >> 1;
    const size_t tail_rows = rows - head_rows;
    const size_t tail_offset = head_rows * cols;

    transform(input, head_rows, cols, out, temp);
    transform(
        input + tail_offset, tail_rows, cols, out + tail_offset, temp + tail_offset
    );
    merge_and_snr(
        temp, head_rows, temp + tail_offset, tail_rows, rows, rows_eval, cols,
        fast_snr, snr, cpfsum
    );
}

} // namespace riptide

#endif // TRANSFORMS_HPP