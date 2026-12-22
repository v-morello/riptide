#ifndef TRANSFORMS_HPP
#define TRANSFORMS_HPP

#include <algorithm>
#include <cstddef> // size_t

#include "kernels.hpp"

namespace riptide {

template <typename T>
void merge(
    const T *thead,
    size_t thead_rows,
    const T *ttail,
    size_t ttail_rows,
    size_t rows,
    size_t cols,
    T *out
) {
    const float kh = (thead_rows - 1.0f) / (rows - 1.0f);
    const float kt = (ttail_rows - 1.0f) / (rows - 1.0f);

    for (size_t s = 0; s < rows; ++s) {
        const size_t h = kh * s + 0.5f;
        const size_t t = kt * s + 0.5f;
        const size_t b = s - (h + t);
        fused_rollback_add(
            thead + h * cols, ttail + t * cols, cols, h + b, out + s * cols
        );
    }
}

/**
 * Transform a contiguous row-major matrix using caller-provided buffers.
 * input, temp, and out each hold rows * cols elements and must not overlap.
 */
template <typename T>
void transform(const T *input, size_t rows, size_t cols, T *temp, T *out) {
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