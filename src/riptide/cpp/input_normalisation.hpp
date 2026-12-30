#ifndef INPUT_NORMALISATION_HPP
#define INPUT_NORMALISATION_HPP

#include <cmath>     // std::sqrt
#include <cstddef>   // size_t
#include <stdexcept> // std::invalid_argument

#include "float16.hpp"

namespace riptide {

#define FLOAT16_TARGET_NOISE_STDDEV 0.03125f

/**
 * Normalises the input array by subtracting the input offset and then scaling
 * it by a factor such that the resulting noise has the target standard deviation
 * defined by FLOAT16_TARGET_NOISE_STDDEV.
 *
 * @param input The input array of floats.
 * @param size The number of elements in the input array.
 * @param input_offset The offset to subtract from each input element, in practice
 * it is the global mean of the data.
 * @param input_noise_variance The variance of the input noise.
 * @param output The output array of float16 values.
 * @note The output array must have at least 'size' elements.
 * @throws std::invalid_argument if the variance is not strictly positive.
 */
inline void normalise_and_float16_convert(
    const float *__restrict__ input,
    size_t size,
    double input_offset,
    double input_noise_variance,
    float16 *__restrict__ output
) {
    if (input_noise_variance <= 0.0) {
        throw std::invalid_argument("Input noise variance must be positive");
    }

    const float offset = static_cast<float>(input_offset);
    const float scale = static_cast<float>(
        FLOAT16_TARGET_NOISE_STDDEV / std::sqrt(input_noise_variance)
    );
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8; // 8 floats per __m256
    const size_t simd_end = size - (size % kWidth);
    const __m256 voffset = _mm256_set1_ps(offset);
    const __m256 vscale = _mm256_set1_ps(scale);
    const __m256 vmax = _mm256_set1_ps(RIPTIDE_FLOAT16_MAX);
    const __m256 vmin = _mm256_set1_ps(-RIPTIDE_FLOAT16_MAX);

    for (; i < simd_end; i += kWidth) {
        __m256 v = _mm256_loadu_ps(input + i);
        v = _mm256_mul_ps(_mm256_sub_ps(v, voffset), vscale);
        // Clip. Keeping `v` as the second operand preserves NaN
        v = _mm256_max_ps(vmin, _mm256_min_ps(vmax, v));

        const __m128i h = _mm256_cvtps_ph(v, RIPTIDE_FLOAT16_ROUNDING);
        _mm_storeu_si128(reinterpret_cast<__m128i *>(output + i), h);
    }
#endif // RIPTIDE_FLOAT16_USE_SIMD

    // Scalar fallback, which also handles the SIMD tail
    for (; i < size; ++i) {
        const float v = (input[i] - offset) * scale;
        output[i] = float16(std::clamp(v, -RIPTIDE_FLOAT16_MAX, RIPTIDE_FLOAT16_MAX));
    }
}

} // namespace riptide

#endif // INPUT_NORMALISATION_HPP