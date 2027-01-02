#ifndef TIME_SERIES_PREPROCESSING_HPP
#define TIME_SERIES_PREPROCESSING_HPP

#include <algorithm>
#include <cmath>
#include <cstddef> // size_t
#include <numeric>
#include <tuple>
#include <utility>

#include "checks.hpp"
#include "float16.hpp"

namespace riptide {

// Normalize input time series to zero mean and a noise standard deviation of 1/32.
// This is the smallest safe scale: float16 values below about 6.1e-5 are
// subnormal and lose relative precision, but with unit-variance noise scaled
// by 1/32 only about 0.2% of samples fall there, with negligible absolute
// error compared with the noise. For a 1-million-row FFA transform and a
// one-sample pulse, the integrated noise standard deviation is 31; under the
// clipping policy, this caps one-bin S/N at about 2100 (2.1 sigma in one row).
inline constexpr float kFloat16TargetNoiseStddev = 0.03125f;
inline constexpr float kFloat16TargetNoiseVariance =
    kFloat16TargetNoiseStddev * kFloat16TargetNoiseStddev;

/** Validate that `factor` satisfies `1 <= factor <= num_samples`. */
inline void check_downsampling_factor(size_t num_samples, double factor) {
    // Written so that NaN is rejected too.
    detail::require(
        factor >= 1.0 && factor <= num_samples,
        "Downsampling factor must verify: 1 <= factor <= num_samples"
    );
}

/** Validate inputs for noise-moment calculations; throw if they are invalid. */
inline void check_downsampled_noise_moments_inputs(size_t num_samples, double factor) {
    detail::require(num_samples > 0, "num_samples must be > 0");
    check_downsampling_factor(num_samples, factor);
}

/** Return the output sample count for a real-valued downsampling factor. */
inline size_t downsampled_size(size_t num_samples, double f) {
    return std::floor(num_samples / f);
}

/**
 * Find the reduced fraction p/q closest to f, with q no greater than 1000.
 *
 * For each possible denominator, the closest numerator is round(f * q). The
 * fraction with the smallest absolute error is returned as (p, q).
 */
inline std::pair<size_t, size_t> closest_rational_fraction(double f) {
    constexpr size_t max_denominator = 1000;
    size_t best_p = static_cast<size_t>(std::round(f));
    size_t best_q = 1;
    double best_error = std::abs(f - static_cast<double>(best_p));

    for (size_t q = 1; q <= max_denominator; ++q) {
        const size_t p = static_cast<size_t>(std::round(f * q));
        const double error = std::abs(f - static_cast<double>(p) / q);
        if (error < best_error) {
            const size_t divisor = std::gcd(p, q);
            best_p = p / divisor;
            best_q = q / divisor;
            best_error = error;
        }
    }

    return std::make_pair(best_p, best_q);
}

/**
 * Estimate per-output-sample background noise variance and lag-1 covariance,
 * assuming unit variance in the input time series.
 *
 * @param num_samples Number of samples in the input time series.
 * @param f Downsampling factor.
 * @return A tuple of per-output-sample variance and circular lag-1 covariance,
 *         in units of input variance.
 */
inline std::tuple<double, double>
downsampled_noise_moments(size_t num_samples, double f) {
    check_downsampled_noise_moments_inputs(num_samples, f);
    const size_t num_outputs = downsampled_size(num_samples, f);
    const auto [p, q] = closest_rational_fraction(f);
    const double rational_factor = static_cast<double>(p) / q;
    const double phase_drift =
        static_cast<double>(num_outputs) * q * std::abs(f - rational_factor);

    // Case of a perturbed integer factor; treat separately because the rational
    // approximation is not accurate enough, especially for f = 1 + epsilon
    if ((q == 1) && (std::abs(phase_drift) < 1.0)) {
        return std::make_tuple(
            f - phase_drift + 2.0 / 3.0 * phase_drift * phase_drift,
            phase_drift / 2.0 - phase_drift * phase_drift / 3.0
        );
    }

    // Treat the factor as rational only while drift remains below a fraction
    // of the rational phase spacing over the full output series.
    // max_phase_drift was empirically chosen to minimize the average error.
    constexpr double max_phase_drift = 0.2;
    if (phase_drift < max_phase_drift) {
        const double q_squared = static_cast<double>(q) * q;
        const double noisevar = f - 1.0 / 3.0 + 1.0 / (3.0 * q_squared);
        const double noisecov1 = 1.0 / 6.0 - 1.0 / (6.0 * q_squared);
        return std::make_tuple(noisevar, noisecov1);
    }

    // Fall back to the continuum approximation
    return std::make_tuple(f - 1.0 / 3.0, 1.0 / 6.0);
}

/**
 * Calculate exact per-output-sample background noise variance and lag-1
 * covariance, assuming unit variance in the input time series.
 *
 * @param num_samples Number of samples in the input time series.
 * @param f Downsampling factor.
 * @return A tuple of per-output-sample variance and circular lag-1 covariance,
 *         in units of input variance.
 */
inline std::tuple<double, double>
downsampled_noise_moments_exact(size_t num_samples, double f) {
    check_downsampled_noise_moments_inputs(num_samples, f);
    const size_t num_outputs = downsampled_size(num_samples, f);

    double phi = 0.0;
    double noisevar_sum = 0.0;
    double noisecov1_sum = 0.0;

    for (size_t k = 0; k < num_outputs; ++k) {
        const double next_phi = phi + f;

        // Weight of the left-edge partial sample; a full sample is counted in m
        const double phi_fraction = phi - std::floor(phi);
        const double w_first = phi_fraction == 0.0 ? 0.0 : 1.0 - phi_fraction;

        // Weight of last sample within the summation window
        const double w_last = next_phi - std::floor(next_phi);

        // Number of additional full samples within the summation window
        const size_t m = std::floor(next_phi) - std::ceil(phi);

        noisevar_sum += w_first * w_first + m + w_last * w_last;
        noisecov1_sum += w_last * (1.0 - w_last);
        phi = next_phi;
    }

    return std::make_tuple(noisevar_sum / num_outputs, noisecov1_sum / num_outputs);
}

namespace detail {

inline void normalise_impl(
    const float *__restrict__ input,
    size_t size,
    double input_offset,
    double input_noise_variance,
    float *__restrict__ output
) {
    detail::require(
        input_noise_variance > 0.0, "Input noise variance must be positive"
    );

    const float offset = static_cast<float>(input_offset);
    const float scale =
        static_cast<float>(kFloat16TargetNoiseStddev / std::sqrt(input_noise_variance));
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8;
    const size_t simd_end = size - (size % kWidth);
    const __m256 voffset = _mm256_set1_ps(offset);
    const __m256 vscale = _mm256_set1_ps(scale);

    for (; i < simd_end; i += kWidth) {
        __m256 v = _mm256_loadu_ps(input + i);
        v = _mm256_mul_ps(_mm256_sub_ps(v, voffset), vscale);
        _mm256_storeu_ps(output + i, v);
    }
#endif

    for (; i < size; ++i)
        output[i] = (input[i] - offset) * scale;
}

inline void normalise_impl(
    const float *__restrict__ input,
    size_t size,
    double input_offset,
    double input_noise_variance,
    float16 *__restrict__ output
) {
    detail::require(
        input_noise_variance > 0.0, "Input noise variance must be positive"
    );

    const float offset = static_cast<float>(input_offset);
    const float scale =
        static_cast<float>(kFloat16TargetNoiseStddev / std::sqrt(input_noise_variance));
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8; // 8 floats per __m256
    const size_t simd_end = size - (size % kWidth);
    const __m256 voffset = _mm256_set1_ps(offset);
    const __m256 vscale = _mm256_set1_ps(scale);

    for (; i < simd_end; i += kWidth) {
        __m256 v = _mm256_loadu_ps(input + i);
        v = _mm256_mul_ps(_mm256_sub_ps(v, voffset), vscale);

        const __m128i h = _mm256_cvtps_ph(v, RIPTIDE_FLOAT16_ROUNDING);
        _mm_storeu_si128(reinterpret_cast<__m128i *>(output + i), h);
    }
#endif // RIPTIDE_FLOAT16_USE_SIMD

    // Scalar fallback, which also handles the SIMD tail
    for (; i < size; ++i) {
        const float v = (input[i] - offset) * scale;
        output[i] = float32_to_float16(v);
    }
}

} // namespace detail

/**
 * Normalise and center input data to the target noise standard deviation.
 *
 * @tparam T Output storage type (`float` or `float16`).
 * @param input Input array of float values.
 * @param size Number of input elements.
 * @param input_offset Constant offset to subtract, typically the global mean.
 * @param input_noise_variance Variance of the input noise.
 * @param output Output array with capacity for `size` elements.
 * @throws std::invalid_argument If the variance is not strictly positive.
 */
template <typename T>
inline void normalise(
    const float *__restrict__ input,
    size_t size,
    double input_offset,
    double input_noise_variance,
    T *__restrict__ output
) {
    detail::normalise_impl(input, size, input_offset, input_noise_variance, output);
}

/** Sum `size` float16 values, accumulating in float32. */
inline float sum_as_float(const float16 *x, size_t size) {
    size_t i = 0;
    float total = 0.0f;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8;
    if (size >= kWidth) {
        __m256 acc = _mm256_setzero_ps();
        for (; i + kWidth <= size; i += kWidth) {
            const __m128i xh =
                _mm_loadu_si128(reinterpret_cast<const __m128i *>(x + i));
            acc = _mm256_add_ps(acc, _mm256_cvtph_ps(xh));
        }
        // Horizontal sum of the 8 partial sums
        __m128 s =
            _mm_add_ps(_mm256_castps256_ps128(acc), _mm256_extractf128_ps(acc, 1));
        s = _mm_add_ps(s, _mm_movehl_ps(s, s));
        s = _mm_add_ss(s, _mm_movehdup_ps(s));
        total = _mm_cvtss_f32(s);
    }
#endif

    for (; i < size; ++i)
        total += static_cast<float>(x[i]);
    return total;
}

/** Fast path of scale_and_downsample_float16 when factor is 1.0 (no downsampling
 * needed) */
inline void scale_float16(
    const float16 *__restrict__ input,
    size_t size,
    float scale,
    float16 *__restrict__ output
) {
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8;
    const __m256 vscale = _mm256_set1_ps(scale);

    for (; i + kWidth <= size; i += kWidth) {
        const __m128i xh =
            _mm_loadu_si128(reinterpret_cast<const __m128i *>(input + i));
        const __m256 v = _mm256_mul_ps(_mm256_cvtph_ps(xh), vscale);
        _mm_storeu_si128(
            reinterpret_cast<__m128i *>(output + i),
            _mm256_cvtps_ph(v, RIPTIDE_FLOAT16_ROUNDING)
        );
    }
#endif

    for (; i < size; ++i)
        output[i] = float32_to_float16(static_cast<float>(input[i]) * scale);
}

#if RIPTIDE_FLOAT16_USE_SIMD

/**
 * Scale then downsample an array of float16 values, optimised for small
 * downsampling factors. Should be faster for factors below about 32.
 *
 * @param input The input array of float16 values.
 * @param num_samples The number of elements in the input array.
 * @param scale The scaling factor to apply to the output.
 * @param factor The downsampling factor; must satisfy `1 < factor < 500` and
 *               `factor <= num_samples`.
 * @param output Output buffer with capacity for
 *               `floor(num_samples / factor)` elements.
 */
inline void scale_and_downsample_float16_small(
    const float16 *__restrict__ input,
    size_t num_samples,
    float scale,
    double factor,
    float16 *__restrict__ output
) {
    constexpr size_t kWidth = 8;        // floats per __m256
    constexpr size_t kBlockSize = 4096; // input samples held in float32

    const size_t num_outputs = std::floor(num_samples / factor);
    const __m256 vscale = _mm256_set1_ps(scale);

    // float32 copy of input[block_start, block_end)
    alignas(32) float block[kBlockSize];
    size_t block_start = 0;
    size_t block_end = 0;

    // Output samples are produced in batches of up to kWidth
    for (size_t first_k = 0; first_k < num_outputs; first_k += kWidth) {
        const size_t batch_size = std::min(kWidth, num_outputs - first_k);

        // 1. Make sure the block holds every input sample this batch reads.
        // If not, reload it, starting at the first sample the batch needs.
        const size_t batch_first = std::floor(first_k * factor);
        const size_t batch_last = std::min<size_t>(
            std::floor((first_k + batch_size) * factor), num_samples - 1
        );
        if (batch_last >= block_end) {
            block_start = batch_first;
            block_end = std::min(block_start + kBlockSize, num_samples);
            const size_t length = block_end - block_start;

            // Convert float16 -> float32, 8 at a time, then any leftovers
            size_t i = 0;
            for (; i + kWidth <= length; i += kWidth) {
                const __m128i half = _mm_loadu_si128(
                    reinterpret_cast<const __m128i *>(input + block_start + i)
                );
                _mm256_store_ps(block + i, _mm256_cvtph_ps(half));
            }
            for (; i < length; ++i)
                block[i] = static_cast<float>(input[block_start + i]);
        }

        // 2. Compute the weighted sum for each output sample of the batch.
        // Unused slots of an incomplete final batch stay at zero.
        alignas(32) float sums[kWidth] = {};
        for (size_t j = 0; j < batch_size; ++j) {
            // Range of input covered by this output sample (real-valued)
            const double start = (first_k + j) * factor;
            const double end = start + factor;

            // First and last input samples (inclusive) in that range
            // (the cast truncates, which equals floor() for values >= 0, and
            // is cheaper here)
            const size_t imin = static_cast<size_t>(start);
            const size_t imax = std::min(static_cast<size_t>(end), num_samples - 1);

            // The two edge samples only partially count
            const float wmin = (imin + 1) - start;
            const float wmax = end - imax;

            float sum = wmin * block[imin - block_start];
            for (size_t i = imin + 1; i < imax; ++i)
                sum += block[i - block_start];
            sums[j] = sum + wmax * block[imax - block_start];
        }

        // 3. Scale and convert the whole batch.
        const __m256 v = _mm256_mul_ps(_mm256_load_ps(sums), vscale);
        const __m128i half = _mm256_cvtps_ph(v, RIPTIDE_FLOAT16_ROUNDING);

        // 4. Store. An incomplete final batch goes through a temporary, so
        // that we never write past the end of the output.
        if (batch_size == kWidth) {
            _mm_storeu_si128(reinterpret_cast<__m128i *>(output + first_k), half);
        } else {
            float16 tmp[kWidth];
            _mm_storeu_si128(reinterpret_cast<__m128i *>(tmp), half);
            std::copy(tmp, tmp + batch_size, output + first_k);
        }
    }
}

#endif // RIPTIDE_FLOAT16_USE_SIMD

namespace detail {

/**
 * Scale then downsample an array of float values by a real-valued factor.
 *
 * @param input The input array of float values.
 * @param num_samples The number of elements in the input array.
 * @param scale The scaling factor to apply to the output.
 * @param factor The downsampling factor.
 * @param output The output array of float values.
 * @note The output array must have at least 'num_samples / factor' elements.
 */
inline void scale_and_downsample_impl(
    const float *__restrict__ input,
    size_t num_samples,
    double scale,
    double factor,
    float *__restrict__ output
) {
    check_downsampling_factor(num_samples, factor);

    const size_t n = downsampled_size(num_samples, factor);
    const float fscale = static_cast<float>(scale);

    if (factor == 1.0) {
        for (size_t i = 0; i < n; ++i)
            output[i] = input[i] * fscale;
        return;
    }

    for (size_t k = 0; k < n; ++k) {
        const double start = k * factor;
        const double end = start + factor;
        const size_t imin = std::floor(start);
        const size_t imax = std::min(std::floor(end), num_samples - 1.0);
        const float wmin = (imin + 1) - start;
        const float wmax = end - imax;
        const float sum =
            std::accumulate(&input[imin + 1], &input[imax], wmin * input[imin]) +
            wmax * input[imax];
        output[k] = sum * fscale;
    }
}

/**
 * Scale then downsample an array of float16 values by a real-valued factor.
 *
 * @param input The input array of float16 values.
 * @param num_samples The number of elements in the input array.
 * @param scale The scaling factor to apply to the output.
 * @param factor The downsampling factor.
 * @param output The output array of float16 values.
 * @note The output array must have at least 'num_samples / factor' elements.
 */
inline void scale_and_downsample_impl(
    const float16 *__restrict__ input,
    size_t num_samples,
    double scale,
    double factor,
    float16 *__restrict__ output
) {
    check_downsampling_factor(num_samples, factor);

    // n = number of valid output samples
    const size_t n = downsampled_size(num_samples, factor);
    const float fscale = static_cast<float>(scale);

    // Just scale if no downsampling is needed
    if (factor == 1.0) {
        scale_float16(input, n, fscale, output);
        return;
    }

#if RIPTIDE_FLOAT16_USE_SIMD
    // Fast path for small factors, if necessary SIMD instructions are available
    if (factor <= 32) {
        scale_and_downsample_float16_small(input, num_samples, fscale, factor, output);
        return;
    }
#endif

    // k = output sample index
    for (size_t k = 0; k < n; ++k) {
        const double start = k * factor;
        const double end = start + factor;

        // First and last input samples (inclusive) in the summation window
        const size_t imin = std::floor(start);
        const size_t imax = std::min(std::floor(end), num_samples - 1.0);

        // Weights of samples imin and imax; samples in between have weight 1
        const float wmin = (imin + 1) - start;
        const float wmax = end - imax;

        const float sum = wmin * static_cast<float>(input[imin]) +
                          sum_as_float(input + imin + 1, imax - imin - 1) +
                          wmax * static_cast<float>(input[imax]);

        // Scaling the sum is equivalent to scaling each input, but cheaper
        output[k] = float32_to_float16(sum * fscale);
    }
}

} // namespace detail

template <typename T>
inline void scale_and_downsample(
    const T *__restrict__ input,
    size_t num_samples,
    double scale,
    double factor,
    T *__restrict__ output
) {
    detail::scale_and_downsample_impl(input, num_samples, scale, factor, output);
}


/**
 * Pre-downsample the input data by factors 1, 2, 4, and 8, normalising it to
 * zero offset and to the target noise variance.
 * 
 * @tparam T Output data type (float or float16).
 * @param input Pointer to the input float32 data.
 * @param num_samples Number of input samples.
 * @param input_offset Offset to apply to the input data before downsampling.
 * @param input_noise_variance Noise variance of the input data.
 * @param output_pointers Array of 4 pointers to hold the downsampled outputs
 * for downsampling factors 1, 2, 4, and 8.
 */
template <typename T>
inline void pre_downsample_1248_normalise(
    const float *input,
    size_t num_samples,
    double input_offset,
    double input_noise_variance,
    T *output_pointers[4]
) {
    normalise(input, num_samples, input_offset, input_noise_variance, output_pointers[0]);

    for (size_t output_index = 1; output_index < 4; ++output_index) {
        const size_t factor_size = size_t{1} << output_index;
        if (num_samples < factor_size)
            continue;

        const double factor = static_cast<double>(factor_size);
        scale_and_downsample<T>(
            output_pointers[0],
            num_samples,
            1.0 / std::sqrt(factor),
            factor,
            output_pointers[output_index]
        );
    }
}


} // namespace riptide

#endif // TIME_SERIES_PREPROCESSING_HPP
