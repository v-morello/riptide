#ifndef TIME_SERIES_PREPROCESSING_HPP
#define TIME_SERIES_PREPROCESSING_HPP

#include <algorithm>
#include <cmath>
#include <cstddef> // size_t
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "float16.hpp"

namespace riptide {

/** Validate that `factor` satisfies `1 <= factor <= num_samples`. */
void check_downsampling_factor(size_t num_samples, double factor) {
    bool valid = (factor >= 1.0) & (factor <= num_samples);
    if (!valid)
        throw std::invalid_argument(
            "Downsampling factor must verify: 1 <= factor <= num_samples"
        );
}

/** Validate inputs for noise-moment calculations; throw if they are invalid. */
void check_downsampled_noise_moments_inputs(size_t num_samples, double factor) {
    if (num_samples == 0)
        throw std::invalid_argument("num_samples must be > 0");
    if (!(factor >= 1.0 && factor <= num_samples))
        throw std::invalid_argument("factor must satisfy 1 <= factor <= num_samples");
}

/** Return the output sample count for a real-valued downsampling factor. */
size_t downsampled_size(size_t num_samples, double f) {
    return std::floor(num_samples / f);
}

/**
 * Find the reduced fraction p/q closest to f, with q no greater than 1000.
 *
 * For each possible denominator, the closest numerator is round(f * q). The
 * fraction with the smallest absolute error is returned as (p, q).
 */
std::pair<size_t, size_t> closest_rational_fraction(double f) {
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
std::tuple<double, double> downsampled_noise_moments(size_t num_samples, double f) {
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
std::tuple<double, double>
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

/**
 * Center and downsample an input array by a real-valued factor.
 *
 * @param input Input array with `num_samples` samples.
 * @param num_samples Number of input samples.
 * @param factor Downsampling factor; must satisfy `1 <= factor <= num_samples`.
 * @param input_offset Constant input value to subtract from each sample.
 * @param output Output buffer with capacity for
 *               `floor(num_samples / factor)` samples.
 */
void center_and_downsample(
    const float *__restrict__ input,
    size_t num_samples,
    double factor,
    double input_offset,
    float *__restrict__ output
) {
    check_downsampling_factor(num_samples, factor);

    // n = number of valid output samples
    const size_t n = downsampled_size(num_samples, factor);
    const float offset = static_cast<float>(input_offset);
    const auto centered_sample = [input, offset](size_t i) {
        return input[i] - offset;
    };

    // Just center if no downsampling is needed
    if (factor == 1.0) {
        for (size_t i = 0; i < n; ++i)
            output[i] = centered_sample(i);
        return;
    }

    // Input weights for a sample sum to 'factor'
    const float output_offset = offset * factor;

    // k = output sample index
    for (size_t k = 0; k < n; ++k) {
        // minimum and maximum x-coordinate (real-valued)
        // of the input data range required to compute output sample k
        const double start = k * factor;
        const double end = start + factor;

        // minimum (inclusive) and maximum (inclusive)
        // input sample indices that must be read to compute output sample k
        const size_t imin = std::floor(start);
        // NOTE: floor() is OK in imax calculation because an integral right edge
        // can contribute a final sample with zero weight. When factor divides
        // num_samples, the last output has end = num_samples, so imax must be
        // clipped to num_samples - 1.
        const size_t imax = std::min(std::floor(end), num_samples - 1.0);

        // Weights to be applied to samples imin and imax
        // Other input samples are weighted by 1
        const float wmin = (imin + 1) - start; // ceil(k*factor) - k*factor
        const float wmax = end - imax;         // (k+1)*factor - floor((k+1)*factor)

        output[k] =
            std::accumulate(&input[imin + 1], &input[imax], wmin * input[imin]) +
            wmax * input[imax] - output_offset;
    }
}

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

#endif // TIME_SERIES_PREPROCESSING_HPP
