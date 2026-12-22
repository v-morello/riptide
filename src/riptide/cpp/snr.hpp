#ifndef SNR_HPP
#define SNR_HPP

#include <algorithm>
#include <cmath>
#include <cstddef> // size_t
#include <stdexcept>

#include "kernels.hpp"

namespace riptide {

void check_noise_moments(double noisevar, double noisecov1) {
    if (!(noisevar > 0.0))
        throw std::invalid_argument("noisevar must be > 0");

    if (!(noisecov1 >= 0.0))
        throw std::invalid_argument("noisecov1 must be >= 0");
}

// Check that all trial widths are > 0 and < bins; throw std::invalid_argument
// if that is not the case
void check_trial_widths(const size_t *widths, size_t num_widths, size_t bins) {
    bool b = std::all_of(widths, widths + num_widths, [bins](size_t w) {
        return (w > 0) & (w < bins);
    });

    if (!b)
        throw std::invalid_argument("trial widths must be all > 0 and < columns");
}

/**
 * Compute the S/N of one pulse profile for each trial width.
 *
 * @param arr Input profile.
 * @param size Number of bins in the profile.
 * @param widths Trial widths; each must be greater than 0 and less than `size`.
 * @param num_widths Number of trial widths.
 * @param noisevar Variance of each folded-profile bin.
 * @param noisecov1 Circular covariance between adjacent folded-profile bins.
 * @param out Output buffer with capacity for `num_widths` S/N values.
 */
void snr1(
    const float *__restrict__ arr,
    size_t size,
    const size_t *widths,
    size_t num_widths,
    double noisevar,
    double noisecov1,
    float *__restrict__ out
) {
    const size_t wmax = *std::max_element(widths, widths + num_widths);
    float cpfsum[size + wmax];
    circular_prefix_sum(arr, size, size + wmax, cpfsum);
    const float sum = cpfsum[size - 1]; // sum of input array

    for (size_t iw = 0; iw < num_widths; ++iw) {
        const size_t w = widths[iw];
        // Height and baseline of a boxcar filter with width w bins
        // and zero mean and unit square sum
        const float h = std::sqrt((size - w) / float(size * w)); // boxcar height = +h
        const float b = w / float(size - w) * h;                 // boxcar baseline = -b
        const float dmax = diff_max(cpfsum + w, cpfsum, size);
        const double a1 = 1.0 - double(size) / (double(w) * (size - w));
        const double snr_variance = noisevar + 2.0 * noisecov1 * a1;
        const float snr = ((h + b) * dmax - b * sum) / std::sqrt(snr_variance);
        out[iw] = snr;
    }
}

/**
 * Compute S/N values for multiple pulse profiles and trial widths.
 *
 * @param input Input profiles, with one profile per row.
 * @param rows Number of profiles.
 * @param cols Number of bins per profile.
 * @param widths Trial widths; each must be greater than 0 and less than
 *               `cols`.
 * @param num_widths Number of trial widths.
 * @param noisevar Variance of each folded-profile bin.
 * @param noisecov1 Circular covariance between adjacent folded-profile bins.
 * @param out Output buffer with capacity for `rows * num_widths` values.
 */
void snr2(
    const float *__restrict__ input,
    size_t rows,
    size_t cols,
    const size_t *widths,
    size_t num_widths,
    double noisevar,
    double noisecov1,
    float *__restrict__ out
) {
    for (size_t i = 0; i < rows; ++i) {
        snr1(input + i * cols, cols, widths, num_widths, noisevar, noisecov1, out);
        out += num_widths;
    }
}

} // namespace riptide

#endif
