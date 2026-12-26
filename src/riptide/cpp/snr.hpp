#ifndef SNR_HPP
#define SNR_HPP

#include <algorithm>
#include <cmath>
#include <cstddef> // size_t
#include <stdexcept>

#include "kernels.hpp"

namespace riptide {

/** Validate the noise variance and lag-1 covariance. */
void check_noise_moments(double noisevar, double noisecov1) {
    if (!(noisevar > 0.0))
        throw std::invalid_argument("noisevar must be > 0");

    if (!(noisecov1 >= 0.0))
        throw std::invalid_argument("noisecov1 must be >= 0");
}

/** Validate that every trial width is in `(0, bins)`; throw if not. */
void check_trial_widths(const size_t *widths, size_t num_widths, size_t bins) {
    bool b = std::all_of(widths, widths + num_widths, [bins](size_t w) {
        return (w > 0) & (w < bins);
    });

    if (!b)
        throw std::invalid_argument("trial widths must be all > 0 and < columns");
}

/** Precomputed S/N normalization factors for multiple trial widths. */
class FastSnr {
  public:
    /**
     * Constructor for FastSnr.
     *
     * @param widths Array of trial widths.
     * @param num_widths Number of trial widths.
     * @param nbins Number of bins in the profile.
     * @param noisevar Variance of each folded-profile bin.
     * @param noisecov1 Circular covariance between adjacent folded-profile bins.
     */
    FastSnr(
        const size_t *widths,
        size_t num_widths,
        size_t nbins,
        double noisevar,
        double noisecov1
    ) {
        b_.reserve(num_widths);
        hplusb_.reserve(num_widths);
        noise_stddev_.reserve(num_widths);
        widths_ = widths;
        num_widths_ = num_widths;
        width_max_ = *std::max_element(widths, widths + num_widths);

        for (size_t i = 0; i < num_widths; ++i) {
            const size_t w = widths[i];
            const float h = std::sqrt((nbins - w) / float(nbins * w));
            const float b = w / float(nbins - w) * h;
            const double a1 = 1.0 - double(nbins) / (double(w) * (nbins - w));
            const double snr_variance = noisevar + 2.0 * noisecov1 * a1;

            b_.push_back(b);
            hplusb_.push_back(h + b);
            noise_stddev_.push_back(std::sqrt(snr_variance));
        }
    }

    float compute(size_t width_index, float boxcar_sum, float profile_sum) const {
        return (hplusb_[width_index] * boxcar_sum - b_[width_index] * profile_sum) /
               noise_stddev_[width_index];
    }

    size_t width(size_t index) const { return widths_[index]; }

    size_t num_widths() const { return num_widths_; }

    size_t width_max() const { return width_max_; }

  private:
    // boxcar baseline values (negative)
    std::vector<float> b_;

    // boxcar height plus baseline values
    std::vector<float> hplusb_;

    // standard deviation of the noise in folded profiles
    std::vector<double> noise_stddev_;

    // Const pointer to original trial widths
    const size_t *widths_;

    // Number of trial widths
    size_t num_widths_;

    // Maximum trial width
    size_t width_max_;
};

void snr_from_prefix(
    const float *cpfsum, size_t cols, const FastSnr &fast_snr, float *out
) {
    const float profile_sum = cpfsum[cols - 1];

    for (size_t iw = 0; iw < fast_snr.num_widths(); ++iw) {
        const size_t width = fast_snr.width(iw);
        const float dmax = diff_max(cpfsum + width, cpfsum, cols);
        out[iw] = fast_snr.compute(iw, dmax, profile_sum);
    }
}

void snr_row(
    const float *profile,
    size_t cols,
    const FastSnr &fast_snr,
    float *cpfsum,
    float *out
) {
    circular_prefix_sum(profile, cols, fast_snr.width_max(), cpfsum);
    snr_from_prefix(cpfsum, cols, fast_snr, out);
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
    FastSnr fast_snr(widths, num_widths, cols, noisevar, noisecov1);

    for (size_t i = 0; i < rows; ++i) {
        const size_t width_max = fast_snr.width_max();
        const float *profile = input + i * cols;
        float cpfsum[cols + width_max];
        snr_row(profile, cols, fast_snr, cpfsum, out);
        out += fast_snr.num_widths();
    }
}

} // namespace riptide

#endif
