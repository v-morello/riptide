#ifndef PERIODOGRAM_HPP
#define PERIODOGRAM_HPP

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef> // size_t
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "downsample.hpp"
#include "snr.hpp"
#include "transforms.hpp"

namespace riptide {

/**
 * Throw `std::invalid_argument` when a periodogram argument check fails.
 *
 * @param condition Condition that must be true.
 * @param errmsg Message included in the exception when `condition` is false.
 */
void check_arg(bool condition, std::string const &errmsg) {
    if (!(condition))
        throw std::invalid_argument(errmsg);
}

/**
 * Return the trial period for a transform shift / FFA row index,
 * in sampling intervals.
 *
 * @param rows Number of rows in the FFA transform; must be positive.
 * @param cols Number of columns (fold bins) in the FFA transform.
 * @param shift Transform row shift; must be less than `rows`.
 * @return Trial period in sampling intervals.
 */
double trial_period_samples(size_t rows, size_t cols, size_t shift) {
    if ((rows == 0) || (cols == 0))
        throw std::invalid_argument("rows and cols must be > 0");
    if (rows == 1)
        return static_cast<double>(cols);

    shift = std::clamp(shift, size_t{0}, rows - 1);
    const double bins = static_cast<double>(cols);
    return bins * bins / (bins - shift / (rows - 1.0));
}

/**
 * Return the number of leading FFA rows whose trial period is
 * strictly less than `pmax`.
 *
 * @param rows Number of rows in the FFA transform.
 * @param cols Number of columns (fold bins) in the FFA transform.
 * @param pmax Trial-period limit in sampling intervals.
 * @return Number of leading rows to evaluate.
 */
size_t usable_ffa_rows(size_t rows, size_t cols, double pmax) {
    if (rows == 0)
        return 0;
    if (rows == 1)
        return cols < pmax ? 1 : 0;

    const double x = cols * (rows - 1.0) * (1.0 - cols / pmax);
    return std::clamp(std::ceil(x), 0.0, static_cast<double>(rows));
}

/**
 * Search parameters used to construct a periodogram execution plan.
 */
struct PeriodogramConfig {
    size_t size;       ///< Number of input time-series samples.
    double tsamp;      ///< Sampling interval in seconds.
    double period_min; ///< Lower search-period bound in seconds.
    double period_max; ///< Upper search-period bound in seconds.
    size_t bins_min;   ///< Minimum number of fold bins.
    size_t bins_max;   ///< Maximum number of fold bins.
    size_t num_widths; ///< Number of trial pulse widths.
};

/**
 * Validate the sampling interval, search period range, and fold-bin limits.
 *
 * @param config Search dimensions and period/fold-bin limits.
 * @throws std::invalid_argument If a required configuration constraint is
 *                               violated.
 */
void validate_periodogram_config(PeriodogramConfig const &config) {
    check_arg(config.tsamp > 0, "tsamp must be > 0");
    check_arg(config.period_min > 0, "period_min must be > 0");
    check_arg(
        config.period_max > config.period_min, "period_max must be > period_min"
    );
    check_arg(config.bins_min > 1, "bins_min must be > 1");
    check_arg(
        config.bins_max >= config.bins_min, "bins_max must be >= bins_min"
    );
    check_arg(
        config.period_min >= config.tsamp * config.bins_min,
        "Must have: period_min >= tsamp * bins_min "
    );
    // NOTE: we don't check period_max, the search will automatically stop when
    // the maximum allowable trial period is reached
}

/**
 * Description of one FFA transform and the rows it contributes to the output.
 */
struct TransformSpec {
    size_t bins;          ///< Number of fold bins used by the transform.
    size_t rows;          ///< Number of rows in the full FFA transform.
    size_t rows_eval;     ///< Number of leading rows evaluated and written.
    size_t output_offset; ///< First output row reserved for this transform.
};

/**
 * Downsampling configuration and transform schedule for one search octave.
 * An octave corresponds to one downsampling stage of the input time series
 * (technically, it should be called a pseudo-octave)
 */
struct OctaveSpec {
    double factor; ///< Downsampling factor applied to the input time series.
    double tau; ///< Sampling interval after downsampling, in seconds.
    size_t size; ///< Number of samples after downsampling.
    double noisevar; ///< Per-sample noise variance in input-variance units.
    double noisecov1; ///< Lag-1 noise covariance in input-variance units.
    std::vector<TransformSpec> transform_specs; ///< Transforms at this resolution.
};

/**
 * Precomputed execution schedule for a periodogram search.
 *
 * The plan records each downsampling octave and transform exactly once,
 * including contiguous output offsets and the exact total output length.
 */
class PeriodogramPlan {
  public:
    /**
     * Build and validate the periodogram schedule.
     *
     * @param config Search dimensions and period/fold-bin limits.
     * @throws std::invalid_argument If a search argument or downsampling factor
     *                               is invalid.
     * @throws std::overflow_error If the total periodogram length exceeds `size_t`.
     */
    explicit PeriodogramPlan(PeriodogramConfig config) : config_(config) {
        validate_periodogram_config(config_);

        // Initial downsampling factor
        // We want: ds_ini * tsamp * bmin = period_min
        const double ds_ini = config_.period_min / (config_.tsamp * config_.bins_min);

        // Geometric growth factor for the downsampling factor
        const double ds_geo = (config_.bins_max + 1.0) / config_.bins_min;

        // Number of required downsampling octaves
        const size_t num_octaves =
            std::ceil(std::log(config_.period_max / config_.period_min) / std::log(ds_geo));
        max_samples_ = downsampled_size(config_.size, ds_ini);
        octaves_.reserve(num_octaves);

        for (size_t octave_index = 0; octave_index < num_octaves; ++octave_index) {
            const double factor = ds_ini * std::pow(ds_geo, octave_index);
            const double tau = factor * config_.tsamp;
            const double period_max_samples = config_.period_max / tau;
            const size_t n = downsampled_size(config_.size, factor);

            // Match the check downsample() performs before calculating moments.
            if (factor != 1.0)
                check_downsampling_factor(config_.size, factor);
            const auto [noisevar, noisecov1] =
                downsampled_noise_moments(config_.size, factor);

            // bstop is inclusive, and must not exceed n.
            const size_t bstop =
                std::min({config_.bins_max, n, size_t(period_max_samples)});
            OctaveSpec octave{
                factor, tau, n, noisevar, noisecov1, {}
            };

            for (size_t bins = config_.bins_min; bins <= bstop; ++bins) {
                const size_t rows = n / bins;
                const double period_ceil = std::min(period_max_samples, bins + 1.0);
                const size_t rows_eval = usable_ffa_rows(rows, bins, period_ceil);

                octave.transform_specs.push_back(
                    TransformSpec{bins, rows, rows_eval, total_periods_}
                );
                total_periods_ += rows_eval;
            }

            octaves_.push_back(std::move(octave));
        }
    }

    /** Return the validated search configuration. */
    const PeriodogramConfig &config() const { return config_; }

    /** Return the immutable downsampling-octave schedule. */
    const std::vector<OctaveSpec> &octaves() const { return octaves_; }

    /** Return the exact number of period rows produced by the plan. */
    size_t total_periods() const { return total_periods_; }

    /** Return the largest downsampled input size required for scratch buffers. */
    size_t max_samples() const { return max_samples_; }

  private:
    PeriodogramConfig config_; ///< Validated input search parameters.
    std::vector<OctaveSpec> octaves_; ///< Ordered downsampling and transform schedule.
    size_t total_periods_ = 0; ///< Total number of emitted period trials.
    size_t max_samples_ = 0; ///< Maximum downsampled sample count across octaves.
};

/**
 * Views of the input and output arrays for the periodogram computation.
 * Array sizes are stored in PeriodogramPlan.
*/
struct PeriodogramArraysView {
    const float* data;    ///< Pointer to the input time-series data.
    const size_t* widths; ///< Array of trial pulse widths.
    double* periods;      ///< Output array for trial periods.
    uint32_t* foldbins;   ///< Output array for fold bins.
    float* snr;           ///< Output array for signal-to-noise ratios.
};

/**
 * Scratch buffers owned by one periodogram worker.
 */
struct PeriodogramWorkspace {
    explicit PeriodogramWorkspace(size_t size)
        : downsample(new float[size]),
          transform_temp(new float[size]),
          transform_output(new float[size]) {}

    std::unique_ptr<float[]> downsample;
    std::unique_ptr<float[]> transform_temp;
    std::unique_ptr<float[]> transform_output;
};

/**
 * Compute a periodogram using a precomputed execution plan.
 *
 * The input time series must be normalised to zero mean and unit variance.
 * Output rows are written to the offsets recorded by `plan`.
 *
 * @param data Normalised input time-series samples.
 * @param widths Trial pulse widths in fold bins; each must be positive and
 *               smaller than the bin count of every transform.
 * @param num_widths Number of trial pulse widths.
 * @param plan Precomputed search schedule for this input length.
 * @param periods Output trial periods in seconds; capacity must be
 *                `plan.total_periods()`.
 * @param foldbins Output fold-bin count for each period; capacity must be
 *                 `plan.total_periods()`.
 * @param snr Row-major S/N output with capacity for
 *            `plan.total_periods() * num_widths` values.
 * @param num_threads Maximum number of workers used across downsampling
 *                    octaves; must be positive.
 */
void periodogram(
    PeriodogramArraysView arrays,
    const PeriodogramPlan &plan,
    size_t num_threads
) {
    if (num_threads == 0)
        throw std::invalid_argument("num_threads must be > 0");

    const auto &octaves = plan.octaves();
    if (octaves.empty())
        return;

    const size_t worker_count = std::min(num_threads, octaves.size());
    std::atomic<size_t> next_octave{0};
    std::atomic<bool> stop{false};
    std::mutex exception_mutex;
    std::exception_ptr worker_exception;

    auto worker = [&]() {
        try {
            PeriodogramWorkspace workspace(plan.max_samples());
            const size_t num_widths = plan.config().num_widths;

            while (!stop.load()) {
                const size_t octave_index = next_octave.fetch_add(1);
                if (octave_index >= octaves.size())
                    return;

                const auto &octave = octaves[octave_index];
                const float *input = arrays.data;
                // downsample() requires f > 1, but we still allow searching
                // the data at their original resolution.
                if (octave.factor != 1.0) {
                    downsample(
                        arrays.data,
                        plan.config().size,
                        octave.factor,
                        workspace.downsample.get()
                    );
                    input = workspace.downsample.get();
                }

                for (const auto &tspec : octave.transform_specs) {
                    transform(
                        input,
                        tspec.rows,
                        tspec.bins,
                        workspace.transform_temp.get(),
                        workspace.transform_output.get()
                    );

                    float *transform_snr = arrays.snr + tspec.output_offset * num_widths;

                    snr2(
                        workspace.transform_output.get(),
                        tspec.rows_eval,
                        tspec.bins,
                        arrays.widths,
                        num_widths,
                        tspec.rows * octave.noisevar,
                        tspec.rows * octave.noisecov1,
                        transform_snr
                    );

                    for (size_t s = 0; s < tspec.rows_eval; ++s) {
                        const size_t output_index = tspec.output_offset + s;
                        arrays.periods[output_index] =
                            octave.tau *
                            trial_period_samples(tspec.rows, tspec.bins, s);
                        arrays.foldbins[output_index] = tspec.bins;
                    }
                }
            }
        } catch (...) {
            stop.store(true);
            std::lock_guard<std::mutex> lock(exception_mutex);
            if (!worker_exception)
                worker_exception = std::current_exception();
        }
    };

    if (worker_count == 1) {
        worker();
        if (worker_exception)
            std::rethrow_exception(worker_exception);
        return;
    }

    std::vector<std::thread> workers;
    workers.reserve(worker_count);
    try {
        for (size_t i = 0; i < worker_count; ++i)
            workers.emplace_back(worker);
    } catch (...) {
        const auto thread_exception = std::current_exception();
        stop.store(true);
        for (auto &thread : workers)
            thread.join();
        std::rethrow_exception(thread_exception);
    }

    for (auto &thread : workers)
        thread.join();
    if (worker_exception)
        std::rethrow_exception(worker_exception);
}

} // namespace riptide

#endif // PERIODOGRAM_HPP
