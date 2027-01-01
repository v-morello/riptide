#ifndef PERIODOGRAM_HPP
#define PERIODOGRAM_HPP

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef> // size_t
#include <cstdint>
#include <future>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include "checks.hpp"
#include "snr.hpp"
#include "time_series_preprocessing.hpp"
#include "transforms.hpp"

namespace riptide {

namespace detail {
inline constexpr size_t kMaxPrecomputedLevel = 3;
} // namespace detail

/**
 * Return the trial period for a transform shift / FFA row index,
 * in sampling intervals.
 *
 * @param rows Number of rows in the FFA transform; must be positive.
 * @param cols Number of columns (fold bins) in the FFA transform.
 * @param shift Transform row shift; must be less than `rows`.
 * @return Trial period in sampling intervals.
 */
inline double trial_period_samples(size_t rows, size_t cols, size_t shift) {
    detail::require(rows > 0 && cols > 0, "rows and cols must be > 0");
    if (rows == 1)
        return static_cast<double>(cols);

    shift = std::min(shift, rows - 1);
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
inline size_t usable_ffa_rows(size_t rows, size_t cols, double pmax) {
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
inline void validate_periodogram_config(PeriodogramConfig const &config) {
    detail::require(config.tsamp > 0, "tsamp must be > 0");
    detail::require(config.period_min > 0, "period_min must be > 0");
    detail::require(
        config.period_max > config.period_min, "period_max must be > period_min"
    );
    detail::require(config.bins_min > 1, "bins_min must be > 1");
    detail::require(config.bins_max >= config.bins_min, "bins_max must be >= bins_min");
    detail::require(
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
    double factor;               ///< Downsampling factor applied to the input time series.
    size_t precomputed_level;    ///< Power-of-two input level used by this octave.
    double residual_factor;      ///< Downsampling factor applied after the input level.
    double tau;                  ///< Sampling interval after downsampling, in seconds.
    size_t size;                 ///< Number of samples after downsampling.
    double noisevar;             ///< Per-sample noise variance in input-variance units.
    double noisecov1;            ///< Lag-1 noise covariance in input-variance units.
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
        const size_t num_octaves = std::ceil(
            std::log(config_.period_max / config_.period_min) / std::log(ds_geo)
        );
        max_samples_ = downsampled_size(config_.size, ds_ini);
        octaves_.reserve(num_octaves);

        for (size_t octave_index = 0; octave_index < num_octaves; ++octave_index) {
            const double factor = ds_ini * std::pow(ds_geo, octave_index);
            const double tau = factor * config_.tsamp;
            const double period_max_samples = config_.period_max / tau;
            const size_t n = downsampled_size(config_.size, factor);

            check_downsampling_factor(config_.size, factor);
            const auto [noisevar, noisecov1] =
                downsampled_noise_moments(config_.size, factor);

            size_t precomputed_level = 0;
            size_t precomputed_factor = 1;
            while (
                precomputed_level < detail::kMaxPrecomputedLevel &&
                static_cast<double>(precomputed_factor) <= factor / 2.0
            ) {
                precomputed_factor *= 2;
                ++precomputed_level;
            }

            double residual_factor = factor / static_cast<double>(precomputed_factor);
            while (
                precomputed_level > 0 &&
                downsampled_size(config_.size / precomputed_factor, residual_factor) != n
            ) {
                precomputed_factor /= 2.0;
                --precomputed_level;
                residual_factor = factor / static_cast<double>(precomputed_factor);
            }

            // bstop is inclusive, and must not exceed n.
            const size_t bstop =
                std::min({config_.bins_max, n, size_t(period_max_samples)});
            OctaveSpec octave{
                factor,
                precomputed_level,
                residual_factor,
                tau,
                n,
                noisevar,
                noisecov1,
                {}};

            for (size_t bins = config_.bins_min; bins <= bstop; ++bins) {
                const size_t rows = n / bins;
                const double period_ceil = std::min(period_max_samples, bins + 1.0);
                const size_t rows_eval = usable_ffa_rows(rows, bins, period_ceil);

                octave.transform_specs.push_back(TransformSpec{
                    bins, rows, rows_eval, total_periods_});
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
    PeriodogramConfig config_;        ///< Validated input search parameters.
    std::vector<OctaveSpec> octaves_; ///< Ordered downsampling and transform schedule.
    size_t total_periods_ = 0;        ///< Total number of emitted period trials.
    size_t max_samples_ = 0; ///< Maximum downsampled sample count across octaves.
};

namespace detail {

template <typename T>
void precompute_input_levels(
    const float *data_float32,
    size_t num_samples,
    double input_offset,
    double input_noise_variance,
    std::vector<std::vector<T>> &levels
) {
    levels[0].resize(num_samples);
    size_t level_size = num_samples;
    for (size_t level = 1; level < levels.size(); ++level) {
        level_size /= 2;
        levels[level].resize(level_size);
    }

    normalise<T>(
        data_float32, num_samples, input_offset, input_noise_variance, levels[0].data()
    );

    const auto store_sum = [](float sum) -> T {
        if constexpr (std::is_same_v<T, float16>)
            return float32_to_float16(sum);
        else
            return sum;
    };

    const T *samples = levels[0].data();
    const size_t num_blocks = num_samples / 8;
    for (size_t block = 0; block < num_blocks; ++block) {
        const size_t offset = block * 8;
        const float x0 = static_cast<float>(samples[offset]);
        const float x1 = static_cast<float>(samples[offset + 1]);
        const float x2 = static_cast<float>(samples[offset + 2]);
        const float x3 = static_cast<float>(samples[offset + 3]);
        const float x4 = static_cast<float>(samples[offset + 4]);
        const float x5 = static_cast<float>(samples[offset + 5]);
        const float x6 = static_cast<float>(samples[offset + 6]);
        const float x7 = static_cast<float>(samples[offset + 7]);

        const float s01 = x0 + x1;
        const float s23 = x2 + x3;
        const float s45 = x4 + x5;
        const float s67 = x6 + x7;
        const float s0123 = s01 + s23;
        const float s4567 = s45 + s67;

        const size_t level1_offset = block * 4;
        const size_t level2_offset = block * 2;
        levels[1][level1_offset] = store_sum(s01);
        levels[1][level1_offset + 1] = store_sum(s23);
        levels[1][level1_offset + 2] = store_sum(s45);
        levels[1][level1_offset + 3] = store_sum(s67);
        levels[2][level2_offset] = store_sum(s0123);
        levels[2][level2_offset + 1] = store_sum(s4567);
        levels[3][block] = store_sum(s0123 + s4567);
    }

    const size_t tail_offset = num_blocks * 8;
    const size_t tail_size = num_samples - tail_offset;
    for (size_t pair = 0; pair < tail_size / 2; ++pair) {
        const size_t offset = tail_offset + pair * 2;
        const float sum = static_cast<float>(samples[offset]) +
                          static_cast<float>(samples[offset + 1]);
        levels[1][num_blocks * 4 + pair] = store_sum(sum);
    }
    if (tail_size >= 4) {
        const float s01 = static_cast<float>(samples[tail_offset]) +
                          static_cast<float>(samples[tail_offset + 1]);
        const float s23 = static_cast<float>(samples[tail_offset + 2]) +
                          static_cast<float>(samples[tail_offset + 3]);
        levels[2][num_blocks * 2] = store_sum(s01 + s23);
    }
}

} // namespace detail

/**
 * Owned periodogram input data and trial widths.
 */
template <typename T> class PeriodogramInput {
  public:
    static_assert(
        std::is_same_v<T, float> || std::is_same_v<T, float16>,
        "Periodogram input type must be float or float16"
    );

    PeriodogramInput(
        const float *data_float32,
        size_t num_samples,
        double input_offset,
        double input_noise_variance,
        std::vector<size_t> widths
    )
        : widths_(std::move(widths)), levels_(detail::kMaxPrecomputedLevel + 1) {
        detail::require(input_noise_variance > 0.0, "input_noise_variance must be > 0");
        detail::precompute_input_levels<T>(
            data_float32,
            num_samples,
            input_offset,
            input_noise_variance,
            levels_
        );
    }

    /** Return the owned input samples in the selected computation type. */
    const std::vector<T> &data() const noexcept { return levels_[0]; }

    /** Return the owned input samples at a power-of-two downsampling level. */
    const std::vector<T> &data_at_level(size_t level) const {
        detail::require(level < levels_.size(), "input downsampling level is unavailable");
        return levels_[level];
    }

    /** Return the owned trial pulse widths. */
    const std::vector<size_t> &widths() const noexcept { return widths_; }

  private:
    std::vector<size_t> widths_;
    std::vector<std::vector<T>> levels_;
};

/**
 * Views of the output arrays for the periodogram computation.
 * Array sizes are stored in PeriodogramPlan.
 */
struct PeriodogramOutputView {
    double *periods;    ///< Output array for trial periods.
    uint32_t *foldbins; ///< Output array for fold bins.
    float *snr;         ///< Output array for signal-to-noise ratios.
};

/**
 * Scratch buffers owned by one periodogram worker.
 */
template <typename T> struct PeriodogramWorkspace {
    explicit PeriodogramWorkspace(size_t size)
        : downsample(new T[size]), transform_temp(new T[size]),
          transform_output(new T[size]) {}

    std::unique_ptr<T[]> downsample;
    std::unique_ptr<T[]> transform_temp;
    std::unique_ptr<T[]> transform_output;
};

/** Execute one downsampling octave and write its periodogram rows. */
template <typename T>
void process_octave(
    const OctaveSpec &octave,
    const PeriodogramInput<T> &input,
    PeriodogramOutputView output,
    PeriodogramWorkspace<T> &workspace
) {
    const size_t num_widths = input.widths().size();

    // Keep each octave at the same target noise variance for either storage type.
    const double scale = std::sqrt(1 / octave.noisevar);
    const double snr_noisecov1 =
        kFloat16TargetNoiseVariance * (octave.noisecov1 / octave.noisevar);
    const auto &precomputed_data = input.data_at_level(octave.precomputed_level);
    scale_and_downsample<T>(
        precomputed_data.data(),
        precomputed_data.size(),
        scale,
        octave.residual_factor,
        workspace.downsample.get()
    );

    const T *downsampled_input = workspace.downsample.get();

    for (const auto &tspec : octave.transform_specs) {
        transform(
            downsampled_input,
            tspec.rows,
            tspec.bins,
            workspace.transform_temp.get(),
            workspace.transform_output.get()
        );

        snr2(
            workspace.transform_output.get(),
            tspec.rows_eval,
            tspec.bins,
            input.widths(),
            tspec.rows * kFloat16TargetNoiseVariance,
            tspec.rows * snr_noisecov1,
            output.snr + tspec.output_offset * num_widths
        );

        for (size_t s = 0; s < tspec.rows_eval; ++s) {
            const size_t output_index = tspec.output_offset + s;
            output.periods[output_index] =
                octave.tau * trial_period_samples(tspec.rows, tspec.bins, s);
            output.foldbins[output_index] = tspec.bins;
        }
    }
}

/**
 * Execute a precomputed periodogram plan in parallel.
 *
 * @param plan Precomputed search schedule to execute.
 * @param input Owned input data and associated search values.
 * @param output Views of the output arrays.
 * @param max_threads Maximum worker count; must be positive.
 * @throws std::invalid_argument If the input does not match the plan,
 *                               `max_threads` is zero, or a trial width is
 *                               not valid for a transform's fold bins. In the
 *                               last case, output may be partially written.
 */
template <typename T>
void compute_periodogram(
    const PeriodogramPlan &plan,
    const PeriodogramInput<T> &input,
    PeriodogramOutputView output,
    size_t max_threads
) {
    detail::require(max_threads > 0, "num_threads must be > 0");
    detail::require(
        input.data().size() == plan.config().size,
        "input data length must match PeriodogramConfig.size"
    );
    detail::require(
        input.widths().size() == plan.config().num_widths,
        "input widths count must match PeriodogramConfig.num_widths"
    );

    const auto &octaves = plan.octaves();
    if (octaves.empty())
        return;

    std::atomic<size_t> next{0};
    auto worker = [&] {
        try {
            PeriodogramWorkspace<T> workspace(plan.max_samples());
            for (size_t i; (i = next++) < octaves.size();)
                process_octave(octaves[i], input, output, workspace);
        } catch (...) {
            next = octaves.size();
            throw;
        }
    };

    std::vector<std::future<void>> futures;
    for (size_t i = 1; i < std::min(max_threads, octaves.size()); ++i)
        futures.push_back(std::async(std::launch::async, worker));

    worker();
    for (auto &future : futures)
        future.get();
}

} // namespace riptide

#endif // PERIODOGRAM_HPP
