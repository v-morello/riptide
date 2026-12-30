#ifndef SNR_HPP
#define SNR_HPP

#include <algorithm>
#include <cmath>
#include <cstddef> // size_t
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "float16.hpp"

namespace riptide {

/** Add scalar `a` to each element of `x`, storing the result in `out`. */
inline void add_scalar(
    const float *__restrict__ x, size_t size, const float a, float *__restrict__ out
) {
    std::transform(x, x + size, out, [a](float xi) { return xi + a; });
}

/** Return the maximum elementwise difference `x[i] - y[i]`. */
inline float
diff_max(const float *__restrict__ x, const float *__restrict__ y, std::size_t size) {
    float result = x[0] - y[0];
    for (std::size_t i = 1; i < size; ++i) {
        result = std::max(result, x[i] - y[i]);
    }
    return result;
}

/**
 * Calculate a prefix sum while treating the input as circularly repeating.
 *
 * @param data Input array with `size` elements.
 * @param size Number of input elements.
 * @param margin Number of additional elements to calculate beyond the input size.
 *               Must be < `size`.
 * @param out Output buffer with capacity for `size + margin` elements.
 * @return Sum of the input data elements.
 */
inline float circular_prefix_sum(
    const float *__restrict__ data, size_t size, size_t margin, float *__restrict__ out
) {
    float acc = 0.0f;
    for (size_t i = 0; i < size; ++i) {
        acc += data[i];
        out[i] = acc;
    }

    add_scalar(out, margin, acc, out + size);
    return acc;
}

/** Validate the noise variance and lag-1 covariance. */
inline void check_noise_moments(double noisevar, double noisecov1) {
    // Written as !(a > b) so that NaN is rejected too.
    if (!(noisevar > 0.0))
        throw std::invalid_argument("noisevar must be > 0");

    if (!(noisecov1 >= 0.0))
        throw std::invalid_argument("noisecov1 must be >= 0");
}

/** Validate that every trial width is in `(0, bins)`; throw if not. */
inline void check_trial_widths(const size_t *widths, size_t num_widths, size_t bins) {
    const bool all_valid = std::all_of(widths, widths + num_widths, [bins](size_t w) {
        return w > 0 && w < bins;
    });

    if (!all_valid)
        throw std::invalid_argument("trial widths must be all > 0 and < columns");
}

/**
 * Precomputed S/N normalization factors for multiple trial widths.
 *
 * For a width w and n bins, the matched filter is a template equal to +h on
 * w bins and -b on the other n - w bins. h and b are chosen so that the
 * template has zero mean and unit sum of squares. Its dot product with a
 * profile can be rewritten using only two sums:
 *
 *     (h + b) * boxcar_sum  -  b * profile_sum
 *
 * The rest of the math is explained in the repository documentation.
 */
class FastSnr {
  public:
    /**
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
    )
        : widths_(widths, widths + num_widths),
          width_max_(*std::max_element(widths_.begin(), widths_.end())) {
        b_.reserve(widths_.size());
        hplusb_.reserve(widths_.size());
        noise_stddev_.reserve(widths_.size());

        for (size_t i = 0; i < widths_.size(); ++i) {
            const size_t w = widths_[i];
            const float h = std::sqrt((nbins - w) / float(nbins * w));
            const float b = w / float(nbins - w) * h;

            // a1 is the circular lag-1 autocorrelation of the template.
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

    size_t num_widths() const { return widths_.size(); }

    size_t width_max() const { return width_max_; }

  private:
    std::vector<float> b_;             // magnitude of the negative baseline
    std::vector<float> hplusb_;        // boxcar height plus baseline
    std::vector<double> noise_stddev_; // noise std. dev. of the filter output
    std::vector<size_t> widths_;
    size_t width_max_;
};

/** Convert a float16 row to float32, using F16C when available. */
inline void convert_float16_to_float(
    const float16 *__restrict__ input, size_t size, float *__restrict__ output
) {
    size_t i = 0;

#if RIPTIDE_FLOAT16_USE_SIMD
    constexpr size_t kWidth = 8;
    const size_t simd_end = size - (size % kWidth);

    for (; i < simd_end; i += kWidth) {
        const __m128i half =
            _mm_loadu_si128(reinterpret_cast<const __m128i *>(input + i));
        _mm256_storeu_ps(output + i, _mm256_cvtph_ps(half));
    }
#endif

    for (; i < size; ++i)
        output[i] = static_cast<float>(input[i]);
}

// Portable version: one profile at a time
template <typename T>
inline void snr2_portable(
    const T *__restrict__ input,
    size_t rows,
    size_t cols,
    const size_t *widths,
    size_t num_widths,
    double noisevar,
    double noisecov1,
    float *__restrict__ out
) {
    const FastSnr fast_snr(widths, num_widths, cols, noisevar, noisecov1);
    std::vector<float> prefix(cols + fast_snr.width_max());
    std::vector<float> converted;

    if constexpr (std::is_same_v<T, float16>)
        converted.resize(cols);

    for (size_t i = 0; i < rows; ++i) {
        const float *profile;
        if constexpr (std::is_same_v<T, float>) {
            profile = input + i * cols;
        } else {
            convert_float16_to_float(input + i * cols, cols, converted.data());
            profile = converted.data();
        }

        circular_prefix_sum(profile, cols, fast_snr.width_max(), prefix.data());
        const float profile_sum = prefix[cols - 1];

        for (size_t iw = 0; iw < num_widths; ++iw) {
            // Largest value of prefix[j + w] - prefix[j] for 0 <= j < cols
            const float best =
                diff_max(prefix.data() + fast_snr.width(iw), prefix.data(), cols);
            out[i * num_widths + iw] = fast_snr.compute(iw, best, profile_sum);
        }
    }
}

#if RIPTIDE_FLOAT16_USE_SIMD

/**
 * Float8: eight floats processed together
 *
 * Everything that touches raw intrinsics is in this section. Intrinsic names
 * read as: _mm256 (256-bit register), operation, ps (packed floats).
 */
struct Float8 {
    __m256 v; // one AVX register = 8 float "lanes"

    static Float8 zero() { return {_mm256_setzero_ps()}; }

    // Read / write 8 consecutive floats. The "u" (unaligned) forms work with
    // any memory address.
    static Float8 load(const float *p) { return {_mm256_loadu_ps(p)}; }
    static Float8 load(const float16 *p) {
        const __m128i half = _mm_loadu_si128(reinterpret_cast<const __m128i *>(p));
        return {_mm256_cvtph_ps(half)};
    }
    void store(float *p) const { _mm256_storeu_ps(p, v); }
};

// Each of these works lane by lane: result[k] = a[k] (op) b[k]
inline Float8 operator+(Float8 a, Float8 b) { return {_mm256_add_ps(a.v, b.v)}; }
inline Float8 operator-(Float8 a, Float8 b) { return {_mm256_sub_ps(a.v, b.v)}; }
inline Float8 max(Float8 a, Float8 b) { return {_mm256_max_ps(a.v, b.v)}; }

/**
 * Transpose an 8x8 matrix held in 8 registers: rows become columns.
 *
 * On input,  m[k] holds 8 consecutive bins of profile k.
 * On output, m[k] holds bin k of all 8 profiles (lane p = profile p).
 *
 * Below, the 8 input registers are called a, b, ..., h, and "a3" means lane 3
 * of a. AVX shuffles mostly work separately within each 4-lane half, shown
 * here with a "|" between the halves. We therefore interleave pairs, then
 * groups of four, then exchange halves.
 */
inline void transpose8x8(Float8 (&m)[8]) {
    // Step 1: interleave neighbouring rows.
    const __m256 ab01 = _mm256_unpacklo_ps(m[0].v, m[1].v); // a0 b0 a1 b1 | a4 b4 a5 b5
    const __m256 ab23 = _mm256_unpackhi_ps(m[0].v, m[1].v); // a2 b2 a3 b3 | a6 b6 a7 b7
    const __m256 cd01 = _mm256_unpacklo_ps(m[2].v, m[3].v);
    const __m256 cd23 = _mm256_unpackhi_ps(m[2].v, m[3].v);
    const __m256 ef01 = _mm256_unpacklo_ps(m[4].v, m[5].v);
    const __m256 ef23 = _mm256_unpackhi_ps(m[4].v, m[5].v);
    const __m256 gh01 = _mm256_unpacklo_ps(m[6].v, m[7].v);
    const __m256 gh23 = _mm256_unpackhi_ps(m[6].v, m[7].v);

    // Step 2: join pairs into groups of four.
    // 0x44 takes the first two lanes of each half from both inputs,
    // 0xEE takes the last two.
    const __m256 abcd04 =
        _mm256_shuffle_ps(ab01, cd01, 0x44); // a0 b0 c0 d0 | a4 b4 c4 d4
    const __m256 abcd15 =
        _mm256_shuffle_ps(ab01, cd01, 0xEE); // a1 b1 c1 d1 | a5 b5 c5 d5
    const __m256 abcd26 = _mm256_shuffle_ps(ab23, cd23, 0x44); // a2 ...      | a6 ...
    const __m256 abcd37 = _mm256_shuffle_ps(ab23, cd23, 0xEE); // a3 ...      | a7 ...
    const __m256 efgh04 = _mm256_shuffle_ps(ef01, gh01, 0x44);
    const __m256 efgh15 = _mm256_shuffle_ps(ef01, gh01, 0xEE);
    const __m256 efgh26 = _mm256_shuffle_ps(ef23, gh23, 0x44);
    const __m256 efgh37 = _mm256_shuffle_ps(ef23, gh23, 0xEE);

    // Step 3: combine 4-lane halves.
    // 0x20 joins the two first halves, 0x31 joins the two second halves.
    m[0].v = _mm256_permute2f128_ps(abcd04, efgh04, 0x20); // a0 b0 ... h0
    m[1].v = _mm256_permute2f128_ps(abcd15, efgh15, 0x20); // a1 b1 ... h1
    m[2].v = _mm256_permute2f128_ps(abcd26, efgh26, 0x20);
    m[3].v = _mm256_permute2f128_ps(abcd37, efgh37, 0x20);
    m[4].v = _mm256_permute2f128_ps(abcd04, efgh04, 0x31); // a4 b4 ... h4
    m[5].v = _mm256_permute2f128_ps(abcd15, efgh15, 0x31);
    m[6].v = _mm256_permute2f128_ps(abcd26, efgh26, 0x31);
    m[7].v = _mm256_permute2f128_ps(abcd37, efgh37, 0x31);
}

// ============================================================================
// Batched version: eight profiles at a time
//
// We keep the prefix sums of 8 profiles in one flat float array, grouped by
// bin rather than by profile. Writing Pp[j] for prefix sum j of profile p:
//
//     P0[0] P1[0] ... P7[0] | P0[1] P1[1] ... P7[1] | P0[2] ...
//     <----- entry 0 -----> | <----- entry 1 -----> |
//
// Pp[j] is at index 8 * j + p. Loading 8 floats from index 8 * j therefore
// gives prefix sum j of all 8 profiles in one AVX register.
// ============================================================================

/**
 * Step A: fill the circular prefix sums of 8 consecutive profiles.
 *
 * @param batch  First of the 8 profiles (each `cols` >= 8 floats long).
 * @param prefix Receives cols + width_max entries (width_max < cols).
 * @return The total sum of each of the 8 profiles.
 */
template <typename T>
inline Float8 circular_prefix_sums8(
    const T *batch, size_t cols, size_t width_max, Float8 *prefix
) {
    Float8 running_sum = Float8::zero();

    // Process the profiles in chunks of 8 bins.
    for (size_t j = 0; j < cols; j += 8) {
        // If cols is not a multiple of 8, the last chunk is moved back so that
        // it ends exactly at the end of the profile. It then overlaps the
        // previous chunk.
        const size_t start = std::min(j, cols - 8);

        Float8 bins[8];
        for (size_t p = 0; p < 8; ++p)
            bins[p] = Float8::load(batch + p * cols + start);

        transpose8x8(bins); // now bins[k] = bin (start + k) of all profiles

        // Begin at j - start to skip bins that were already added.
        for (size_t k = j - start; k < 8; ++k) {
            running_sum = running_sum + bins[k];
            prefix[start + k] = running_sum;
        }
    }

    const Float8 total = running_sum;

    // Wrap-around extension.
    for (size_t j = 0; j < width_max; ++j)
        prefix[cols + j] = prefix[j] + total;

    return total;
}

/**
 * Step B: for one batch of widths, find the largest boxcar sum of each profile.
 *
 * On return, best[u] holds the maxima for widths[u] (one lane per profile).
 * Processing a batch means each prefix[j] is loaded once for all its widths.
 */
constexpr size_t WIDTHS_BATCH = 4;

inline void max_boxcar_sums8(
    const Float8 *prefix,
    size_t cols,
    const size_t (&widths)[WIDTHS_BATCH],
    Float8 (&best)[WIDTHS_BATCH]
) {
    // Start with the boxcar at j = 0.
    for (size_t u = 0; u < WIDTHS_BATCH; ++u)
        best[u] = prefix[widths[u]] - prefix[0];

    // Then try every other starting position.
    for (size_t j = 1; j < cols; ++j) {
        const Float8 start = prefix[j];

        for (size_t u = 0; u < WIDTHS_BATCH; ++u) {
            const Float8 end = prefix[j + widths[u]];
            best[u] = max(best[u], end - start);
        }
    }
}

/**
 * Compute S/N values in batches of eight profiles.
 *
 * Falls back to snr2_portable for profiles with fewer than 8 bins, and for
 * the rows left over after the last full batch.
 *
 * Parameters are the same as for snr2().
 */
template <typename T>
inline void snr2_avx_batch8(
    const T *__restrict__ input,
    size_t rows,
    size_t cols,
    const size_t *widths,
    size_t num_widths,
    double noisevar,
    double noisecov1,
    float *__restrict__ out
) {
    // The transpose needs at least 8 bins.
    if (cols < 8) {
        snr2_portable(input, rows, cols, widths, num_widths, noisevar, noisecov1, out);
        return;
    }

    const FastSnr fast_snr(widths, num_widths, cols, noisevar, noisecov1);
    const size_t width_max = fast_snr.width_max();

    // Scratch space, reused by every batch: one Float8 per prefix sum.
    // 32-byte ealigned under C++17
    std::vector<Float8> prefix(cols + width_max);

    size_t row = 0; // first row of the current batch

    for (; rows - row >= 8; row += 8) {
        // Step A: prefix sums
        float profile_sums[8];
        circular_prefix_sums8(input + row * cols, cols, width_max, prefix.data())
            .store(profile_sums);

        // Loop over the trial widths, WIDTHS_BATCH at a time.
        for (size_t first = 0; first < num_widths; first += WIDTHS_BATCH) {
            const size_t count = std::min(WIDTHS_BATCH, num_widths - first);

            // The last group may have fewer widths. Fill the unused
            // slots by repeating the last one; their results are ignored.
            size_t group[WIDTHS_BATCH];
            for (size_t u = 0; u < WIDTHS_BATCH; ++u)
                group[u] = widths[first + std::min(u, count - 1)];

            // Step B: best boxcar sums
            Float8 best[WIDTHS_BATCH];
            max_boxcar_sums8(prefix.data(), cols, group, best);

            // Step C: convert to S/N, one value at a time
            for (size_t u = 0; u < count; ++u) {
                const size_t iw = first + u;
                float boxcar_sums[8];
                best[u].store(boxcar_sums);

                for (size_t p = 0; p < 8; ++p) {
                    out[(row + p) * num_widths + iw] =
                        fast_snr.compute(iw, boxcar_sums[p], profile_sums[p]);
                }
            }
        }
    }

    // Leftover rows (fewer than 8)
    if (row < rows) {
        snr2_portable(
            input + row * cols,
            rows - row,
            cols,
            widths,
            num_widths,
            noisevar,
            noisecov1,
            out + row * num_widths
        );
    }
}
#endif // RIPTIDE_FLOAT16_USE_SIMD

/**
 * Compute S/N values for multiple pulse profiles and trial widths.
 *
 * Arguments are not validated here: see check_noise_moments() and
 * check_trial_widths().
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
template <typename T>
inline void snr2(
    const T *__restrict__ input,
    size_t rows,
    size_t cols,
    const size_t *widths,
    size_t num_widths,
    double noisevar,
    double noisecov1,
    float *__restrict__ out
) {
    static_assert(
        std::is_same_v<T, float> || std::is_same_v<T, float16>,
        "S/N input type must be float or float16"
    );

#if RIPTIDE_FLOAT16_USE_SIMD
    snr2_avx_batch8(input, rows, cols, widths, num_widths, noisevar, noisecov1, out);
#else
    snr2_portable(input, rows, cols, widths, num_widths, noisevar, noisecov1, out);
#endif
}

} // namespace riptide

#endif // SNR_HPP