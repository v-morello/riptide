#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <cstdint>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "periodogram.hpp"
#include "running_median.hpp"
#include "snr.hpp"
#include "time_series_preprocessing.hpp"
#include "transforms.hpp"

namespace py = pybind11;
using float16 = riptide::float16;

// Map riptide::float16 (half_float::half) to numpy.float16
namespace pybind11 {
namespace detail {

template <> struct npy_format_descriptor<float16> {
    static constexpr auto name = const_name("float16");

    static pybind11::dtype dtype() {
        constexpr int NPY_HALF_TYPENUM = 23; // NPY_HALF in the NumPy C API
        auto *ptr = npy_api::get().PyArray_DescrFromType_(NPY_HALF_TYPENUM);
        if (!ptr) {
            throw error_already_set();
        }
        return reinterpret_steal<pybind11::dtype>(ptr);
    }
};

} // namespace detail
} // namespace pybind11

// Shorthand for allocating a new array to be returned as a numpy array to the
// python caller. Also a sneaky workaround the fact that the constructor of
// pybind11::array_t now expects an initializer list of ssize_t (signed),
// rather than size_t (unsigned). This avoids a narrowing conversion error.
// See: https://github.com/v-morello/riptide/issues/4
template <typename T>
py::array_t<T> new_cstyle_array(std::initializer_list<size_t> shape) {
    return py::array_t<T, py::array::c_style>(shape);
}

template <typename T> void assert_c_contiguous(py::array_t<T> arr) {
    const bool b = arr.flags() & py::detail::npy_api::NPY_ARRAY_C_CONTIGUOUS_;
    if (!b) {
        throw std::invalid_argument("Input numpy array must be contiguous in memory");
    }
}

py::array_t<float> ffa2(py::array_t<float> arr_input) {
    assert_c_contiguous(arr_input);
    auto input = arr_input.unchecked<2>();
    const size_t rows = input.shape(0);
    const size_t cols = input.shape(1);

    std::unique_ptr<float[]> temp(new float[rows * cols]);
    auto output = new_cstyle_array<float>({rows, cols});

    riptide::transform(
        input.data(0, 0), rows, cols, temp.get(), output.mutable_data(0, 0)
    );
    return output;
}

py::array_t<float16> ffa2_float16(py::array_t<float16> arr_input) {
    assert_c_contiguous(arr_input);
    auto input = arr_input.unchecked<2>();
    const size_t rows = input.shape(0);
    const size_t cols = input.shape(1);

    std::unique_ptr<float16[]> temp(new float16[rows * cols]);
    auto output = new_cstyle_array<float16>({rows, cols});

    riptide::transform(
        input.data(0, 0), rows, cols, temp.get(), output.mutable_data(0, 0)
    );
    return output;
}

template <typename T>
py::array_t<float> snr2_typed(
    py::array_t<T> arr_x,
    py::array_t<size_t> arr_widths,
    double noisevar,
    double noisecov1
) {
    assert_c_contiguous(arr_x);
    assert_c_contiguous(arr_widths);
    auto x = arr_x.template unchecked<2>();
    const size_t rows = x.shape(0);
    const size_t cols = x.shape(1);

    auto widths = arr_widths.unchecked<1>();
    const size_t num_widths = widths.size();

    riptide::check_noise_moments(noisevar, noisecov1);
    riptide::check_trial_widths(widths.data(0), num_widths, cols);

    auto arr_output = new_cstyle_array<float>({rows, num_widths});

    riptide::snr2(
        x.data(0, 0),
        rows,
        cols,
        widths.data(0),
        num_widths,
        noisevar,
        noisecov1,
        arr_output.mutable_data(0, 0)
    );
    return arr_output;
}

py::array_t<float> snr2(
    py::array_t<float> arr_x,
    py::array_t<size_t> arr_widths,
    double noisevar,
    double noisecov1
) {
    return snr2_typed(arr_x, arr_widths, noisevar, noisecov1);
}

py::array_t<float> snr2_float16(
    py::array_t<float16> arr_x,
    py::array_t<size_t> arr_widths,
    double noisevar,
    double noisecov1
) {
    return snr2_typed(arr_x, arr_widths, noisevar, noisecov1);
}

py::array_t<float> downsample(py::array_t<float> arr_x, double f) {
    assert_c_contiguous(arr_x);
    auto x = arr_x.unchecked<1>();
    const size_t size = x.size();

    riptide::check_downsampling_factor(size, f);

    // Allocate output array
    const size_t outsize = riptide::downsampled_size(size, f);
    auto output = new_cstyle_array<float>({outsize});

    riptide::scale_and_downsample<float>(
        x.data(0), size, 1.0, f, output.mutable_data(0)
    );
    return output;
}

py::array_t<float16> scale_and_downsample_float16(
    py::array_t<float16> arr_input, double scale, double factor
) {
    assert_c_contiguous(arr_input);
    auto input = arr_input.unchecked<1>();
    const size_t size = input.size();

    riptide::check_downsampling_factor(size, factor);

    const size_t outsize = riptide::downsampled_size(size, factor);
    auto output = new_cstyle_array<float16>({outsize});

    riptide::scale_and_downsample_float16(
        input.data(0), size, scale, factor, output.mutable_data(0)
    );
    return output;
}

template <typename T>
std::tuple<py::array_t<double>, py::array_t<uint32_t>, py::array_t<float>>
periodogram_impl(
    py::array_t<float> arr_data,
    double tsamp,
    py::array_t<size_t> arr_widths,
    double period_min,
    double period_max,
    size_t bins_min,
    size_t bins_max,
    size_t num_threads,
    double input_offset,
    double input_noise_variance
) {
    assert_c_contiguous(arr_data);
    assert_c_contiguous(arr_widths);
    auto data = arr_data.unchecked<1>();
    size_t size = data.size();
    auto widths = arr_widths.unchecked<1>();
    size_t num_widths = widths.size();
    std::vector<size_t> trial_widths(num_widths);
    for (size_t i = 0; i < num_widths; ++i)
        trial_widths[i] = widths(i);
    const riptide::PeriodogramInput<T> periodogram_input(
        data.data(0),
        size,
        input_offset,
        input_noise_variance,
        std::move(trial_widths)
    );

    const riptide::PeriodogramPlan plan(riptide::PeriodogramConfig{
        size, tsamp, period_min, period_max, bins_min, bins_max, num_widths});
    const size_t length = plan.total_periods();

    auto periods = new_cstyle_array<double>({length});
    auto foldbins = new_cstyle_array<uint32_t>({length});
    auto snrs = new_cstyle_array<float>({length, num_widths});

    riptide::PeriodogramOutputView output{
        periods.mutable_data(0),
        foldbins.mutable_data(0),
        snrs.mutable_data(0)};
    {
        py::gil_scoped_release release;
        riptide::compute_periodogram(plan, periodogram_input, output, num_threads);
    }

    return std::make_tuple(periods, foldbins, snrs);
}

std::tuple<py::array_t<double>, py::array_t<uint32_t>, py::array_t<float>> periodogram(
    py::array_t<float> arr_data,
    double tsamp,
    py::array_t<size_t> arr_widths,
    double period_min,
    double period_max,
    size_t bins_min,
    size_t bins_max,
    size_t num_threads,
    double input_offset,
    double input_noise_variance,
    bool half_precision
) {
    if (half_precision) {
        return periodogram_impl<float16>(
            arr_data,
            tsamp,
            arr_widths,
            period_min,
            period_max,
            bins_min,
            bins_max,
            num_threads,
            input_offset,
            input_noise_variance
        );
    }

    return periodogram_impl<float>(
        arr_data,
        tsamp,
        arr_widths,
        period_min,
        period_max,
        bins_min,
        bins_max,
        num_threads,
        input_offset,
        input_noise_variance
    );
}

py::array_t<float> running_median(py::array_t<float> arr_x, size_t width) {
    assert_c_contiguous(arr_x);
    auto x = arr_x.unchecked<1>();
    const size_t size = x.size();

    auto output = new_cstyle_array<float>({size});

    riptide::running_median(x.data(0), size, width, output.mutable_data(0));
    return output;
}

py::array_t<float16> normalise_and_float16_convert(
    py::array_t<float> arr_input, double input_offset, double input_noise_variance
) {
    assert_c_contiguous(arr_input);
    auto input = arr_input.unchecked<1>();
    const size_t size = input.size();

    auto output = new_cstyle_array<float16>({size});
    riptide::normalise_and_float16_convert(
        input.data(0), size, input_offset, input_noise_variance, output.mutable_data(0)
    );
    return output;
}

PYBIND11_MODULE(libcpp, m) {
    m.attr("FLOAT16_TARGET_NOISE_STDDEV") = FLOAT16_TARGET_NOISE_STDDEV;

    m.def(
        "ffa2",
        &ffa2,
        py::arg("data"),
        "Compute the Fast Folding Algorithm transform.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_rows, n_bins)\n"
        "    Two-dimensional input array. Data must be C-contiguous.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "transform : ndarray, shape (n_rows, n_bins), dtype float32\n"
        "    FFA transform of the input array."
    );

    m.def(
        "ffa2_float16",
        &ffa2_float16,
        py::arg("data").noconvert(), // Prevent implicit casting to float16
        "Compute the Fast Folding Algorithm transform in float16 precision.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_rows, n_bins), dtype float16\n"
        "    Two-dimensional input array. Data must be C-contiguous.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "transform : ndarray, shape (n_rows, n_bins), dtype float16\n"
        "    FFA transform of the input array."
    );

    m.def(
        "snr2",
        &snr2,
        py::arg("data"),
        py::arg("widths"),
        py::arg("noisevar") = 1.0,
        py::arg("noisecov1") = 0.0,
        "Compute S/N values for multiple pulse profiles and trial widths.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray\n"
        "    Two-dimensional input profiles with shape "
        "(num_profiles, num_bins), one profile per row.\n"
        "widths : ndarray\n"
        "    Trial widths, each greater than 0 and less than ``num_bins``.\n"
        "noisevar : float\n"
        "    Variance of each folded-profile bin.\n"
        "noisecov1 : float\n"
        "    Circular covariance between adjacent folded-profile bins.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "snr : ndarray\n"
        "    S/N values with shape (num_profiles, num_widths)."
    );

    m.def(
        "snr2_float16",
        &snr2_float16,
        py::arg("data").noconvert(),
        py::arg("widths"),
        py::arg("noisevar") = 1.0,
        py::arg("noisecov1") = 0.0,
        "Compute S/N values for float16 pulse profiles and trial widths.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, dtype float16\n"
        "    Two-dimensional C-contiguous input profiles, one profile per row.\n"
        "widths : ndarray\n"
        "    Trial widths, each greater than 0 and less than the number of bins.\n"
        "noisevar : float\n"
        "    Variance of each folded-profile bin.\n"
        "noisecov1 : float\n"
        "    Circular covariance between adjacent folded-profile bins.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "snr : ndarray, dtype float32\n"
        "    S/N values with shape (num_profiles, num_widths)."
    );

    m.def(
        "downsample",
        &downsample,
        py::arg("data"),
        py::arg("factor"),
        "Downsample a time series by a real-valued factor.\n"
        "\n"
        "Each output value is the weighted sum of the input samples covered by "
        "one output interval.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_samples,)\n"
        "    One-dimensional input time series. Data must be C-contiguous.\n"
        "factor : float\n"
        "    Downsampling factor. Must satisfy ``1 <= factor <= data.size``.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "out : ndarray, shape (floor(n_samples / factor),), dtype float32\n"
        "    Downsampled time series."
    );

    m.def(
        "scale_and_downsample_float16",
        &scale_and_downsample_float16,
        py::arg("data").noconvert(),
        py::arg("scale"),
        py::arg("factor"),
        "Scale and downsample a float16 time series by a real-valued factor.\n"
        "\n"
        "Each output value is the weighted sum of the input samples covered "
        "by one output interval, multiplied by ``scale``.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_samples,), dtype float16\n"
        "    One-dimensional input time series. Data must be C-contiguous.\n"
        "scale : float\n"
        "    Scaling factor applied to each output value.\n"
        "factor : float\n"
        "    Downsampling factor. Must satisfy ``1 <= factor <= data.size``.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "out : ndarray, shape (floor(n_samples / factor),), dtype float16\n"
        "    Scaled and downsampled time series.\n"
        "\n"
        "Raises\n"
        "------\n"
        "ValueError\n"
        "    If the downsampling factor is invalid or the input is not "
        "C-contiguous."
    );

    m.def(
        "downsampled_noise_moments",
        &riptide::downsampled_noise_moments,
        py::arg("num_samples"),
        py::arg("factor"),
        "Estimate per-output-sample background noise moments.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "num_samples : int\n"
        "    Number of samples in the input time series; must be positive.\n"
        "factor : float\n"
        "    Downsampling factor, from 1 through ``num_samples``, inclusive.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "noisevar, noisecov1 : float\n"
        "    Per-output-sample variance and circular lag-1 covariance in units "
        "of input variance, returned as a tuple."
    );

    m.def(
        "downsampled_noise_moments_exact",
        &riptide::downsampled_noise_moments_exact,
        py::arg("num_samples"),
        py::arg("factor"),
        "Calculate exact per-output-sample background noise moments.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "num_samples : int\n"
        "    Number of samples in the input time series; must be positive.\n"
        "factor : float\n"
        "    Downsampling factor, from 1 through ``num_samples``, inclusive.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "noisevar, noisecov1 : float\n"
        "    Per-output-sample variance and circular lag-1 covariance in units "
        "of input variance, returned as a tuple."
    );

    m.def(
        "periodogram",
        &periodogram,
        py::arg("data"),
        py::arg("tsamp"),
        py::arg("widths"),
        py::arg("period_min"),
        py::arg("period_max"),
        py::arg("bins_min"),
        py::arg("bins_max"),
        py::arg("num_threads") = 1,
        py::arg("input_offset") = 0.0,
        py::arg("input_noise_variance") = 1.0,
        py::arg("half_precision") = false,
        "Compute an FFA periodogram for a time series.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_samples,)\n"
        "    One-dimensional input time series. Data must be C-contiguous.\n"
        "tsamp : float\n"
        "    Sampling interval in seconds; must be positive.\n"
        "widths : ndarray, shape (n_widths,)\n"
        "    Integer trial boxcar widths in phase bins. Each width must be "
        "positive and smaller than ``bins_min``.\n"
        "period_min : float\n"
        "    Minimum trial period in seconds. Must be positive and at least "
        "``tsamp * bins_min``.\n"
        "period_max : float\n"
        "    Maximum trial period in seconds. Must be greater than "
        "``period_min``.\n"
        "bins_min : int\n"
        "    Minimum number of phase bins; must be greater than 1.\n"
        "bins_max : int\n"
        "    Maximum number of phase bins; must be greater than or equal to "
        "``bins_min``.\n"
        "num_threads : int, optional\n"
        "    Maximum number of workers used for downsampling octaves. Must be "
        "positive. The default is 1.\n"
        "input_offset : float, optional\n"
        "    Constant numerical centering offset, in practice it should be the "
        "global mean of the input array. Internally subtracted before downsampling "
        "and FFA transforms. Use the default 0.0 when the input is already centered. "
        "This value is not checked for finiteness.\n"
        "input_noise_variance : float, optional\n"
        "    Residual background noise variance of the input. Scales the S/N noise "
        "model only; it does not rescale input data. The default is 1.0, "
        "appropriate for callers that already normalized their data. It must "
        "compare greater than zero; finiteness is not checked.\n"
        "half_precision : bool, optional\n"
        "    Use float16 for downsampling and FFA transform buffers. Input data "
        "must still be float32. The default is False, which computes in float32.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "periods : ndarray, shape (n_periods,), dtype float64\n"
        "    Trial periods in seconds.\n"
        "foldbins : ndarray, shape (n_periods,), dtype uint32\n"
        "    Number of phase bins associated with each trial period.\n"
        "snrs : ndarray, shape (n_periods, n_widths), dtype float32\n"
        "    Signal-to-noise values for each trial period and width.\n"
        "\n"
        "Raises\n"
        "------\n"
        "ValueError\n"
        "    If a search parameter is invalid or an input array is not "
        "C-contiguous, or if ``input_noise_variance > 0`` is false."
    );

    m.def(
        "running_median",
        &running_median,
        py::arg("data"),
        py::arg("width"),
        "Compute the centered running median of a one-dimensional array.\n"
        "\n"
        "The input is extended at both ends by repeating its edge values.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_samples,)\n"
        "    One-dimensional input array. Data must be C-contiguous.\n"
        "width : int\n"
        "    Median window width. Must be odd and smaller than the input "
        "length.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "median : ndarray, shape (n_samples,), dtype float32\n"
        "    Running median of the input data.\n"
        "\n"
        "Raises\n"
        "------\n"
        "ValueError\n"
        "    If ``width`` is even, ``width`` is not smaller than the input "
        "length, or the input is not C-contiguous."
    );

    m.def(
        "normalise_and_float16_convert",
        &normalise_and_float16_convert,
        py::arg("data"),
        py::arg("input_offset"),
        py::arg("input_noise_variance"),
        "Normalises the input array by subtracting the input offset and then "
        "scaling it by a factor such that the resulting noise has the target "
        "standard deviation defined by FLOAT16_TARGET_NOISE_STDDEV.\n"
        "\n"
        "Parameters\n"
        "----------\n"
        "data : ndarray, shape (n_samples,)\n"
        "    Float32 input array. Data must be C-contiguous.\n"
        "input_offset : float\n"
        "    Offset to subtract from each input value.\n"
        "input_noise_variance : float\n"
        "    Positive input noise variance. The output noise standard "
        "deviation is scaled to ``FLOAT16_TARGET_NOISE_STDDEV``.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "out : ndarray, shape (n_samples,), dtype float16\n"
        "    Centred and scaled values, clipped to the finite float16 range.\n"
        "\n"
        "Raises\n"
        "------\n"
        "ValueError\n"
        "    If the input array is not C-contiguous or the variance is not "
        "positive."
    );

} // PYBIND11_MODULE
