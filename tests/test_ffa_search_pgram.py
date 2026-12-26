# Test ffa_search() and Periodogram class
import tempfile

import matplotlib.pyplot as plt
import numpy as np
import pytest

from riptide import TimeSeries, ffa_search, libcpp, load_json, save_json


def test_libcpp_periodogram_outputs_match_for_serial_and_parallel_octaves():
    """Return identical periodogram arrays with one or multiple workers."""
    rng = np.random.default_rng(42)
    data = rng.standard_normal(8192, dtype=np.float32)
    data -= data.mean(dtype=np.float64)
    data /= data.std(dtype=np.float64)
    widths = np.asarray([1, 2, 4, 8], dtype=np.uintp)
    args = (data, 0.001, widths, 0.032, 0.8, 32, 40)

    serial = libcpp.periodogram(*args, num_threads=1)
    parallel = libcpp.periodogram(*args, num_threads=4)

    for serial_output, parallel_output in zip(serial, parallel, strict=True):
        np.testing.assert_array_equal(serial_output, parallel_output)


def test_libcpp_periodogram_snrs_match_materialized_transform_across_row_counts():
    """Match materialized-transform S/N values for one-, two-, and many-row FFA."""
    rng = np.random.default_rng(7)
    data = rng.standard_normal(64, dtype=np.float32)
    widths = np.asarray([1, 2, 4, 7], dtype=np.uintp)
    tsamp = 0.001
    bins_min, bins_max = 8, 64
    period_min = bins_min * tsamp
    period_max = (bins_max + 1) * tsamp

    _, _, actual_snrs = libcpp.periodogram(
        data,
        tsamp,
        widths,
        period_min,
        period_max,
        bins_min,
        bins_max,
    )

    noisevar, noisecov1 = libcpp.downsampled_noise_moments(data.size, 1.0)
    expected_snrs = []
    for bins in range(bins_min, bins_max + 1):
        rows = data.size // bins
        profiles = libcpp.ffa2(data[: rows * bins].reshape(rows, bins))
        period_ceil = min(period_max / tsamp, bins + 1.0)
        if rows == 1:
            rows_eval = int(bins < period_ceil)
        else:
            rows_eval = min(
                rows,
                max(
                    0,
                    int(np.ceil(bins * (rows - 1) * (1.0 - bins / period_ceil))),
                ),
            )
        expected_snrs.append(
            libcpp.snr2(
                profiles[:rows_eval],
                widths,
                rows * noisevar,
                rows * noisecov1,
            )
        )

    np.testing.assert_array_equal(actual_snrs, np.concatenate(expected_snrs))


def test_libcpp_periodogram_raises_value_error_when_num_threads_is_zero():
    """Reject a zero worker count with ValueError."""
    data = np.ones(4096, dtype=np.float32)
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(ValueError, match="num_threads must be > 0"):
        libcpp.periodogram(data, 0.001, widths, 0.032, 0.064, 32, 40, num_threads=0)


def test_ffa_search():
    """Test FFA searching and periodogram serialization and plotting."""
    # NOTE: we chose a length long enough so that running the
    # 'periodogram pruning' function was actually necessary
    # (and thus the function gets properly covered by the tests)
    length = 200.0
    tsamp = 0.001
    period = 1.0
    amplitude = 20.0
    ts = TimeSeries.generate(length, tsamp, period, amplitude=amplitude)

    bins_min = 240
    bins_max = 260
    period_min = 0.8 * period
    period_max = 1.2 * period
    tsdr, pgram = ffa_search(
        ts,
        period_min=period_min,
        period_max=period_max,
        bins_min=bins_min,
        bins_max=bins_max,
    )

    # check trial periods are increasing
    assert all(np.maximum.accumulate(pgram.periods) == pgram.periods)
    assert pgram.snrs.shape == (len(pgram.periods), len(pgram.widths))
    assert pgram.metadata == ts.metadata == tsdr.metadata
    assert pgram.tobs == length
    assert all(pgram.freqs == 1.0 / pgram.periods)

    # Test that running with deredden = False and already_normalised = True
    # returns a reference to the input TimeSeries (data left untouched)
    # This is how ffa_search() is called by the pipeline
    tsdr, pgram = ffa_search(
        ts,
        period_min=period_min,
        period_max=period_max,
        bins_min=bins_min,
        bins_max=bins_max,
        already_normalised=True,
        deredden=False,
    )
    assert id(tsdr) == id(ts)

    with tempfile.NamedTemporaryFile(suffix=".json") as f:
        save_json(f.name, pgram)
        f.flush()
        pgram_copy = load_json(f.name)
        assert np.allclose(pgram.snrs, pgram_copy.snrs)
        assert np.allclose(pgram.periods, pgram_copy.periods)
        assert np.allclose(pgram.widths, pgram_copy.widths)
        assert pgram.metadata == pgram_copy.metadata

    plt.switch_backend("Agg")
    fig = plt.figure(figsize=(20, 5), dpi=100)
    pgram.plot()
    with tempfile.NamedTemporaryFile(suffix=".png") as fobj:
        plt.savefig(fobj.name)
        plt.close(fig)

    # Same with iwidth = 0
    fig = plt.figure(figsize=(20, 5), dpi=100)
    pgram.plot(iwidth=0)
    with tempfile.NamedTemporaryFile(suffix=".png") as fobj:
        plt.savefig(fobj.name)
        plt.close(fig)


def test_ffa_search_no_downsampling():
    """
    Ensure searches work when no downsampling is needed.

    Having period_min = bins_min * tsamp used to raise an error in v0.2.1,
    where the code complained about a downsampling factor not being > 1.
    """
    length = 200.0
    tsamp = 1e-3
    period = 1.0
    amplitude = 20.0
    ts = TimeSeries.generate(length, tsamp, period, amplitude=amplitude)

    bins_min = 800
    bins_max = 1200
    period_min = bins_min * tsamp
    period_max = bins_max * tsamp
    ffa_search(
        ts,
        period_min=period_min,
        period_max=period_max,
        bins_min=bins_min,
        bins_max=bins_max,
    )
