"""Tests of libcpp periodogram function."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest
from numpy.typing import NDArray
from riptide.libcpp import periodogram


@dataclass
class ReferenceData:
    """Reference data for the periodogram test."""

    time_series: NDArray
    periods: NDArray
    foldbins: NDArray
    snrs: NDArray


# NOTE: the time series is 200 seconds long.
DATA_TSAMP_SECONDS = 4.0e-3
WIDTHS = [1, 2, 3, 5, 8, 13, 21]
PERIOD_MIN_SECONDS = 1.0
PERIOD_MAX_SECONDS = 120.0
BINS_MIN = 62
BINS_MAX = 66
NUM_THREADS_TRIALS = [1, 3]


def _run_periodogram(time_series: NDArray, **kwargs):
    return periodogram(
        time_series,
        DATA_TSAMP_SECONDS,
        WIDTHS,
        PERIOD_MIN_SECONDS,
        PERIOD_MAX_SECONDS,
        BINS_MIN,
        BINS_MAX,
        **kwargs,
    )


def _assert_output_matches_reference(
    periods: NDArray,
    foldbins: NDArray,
    snrs: NDArray,
    reference_data: ReferenceData,
    half_precision: bool = False,
):
    ref_periods, ref_foldbins, ref_snrs = (
        reference_data.periods,
        reference_data.foldbins,
        reference_data.snrs,
    )
    assert np.array_equal(foldbins, ref_foldbins), "Foldbins do not match reference"
    assert periods.dtype == np.float64
    assert foldbins.dtype == np.uint32
    assert snrs.dtype == np.float32

    # Periods are double precision and the tolerance should be very tight
    assert np.allclose(periods, ref_periods, rtol=1e-9, atol=1e-9), (
        "Periods do not match reference"
    )

    snr_atol = 0.03 if half_precision else 1e-3
    assert np.allclose(snrs, ref_snrs, rtol=1e-3, atol=snr_atol), (
        "SNRs do not match reference"
    )


@pytest.fixture
def reference_data() -> ReferenceData:
    """Return the reference data for the periodogram test."""
    path = Path(__file__).parents[1] / "data" / "periodogram_reference.npz"
    with np.load(path, allow_pickle=False) as data:
        return ReferenceData(
            time_series=data["time_series"],
            periods=data["periods"],
            foldbins=data["foldbins"],
            snrs=data["snrs"],
        )


@pytest.mark.parametrize(
    "num_threads", NUM_THREADS_TRIALS, ids=[f"threads={n}" for n in NUM_THREADS_TRIALS]
)
def test_libcpp_periodogram_matches_reference_at_default_float32_precision(
    reference_data: ReferenceData, num_threads: int
):
    """Use float32 by default and match the original periodogram reference."""
    periods, foldbins, snrs = _run_periodogram(
        reference_data.time_series, num_threads=num_threads
    )
    _assert_output_matches_reference(periods, foldbins, snrs, reference_data)


@pytest.mark.parametrize(
    "num_threads", NUM_THREADS_TRIALS, ids=[f"threads={n}" for n in NUM_THREADS_TRIALS]
)
def test_libcpp_periodogram_matches_reference_when_half_precision_is_enabled(
    reference_data: ReferenceData, num_threads: int
):
    """Retain the float16 calculation when explicitly requested."""
    periods, foldbins, snrs = _run_periodogram(
        reference_data.time_series,
        num_threads=num_threads,
        half_precision=True,
    )
    _assert_output_matches_reference(
        periods, foldbins, snrs, reference_data, half_precision=True
    )


@pytest.mark.parametrize("half_precision", [False, True], ids=["float32", "float16"])
def test_libcpp_periodogram_accounts_for_input_offset_and_variance(
    reference_data: ReferenceData, half_precision: bool
):
    """Preserve reference S/N after applying an offset and input noise variance."""
    data = reference_data.time_series
    input_offset = 123.4
    input_noise_variance = 0.0567

    modified_data = data * np.sqrt(input_noise_variance) + input_offset

    periods, foldbins, snrs = _run_periodogram(
        modified_data,
        input_offset=input_offset,
        input_noise_variance=input_noise_variance,
        half_precision=half_precision,
    )
    _assert_output_matches_reference(
        periods,
        foldbins,
        snrs,
        reference_data,
        half_precision=half_precision,
    )


@pytest.mark.parametrize("half_precision", [False, True], ids=["float32", "float16"])
def test_libcpp_periodogram_raises_value_error_when_num_threads_is_zero(
    reference_data: ReferenceData, half_precision: bool
):
    """Reject a zero worker count with ValueError."""
    with pytest.raises(ValueError, match="num_threads must be > 0"):
        _run_periodogram(
            reference_data.time_series,
            num_threads=0,
            half_precision=half_precision,
        )


@pytest.mark.parametrize("half_precision", [False, True], ids=["float32", "float16"])
@pytest.mark.parametrize("input_noise_variance", [0.0, -1.0])
def test_libcpp_periodogram_raises_value_error_when_input_noise_variance_is_invalid(
    reference_data: ReferenceData,
    input_noise_variance: float,
    half_precision: bool,
):
    """Reject non-positive input noise variances."""
    with pytest.raises(ValueError, match="input_noise_variance must be > 0"):
        _run_periodogram(
            reference_data.time_series,
            input_noise_variance=input_noise_variance,
            half_precision=half_precision,
        )
