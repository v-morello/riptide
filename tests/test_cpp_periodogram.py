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


@pytest.fixture
def reference_data() -> ReferenceData:
    """Return the reference data for the periodogram test."""
    path = Path(__file__).parent / "data" / "periodogram_reference.npz"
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
def test_periodogram_computation_against_reference_data(
    reference_data: ReferenceData, num_threads: int
):
    """Test the periodogram function against reference data."""
    periods, foldbins, snrs = periodogram(
        reference_data.time_series,
        DATA_TSAMP_SECONDS,
        WIDTHS,
        PERIOD_MIN_SECONDS,
        PERIOD_MAX_SECONDS,
        BINS_MIN,
        BINS_MAX,
        num_threads=num_threads,
    )
    ref_periods, ref_foldbins, ref_snrs = (
        reference_data.periods,
        reference_data.foldbins,
        reference_data.snrs,
    )
    assert np.array_equal(foldbins, ref_foldbins), "Foldbins do not match reference"

    # Periods are double precision and the tolerance should be very tight
    assert np.allclose(
        periods, ref_periods, rtol=1e-9, atol=1e-9
    ), "Periods do not match reference"

    # SNRs are single precision and exact values matter much less
    assert np.allclose(
        snrs, ref_snrs, rtol=1e-3, atol=1e-3
    ), "SNRs do not match reference"


def test_libcpp_periodogram_raises_value_error_when_num_threads_is_zero():
    """Reject a zero worker count with ValueError."""
    data = np.ones(256, dtype=np.float32)
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(ValueError, match="num_threads must be > 0"):
        periodogram(data, 0.001, widths, 0.032, 0.064, 32, 40, num_threads=0)
