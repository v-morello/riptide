"""Tests of libcpp input normalisation."""

import numpy as np
import pytest
from riptide.libcpp import (
    FLOAT16_TARGET_NOISE_STDDEV,
    normalise_and_float16_convert,
)


def test_normalise_and_float16_convert():
    """Input is offset, scaled, clipped and converted to float16."""
    data = np.asarray([-1e30, -2, 0, 1, 2, 1e30])
    # Repeated to cover both the SIMD loop (8 elements) and the scalar tail
    data = np.tile(data, 3)
    FLOAT16_MAX = np.finfo(np.float16).max

    result = normalise_and_float16_convert(data, 1.0, 4.0)
    expected = np.clip(
        (data - 1) * (FLOAT16_TARGET_NOISE_STDDEV / 2), -FLOAT16_MAX, FLOAT16_MAX
    )

    assert result.dtype == np.float16
    np.testing.assert_array_equal(result, expected.astype(np.float16))


def test_normalise_and_float16_convert_raises_value_error_for_noncontiguous_input():
    """Reject input arrays that are not C-contiguous."""
    data = np.arange(10, dtype=np.float32)[::2]

    with pytest.raises(ValueError, match="must be contiguous"):
        normalise_and_float16_convert(data, 0.0, 1.0)


@pytest.mark.parametrize("input_noise_variance", [0.0, -1.0])
def test_normalise_and_float16_convert_raises_value_error_for_nonpositive_variance(
    input_noise_variance: float,
):
    """Reject variances that are not positive."""
    data = np.zeros(2, dtype=np.float32)

    with pytest.raises(ValueError, match="Input noise variance must be positive"):
        normalise_and_float16_convert(data, 0.0, input_noise_variance)
