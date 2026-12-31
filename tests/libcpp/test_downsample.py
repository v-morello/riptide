"""Tests of libcpp float32 downsampling."""

import numpy as np
from riptide.libcpp import downsample


def test_libcpp_downsample_returns_weighted_samples_for_fractional_factor():
    """Integrate partial edge samples when the downsampling factor is fractional."""
    data = np.arange(1, 7, dtype=np.float32)

    result = downsample(data, 1.5)

    assert result.dtype == np.float32
    np.testing.assert_array_equal(
        result, np.asarray([2, 4, 6.5, 8.5], dtype=np.float32)
    )


def test_libcpp_downsample_preserves_samples_when_factor_is_one():
    """Return each input sample unchanged when no downsampling is needed."""
    data = np.arange(-3, 5, dtype=np.float32)

    result = downsample(data, 1.0)

    assert result.dtype == np.float32
    np.testing.assert_array_equal(result, data)
