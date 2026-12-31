"""Tests of libcpp float16 scaling and downsampling."""

import numpy as np
from riptide.libcpp import scale_and_downsample_float16


def test_scale_and_downsample_float16_returns_scaled_weighted_samples():
    """Scale and integrate the fractional input intervals into float16 output."""
    data = np.asarray([1, 2, 3, 4, 5, 6], dtype=np.float16)

    result = scale_and_downsample_float16(data, 0.5, 1.5)
    expected = np.asarray([1, 2, 3.25, 4.25], dtype=np.float16)

    assert result.dtype == np.float16
    np.testing.assert_array_equal(result, expected)


def test_scale_and_downsample_float16_scales_without_downsampling():
    """With a factor of one, scale each input sample and preserve float16."""
    data = np.arange(-2, 8, dtype=np.float16)

    result = scale_and_downsample_float16(data, 0.5, 1.0)
    expected = np.asarray([-1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5], dtype=np.float16)

    assert result.dtype == np.float16
    np.testing.assert_array_equal(result, expected)
