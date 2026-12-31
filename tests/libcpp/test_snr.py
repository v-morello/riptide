"""Tests of libcpp S/N calculation."""

import numpy as np
import pytest
from riptide.libcpp import snr2, snr2_float16

SNR_BINDINGS = [
    pytest.param(snr2, np.float32, id="float32"),
    pytest.param(snr2_float16, np.float16, id="float16"),
]


def test_snr2_float16_matches_float32_for_eight_row_shape_and_tail():
    """Preserve float32 results across the eight-row batch boundary and tail."""
    rng = np.random.default_rng(42)
    data = rng.normal(size=(11, 13)).astype(np.float16)
    widths = np.asarray([1, 2, 4, 7, 9, 12], dtype=np.uintp)

    result = snr2_float16(data, widths, noisevar=1.3, noisecov1=0.1)
    expected = snr2(data.astype(np.float32), widths, noisevar=1.3, noisecov1=0.1)

    assert result.dtype == np.float32
    assert result.shape == (11, len(widths))
    np.testing.assert_array_equal(result, expected)


def test_snr2_float16_matches_float32_when_columns_are_below_avx_tile_width():
    """Use the portable path and preserve results for profiles narrower than 8 bins."""
    rng = np.random.default_rng(43)
    data = rng.normal(size=(5, 7)).astype(np.float16)
    widths = np.asarray([1, 3, 6], dtype=np.uintp)

    result = snr2_float16(data, widths)
    expected = snr2(data.astype(np.float32), widths)

    np.testing.assert_array_equal(result, expected)


def test_snr2_float16_raises_type_error_for_float32_input():
    """Require the binding input to already have float16 dtype."""
    data = np.zeros((2, 8), dtype=np.float32)
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(TypeError):
        snr2_float16(data, widths)


@pytest.mark.parametrize(("snr_function", "dtype"), SNR_BINDINGS)
def test_snr_bindings_raise_value_error_for_noncontiguous_input(snr_function, dtype):
    """Reject non-contiguous arrays in both S/N bindings."""
    data = np.zeros((4, 6), dtype=dtype)[:, ::2]
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(ValueError, match="must be contiguous"):
        snr_function(data, widths)


@pytest.mark.parametrize(("snr_function", "dtype"), SNR_BINDINGS)
def test_snr_bindings_raise_value_error_for_zero_width(snr_function, dtype):
    """Reject trial widths that are not strictly positive."""
    data = np.zeros((2, 8), dtype=dtype)
    widths = np.asarray([0], dtype=np.uintp)

    with pytest.raises(ValueError, match="trial widths"):
        snr_function(data, widths)


@pytest.mark.parametrize(("snr_function", "dtype"), SNR_BINDINGS)
def test_snr_bindings_raise_value_error_for_empty_widths(snr_function, dtype):
    """Reject an empty array of trial widths."""
    data = np.zeros((2, 8), dtype=dtype)
    widths = np.asarray([], dtype=np.uintp)

    with pytest.raises(ValueError, match="at least one trial width"):
        snr_function(data, widths)


@pytest.mark.parametrize(("snr_function", "dtype"), SNR_BINDINGS)
def test_snr_bindings_raise_value_error_for_nonpositive_noisevar(snr_function, dtype):
    """Reject nonpositive noise variance."""
    data = np.zeros((2, 8), dtype=dtype)
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(ValueError, match="noisevar must be > 0"):
        snr_function(data, widths, noisevar=0.0)


@pytest.mark.parametrize(("snr_function", "dtype"), SNR_BINDINGS)
def test_snr_bindings_raise_value_error_for_negative_noisecov1(snr_function, dtype):
    """Reject negative lag-1 covariance."""
    data = np.zeros((2, 8), dtype=dtype)
    widths = np.asarray([1], dtype=np.uintp)

    with pytest.raises(ValueError, match="noisecov1 must be >= 0"):
        snr_function(data, widths, noisecov1=-1.0)
