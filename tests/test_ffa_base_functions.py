# Test the following:
# ffa1(), ffa2()
# ffafreq(), ffaprd()
import numpy as np
from pytest import raises
from riptide.libcpp import RIPTIDE_FLOAT16_MAX, ffa2_float16

from riptide import ffa1, ffa2, ffafreq, ffaprd

# Manually calculated 8x8 test case
# This is expected to be invariant under phase rotation
# and invariant when appending columns made of zeros
FFA_IN_88 = np.array(
    [
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 0, 0, 1],
    ]
).astype(np.float32)

FFA_OUT_88 = np.array(
    [
        [0, 0, 0, 0, 0, 0, 0, 8],
        [0, 0, 0, 0, 0, 0, 4, 4],
        [0, 0, 0, 0, 0, 2, 4, 2],
        [0, 0, 0, 0, 2, 2, 2, 2],
        [0, 0, 0, 1, 2, 2, 2, 1],
        [0, 0, 1, 2, 1, 1, 2, 1],
        [0, 1, 1, 1, 2, 1, 1, 1],
        [1, 1, 1, 1, 1, 1, 1, 1],
    ]
).astype(np.float32)


def test_transforms():
    """Test the one- and two-dimensional FFA transforms."""
    for shift in range(8):
        X = np.roll(FFA_IN_88, shift, axis=1)
        m, p = X.shape
        truth = np.roll(FFA_OUT_88, shift, axis=1)
        Y = ffa2(X)
        Z = ffa1(X.ravel(), p)
        assert np.allclose(Y, truth)
        assert np.allclose(Z, truth)

    for extra_cols in range(8):
        X = np.hstack([FFA_IN_88, np.zeros(shape=(8, extra_cols))])
        m, p = X.shape
        truth = np.hstack([FFA_OUT_88, np.zeros(shape=(8, extra_cols))])
        Y = ffa2(X)
        Z = ffa1(X.ravel(), p)
        assert np.allclose(Y, truth)
        assert np.allclose(Z, truth)

    # Test ffa2() errors
    with raises(ValueError):
        X = np.zeros(4)  # 1D array
        ffa2(X)

    # Test ffa1() errors
    # Input not 1D
    with raises(ValueError):
        X = np.zeros((4, 4))  # 2D array
        ffa1(X, 4)

    X = np.zeros(10)

    with raises(ValueError):
        ffa1(X, X.size + 1)  # p too large

    with raises(ValueError):
        ffa1(X, 4.0)  # p not int


def test_ffa2_float16_saturates_large_multilevel_transform_results():
    """Float16 FFA saturates large sums across multiple transform levels."""
    data = (FFA_IN_88 * 8192).astype(np.float16)
    expected = np.clip(
        FFA_OUT_88 * 8192, -RIPTIDE_FLOAT16_MAX, RIPTIDE_FLOAT16_MAX
    ).astype(np.float16)

    result = ffa2_float16(data)

    assert result.dtype == np.float16
    np.testing.assert_array_equal(result, expected)


def test_ffa2_float16_matches_float32_across_transform_depths():
    """Compare half-precision transforms with float32 on identical input values."""
    rng = np.random.default_rng(20261230)

    for rows in (8, 16, 32, 64, 128):
        input_f16 = rng.standard_normal((rows, 17)).astype(np.float16)
        expected = ffa2(input_f16.astype(np.float32))
        result = ffa2_float16(input_f16)

        assert result.dtype == np.float16
        assert np.max(np.abs(expected)) < RIPTIDE_FLOAT16_MAX / 100
        np.testing.assert_allclose(
            result.astype(np.float32), expected, rtol=5e-3, atol=2.5e-2
        )


def test_ffafreq():
    """Test FFA trial frequency and period calculations."""
    # NOTE: ffaprd() simply does 1.0 / ffafreq(), so we only need to properly
    # cover all ffafreq() corner cases

    # See the paper for the formula: https://arxiv.org/abs/2004.03701
    m = 42
    p = 127
    N = m * p
    dt = np.pi / 1000.0  # pi milliseconds sampling time, why not

    s = np.arange(m, dtype=float)
    true_periods = p**2 / (p - s / (m - 1.0)) * dt
    true_freqs = 1.0 / true_periods

    freqs = ffafreq(N, p, dt=dt)
    periods = ffaprd(N, p, dt=dt)
    assert np.allclose(freqs, true_freqs)
    assert np.allclose(periods, true_periods)

    # Special case where the FFA input data has only one signal period (m = 1)
    assert ffafreq(p, p, dt=dt)[0] == 1.0 / (p * dt)

    with raises(ValueError):
        ffafreq(0, p, dt=dt)  # N <= 0

    with raises(ValueError):
        ffafreq(np.pi, p, dt=dt)  # N != int

    with raises(ValueError):
        ffafreq(N, 1, dt=dt)  # p <= 1

    with raises(ValueError):
        ffafreq(N, np.pi, dt=dt)  # p != int

    with raises(ValueError):
        ffafreq(N, N + 1, dt=dt)  # p > n

    with raises(ValueError):
        ffafreq(N, p, dt=0)  # dt <= 0
