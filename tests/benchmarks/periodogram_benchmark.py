"""Opt-in pytest-benchmark coverage for the C++ periodogram."""

import os
from dataclasses import dataclass

import numpy as np
import pytest
from numpy.typing import NDArray

from riptide import libcpp
from riptide.ffautils import generate_width_trials


@dataclass
class BenchConfig:
    """Configuration for periodogram benchmarks."""

    name: str
    sample_count: int
    tsamp_seconds: float
    period_min_seconds: float
    period_max_seconds: float
    bins_min: int
    bins_max: int


def make_num_threads_trials() -> list[int]:
    """Return the list of thread counts to benchmark."""

    def _available_num_threads() -> int:
        """Return the number of available threads."""
        if hasattr(os, "sched_getaffinity"):
            return len(os.sched_getaffinity(0))
        return os.cpu_count() or 1

    max_threads = _available_num_threads()
    half_max_threads = max(max_threads // 2, 1)

    # All powers of two up to half the maximum number of threads,
    # plus max_threads // 2 and max_threads itself if not already included.
    trials = set()
    power = 1
    while power <= half_max_threads:
        trials.add(power)
        power *= 2
    trials.add(half_max_threads)
    trials.add(max_threads)
    return sorted(trials)


BENCH_CONFIGS = [
    BenchConfig(
        name="P>=64ms 100 bins",
        sample_count=24_000_000,
        tsamp_seconds=128e-6,
        period_min_seconds=0.064,
        period_max_seconds=300.0,
        bins_min=98,
        bins_max=102,
    ),
    BenchConfig(
        name="P>=192ms 500 bins",
        sample_count=6_000_000,
        tsamp_seconds=128e-6,
        period_min_seconds=0.192,
        period_max_seconds=300.0,
        bins_min=490,
        bins_max=510,
    ),
    BenchConfig(
        name="P>=2s 2000 bins",
        sample_count=1_600_000,
        tsamp_seconds=500e-6,
        period_min_seconds=2.0,
        period_max_seconds=300.0,
        bins_min=1980,
        bins_max=2020,
    ),
]

NUM_THREADS_TRIALS = make_num_threads_trials()

COMBINATIONS = [
    pytest.param(
        bc,
        nt,
        half_precision,
        id=(
            f"{bc.name}, precision={'float16' if half_precision else 'float32'}, "
            f"threads={nt:3d}"
        ),
        marks=pytest.mark.benchmark(
            group=f"{bc.name}, {'float16' if half_precision else 'float32'}"
        ),
    )
    for bc in BENCH_CONFIGS
    for nt in NUM_THREADS_TRIALS
    for half_precision in (False, True)
]


def generate_inputs(
    bench_config: BenchConfig,
) -> tuple[NDArray[np.float32], NDArray[np.uintp]]:
    """Generate inputs based on the given benchmark configuration."""
    rng = np.random.default_rng(0)
    data = rng.standard_normal(bench_config.sample_count, dtype=np.float32)
    data -= data.mean(dtype=np.float64)
    data /= data.std(dtype=np.float64)
    widths = np.asarray(generate_width_trials(bench_config.bins_min), dtype=np.uintp)
    return data, widths


@pytest.mark.parametrize(
    "bench_config,num_threads,half_precision",
    COMBINATIONS,
)
def test_libcpp_periodogram_benchmark(
    benchmark,
    bench_config: BenchConfig,
    num_threads: int,
    half_precision: bool,
):
    """Measure a representative periodogram workload at each thread count."""
    data, widths = generate_inputs(bench_config)
    benchmark.pedantic(
        libcpp.periodogram,
        args=(
            data,
            bench_config.tsamp_seconds,
            widths,
            bench_config.period_min_seconds,
            bench_config.period_max_seconds,
            bench_config.bins_min,
            bench_config.bins_max,
        ),
        kwargs={
            "num_threads": num_threads,
            "half_precision": half_precision,
        },
        rounds=3,
        warmup_rounds=0,
    )
