import os

from riptide import libcpp

from .ffautils import generate_width_trials
from .periodogram import Periodogram
from .timing import timing


def _get_available_cpu_count():
    # Prefer Python 3.13+'s process-aware API when available.
    if hasattr(os, "process_cpu_count"):
        cpu_count = os.process_cpu_count()
    # Older Python versions can use affinity when the platform exposes it.
    elif hasattr(os, "sched_getaffinity"):
        cpu_count = len(os.sched_getaffinity(0))
    # Otherwise, use the portable system-wide count.
    else:
        cpu_count = os.cpu_count()
    return cpu_count or 1


@timing
def ffa_search(  # noqa: PLR0913, PLR0917
    tseries,
    period_min=1.0,
    period_max=30.0,
    bins_min=240,
    bins_max=260,
    ducy_max=0.20,
    wtsp=1.5,
    deredden=True,
    rmed_width=4.0,
    rmed_minpts=101,
    already_normalised=False,
    num_threads=None,
    half_precision=True,
):
    """
    Run a FFA search of a single TimeSeries object, producing its periodogram.

    Parameters
    ----------
    tseries : TimeSeries
        The time series object to search
    period_min : float
        Minimum period to search in seconds
    period_max : float
        Maximum period to search in seconds
    bins_min : int
        Minimum number of phase bins in the folded data. Higher values
        provide better duty cycle resolution. As the code searches longer trial
        periods, the data are iteratively downsampled so that the number of
        phase bins remains between bins_min and bins_max
    bins_max : int
        Maximum number of phase bins in the folded data. Must be strictly
        larger than bins_min, approx. 10% larger is a good choice
    wtsp : float
        Multiplicative factor between consecutive boxcar width trials. The
        smallest width is always 1 phase bin, and the sequence of width
        trials is generated with the formula:
        W(n+1) = max( floor(wtsp x W(n)), W(n) + 1 )
        wtsp = 1.5 gives the following sequence of width trials (in number of
        phase bins): 1, 2, 3, 4, 6, 9, 13, 19 ...
    ducy_max : float
        Maximum duty cycle to optimally search. Limits the maximum width of the
        boxcar matched filters applied to any given profile.
        Example: on a 300 phase bin profile, ducy_max = 0.2 means that no
        boxcar filter of width > 60 bins will be applied
    deredden : bool
        Subtract red noise from the time series before searching
    rmed_width : float
        The width of the running median filter to subtract from the input data
        before processing, in seconds
    rmed_minpts : int
        The running median is calculated of a time scrunched version of the
        input data to save time: rmed_minpts is the minimum number of
        scrunched samples that must fit in the running median window
        Lower values make the running median calculation less accurate but
        faster, due to allowing a higher scrunching factor
    already_normalised : bool
        Assume that the data are already normalised to zero mean and unit
        standard deviation. This matters for precision: the C++ code rescales
        the input to a noise standard deviation of 1/32 for float16 storage,
        so input far from zero mean and unit variance degrades accuracy.
    num_threads : int or None
        Maximum number of parallel threads used to process periodogram
        downsampling octaves. If None, use the number of threads available to
        the current process.
    half_precision : bool
        Use float16 for the downsampling and FFA transform buffers, which
        reduces memory use and increases speed. S/N values may differ slightly
        from float32. Set to False to use float32 instead.

    Returns
    -------
    ts : TimeSeries
        The de-reddened and normalised time series that was actually searched
    pgram : Periodogram
        The output of the search, which contains among other things a 2D array
        representing S/N as a function of trial period and trial width.
    """
    # Red-noise subtraction must happen before normalisation.
    if deredden:
        tseries = tseries.deredden(rmed_width, minpts=rmed_minpts)
    if not already_normalised:
        tseries = tseries.normalise()

    widths = generate_width_trials(bins_min, ducy_max=ducy_max, wtsp=wtsp)
    if num_threads is None:
        num_threads = _get_available_cpu_count()
    periods, foldbins, snrs = libcpp.periodogram(
        tseries.data,
        tseries.tsamp,
        widths,
        period_min,
        period_max,
        bins_min,
        bins_max,
        num_threads=num_threads,
        half_precision=half_precision,
    )
    pgram = Periodogram(widths, periods, foldbins, snrs, metadata=tseries.metadata)
    return tseries, pgram
