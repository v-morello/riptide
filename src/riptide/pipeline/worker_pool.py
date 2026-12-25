import logging
import multiprocessing

from riptide import TimeSeries, ffa_search, find_peaks
from riptide.pipeline.config_models import DereddeningConfig, SearchRangeConfig

log = logging.getLogger("riptide.worker_pool")


class WorkerPool:
    """
    Execute FFA searches in parallel.

    Parameters
    ----------
    deredden_params : DereddeningConfig
    range_confs : list of SearchRangeConfig
        List of search ranges from the YAML config file
    loader : func
        Function that takes a file path as its only argument, and returns
        a TimeSeries object
    processes : int
        Number of parallel processes
    fmt : str
        TimeSeries file format.
    """

    TIMESERIES_LOADERS = {
        "sigproc": TimeSeries.from_sigproc,
        "presto": TimeSeries.from_presto_inf,
    }

    def __init__(
        self,
        deredden_params: DereddeningConfig,
        range_confs: list[SearchRangeConfig],
        processes=1,
        fmt="presto",
    ):
        self.deredden_params = deredden_params
        self.range_confs = range_confs
        self.loader = self.TIMESERIES_LOADERS[fmt]
        self.processes = int(processes)

    def process_fname_list(self, fnames):
        """Process a list of filenames in parallel."""
        with multiprocessing.Pool(processes=self.processes) as pool:
            results = pool.map(self.process_fname, fnames)
            # Necessary for accurate coverage reporting
            pool.close()
            pool.join()
        return [det for dlist in results for det in dlist]

    def process_fname(self, fname):
        """Process one filename and return its detected peaks."""
        allpeaks = []
        ts = self.loader(fname)
        dm = ts.metadata["dm"]
        log.debug(f"Searching DM = {dm:.3f}")

        # Make pre-processing common to all ranges to save time
        ts = ts.deredden(
            self.deredden_params.rmed_width,
            minpts=self.deredden_params.rmed_minpts,
        )
        ts = ts.normalise()

        for conf in self.range_confs:
            kw_search = conf.ffa_search.model_dump()
            kw_search.update(
                {
                    "deredden": False,
                    "already_normalised": True,
                    "num_threads": 1,
                }
            )
            tsdr, pgram = ffa_search(ts, **kw_search)
            peaks, polycos = find_peaks(pgram, **conf.find_peaks.model_dump())
            allpeaks.extend(peaks)
            del tsdr, pgram, peaks, polycos  # Free RAM ASAP
        log.debug(f"Done searching DM = {dm:.3f}, peaks found: {len(allpeaks)}")
        return allpeaks
