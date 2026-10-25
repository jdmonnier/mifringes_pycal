"""Logging for mircx_pycal: one logger per module under 'mircx_pycal'.

Levels: WARNING (-q), INFO (default: one line per step and star), DEBUG (-v: per test
and decision), TRACE (-vv: everything, incl. per-row detail).
"""
import logging
import time
from contextlib import contextmanager

TRACE = 5
logging.addLevelName(TRACE, "TRACE")
ROOT = "mircx_pycal"
PIPELINE_WARNING = "## WARNING"


def get_logger(name):
    """Logger for a module, e.g. get_logger(__name__)."""
    return logging.getLogger(name if name.startswith(ROOT) else f"{ROOT}.{name}")


def pipeline_warning(logger, msg, *args):
    """Log a suspected reduction-pipeline problem, prefixed for easy grepping."""
    logger.warning(f"{PIPELINE_WARNING} {msg}", *args)


def setup_logging(verbosity=0, log_file=None):
    """Configure console (and optional file) logging.

    verbosity: -1 quiet (warnings), 0 info, 1 debug, 2+ trace. Python warnings
    (e.g. AliasWarning, MergeWarning) are routed into the log as well.
    """
    level = {-1: logging.WARNING, 0: logging.INFO, 1: logging.DEBUG}.get(verbosity, TRACE)
    root = logging.getLogger(ROOT)
    root.setLevel(level)
    root.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(name)s: %(message)s", "%H:%M:%S")
    console = logging.StreamHandler()
    console.setFormatter(fmt)
    root.addHandler(console)
    if log_file:
        fh = logging.FileHandler(log_file, mode="w")
        fh.setFormatter(fmt)
        fh.setLevel(min(level, logging.DEBUG))  # the file always keeps at least DEBUG
        root.addHandler(fh)
        root.setLevel(min(level, logging.DEBUG))
        console.setLevel(level)
    logging.captureWarnings(True)
    pyw = logging.getLogger("py.warnings")
    pyw.handlers[:] = root.handlers
    return root


@contextmanager
def timed(logger, step, timings=None):
    """Log the wall-clock time of a step (INFO) and store it in `timings`."""
    t0 = time.perf_counter()
    yield
    dt = time.perf_counter() - t0
    if timings is not None:
        timings[step] = timings.get(step, 0.0) + dt
    logger.info("%s done in %.2f s", step, dt)
