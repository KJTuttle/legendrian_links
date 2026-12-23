"""Helpers shared by the modules: logging, and the error of a sweep of the front that reaches a limit."""
from __future__ import annotations

import functools
import logging
import os
from collections.abc import Callable
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    pass

# Level for the package's loggers. Set the environment variable LEGENDRIAN_LINKS_LOG_LEVEL (for example to DEBUG or
# WARNING) to change it; DEBUG adds per-disk, per-zero and per-augmentation-pair detail.
LOG_LEVEL = os.environ.get('LEGENDRIAN_LINKS_LOG_LEVEL', 'INFO').upper()


def get_logger(name: str) -> logging.Logger:
    """A logger at level LOG_LEVEL, with time, module and line number in each record."""
    logging.basicConfig(format='%(asctime)s|%(name)s:%(lineno)d|%(levelname)s|%(message)s')
    logger = logging.getLogger(name)
    logger.setLevel(LOG_LEVEL)
    return logger


LOG = get_logger(__name__)


class SweepLimitError(ValueError):
    """Raised before a sweep of the front would go over one of its limits: the sweep that finds augmentations
    (aug_sweep.py) or the one that builds the LCH differential (differential_sweep.py). limit is the name of the
    argument that sets the limit, and crossing the front crossing where it was reached, counted from 0 (None when it was
    not at a crossing)."""

    def __init__(self, message: str, limit: str, crossing: int | None = None) -> None:
        super().__init__(message)
        self.limit = limit
        self.crossing = crossing


def log_start_stop(func: Callable) -> Callable:
    """Decorator that logs when func starts and finishes.

    :param func:
    :return: wrapped func
    """
    @functools.wraps(func)
    def timed(*args: Any, **kwargs: Any) -> Any:
        LOG.info(f"Starting execution {func.__name__}")
        result = func(*args, **kwargs)
        LOG.info(f"Ending execution {func.__name__}")
        return result
    return timed
