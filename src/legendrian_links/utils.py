"""Logging helpers."""
import functools
import logging
import os

# Level for the package's loggers. Set the environment variable LEGENDRIAN_LINKS_LOG_LEVEL (for example to DEBUG or
# WARNING) to change it; DEBUG adds per-disk, per-zero and per-augmentation-pair detail.
LOG_LEVEL = os.environ.get('LEGENDRIAN_LINKS_LOG_LEVEL', 'INFO').upper()


def get_logger(name):
    """A logger at level LOG_LEVEL, with time, module and line number in each record."""
    logging.basicConfig(format='%(asctime)s|%(name)s:%(lineno)d|%(levelname)s|%(message)s')
    logger = logging.getLogger(name)
    logger.setLevel(LOG_LEVEL)
    return logger


LOG = get_logger(__name__)


def log_start_stop(func):
    """Decorator that logs when func starts and finishes.

    :param func:
    :return: wrapped func
    """
    @functools.wraps(func)
    def timed(*args, **kwargs):
        LOG.info(f"Starting execution {func.__name__}")
        result = func(*args, **kwargs)
        LOG.info(f"Ending execution {func.__name__}")
        return result
    return timed
