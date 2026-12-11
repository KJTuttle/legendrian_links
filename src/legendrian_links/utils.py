"""Logging helpers."""
import logging


def get_logger(name):
    logging.basicConfig(format='%(asctime)s|%(name)s:%(lineno)d|%(levelname)s|%(message)s')
    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG)
    return logger


LOG = get_logger(__name__)


def log_start_stop(func):
    """Simple function wrapper to log starting and ending times of a function

    :param func:
    :return: wrapped func
    """
    def timed(*args, **kwargs):
        LOG.info(f"Starting execution {func.__name__}")
        result = func(*args, **kwargs)
        LOG.info(f"Ending execution {func.__name__}")
        return result
    return timed
