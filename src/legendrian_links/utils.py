"""Helpers shared by the modules: logging, the sign (-1)^n, the Maslov shifts and the values of the t_j that are given
for the components of a link, and the error of a sweep of the front that reaches a limit."""
from __future__ import annotations

import functools
import logging
import math
import os
from collections.abc import Callable, Sequence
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


def parity_sign(exponent: int) -> int:
    """(-1)^exponent as an integer, for any integer exponent."""
    return -1 if exponent % 2 else 1


def component_shifts(maslov_shifts: Sequence[int] | None, n_components: int) -> list[int]:
    """maslov_shifts as a list with one entry per component, all 0 when it is None. ValueError for another length."""
    shifts = [0] * n_components if maslov_shifts is None else list(maslov_shifts)
    if len(shifts) != n_components:
        raise ValueError(f"maslov_shifts needs one entry per component ({n_components}), not {shifts}")
    return shifts


def check_even_differences(shifts: Sequence[int], coeff_mod: int) -> None:
    """Raise ValueError when two Maslov shifts differ by an odd number and coeff_mod is not 2. The disk signs are read
    from the orientations and the Leibniz signs from the gradings, so an odd difference makes the two disagree, and
    d^2 = 0 can fail."""
    if coeff_mod != 2 and any((s - shifts[0]) % 2 for s in shifts):
        ring = f"Z/{coeff_mod}" if coeff_mod else "Z"
        raise ValueError(f"The differences of the Maslov shifts {list(shifts)} must be even over {ring}: an odd one "
                         "makes the signs of the gradings disagree with those of the disks. Use even differences, or "
                         "Z/2")


def component_units(t_values: Sequence[int] | None, n_components: int, coeff_mod: int) -> tuple[int, ...]:
    """The value that augmentations take on the t_j of each component, as given in t_values, or -1 for each when it is
    None. ValueError for another length, and for a value that is not a unit of Z/coeff_mod (of Z when it is 0)."""
    units = (-1,) * n_components if t_values is None else tuple(t_values)
    if len(units) != n_components:
        raise ValueError(f"t_values needs one value per component ({n_components}), not {units}")
    if any(math.gcd(u, coeff_mod) != 1 for u in units):
        ring = f"Z/{coeff_mod}" if coeff_mod else "Z"
        raise ValueError(f"t_values must be units of {ring}, not {units}")
    return units


class SweepLimitError(ValueError):
    """Raised when a computation stops because of its size. The computation then has no answer about the link, but the
    message can give a number that was already found. The limits are those of

    - the sweep that finds augmentations (aug_sweep.py) and the one that builds the LCH differential
      (differential_sweep.py), before they go over it;
    - the sweep of rulings (rulings.py), at the first crossing over it;
    - the page of the linearized homology (linearized_pages.py) and the polynomials of a link at all shifts
      (link_polynomials.py): the two sweeps that they use, and max_augmentations.

    limit is the name of the argument that sets the limit. It can belong to a sweep that the called function uses, and
    not to that function. crossing is the front crossing where the limit was reached, counted from 0 (None when it was
    not at a crossing). numbers is the number that was reached and the value of the limit, if they are given.
    shift is the Maslov shift at which the limit was reached, if one of several shifts was."""

    def __init__(self, message: str, limit: str, crossing: int | None = None,
                 numbers: tuple[int, int] | None = None, shift: int | None = None) -> None:
        super().__init__(message)
        self.limit = limit
        self.crossing = crossing
        self.numbers = numbers
        self.shift = shift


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
