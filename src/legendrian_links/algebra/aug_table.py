"""A list of augmentations as an integer array, for a DGA whose augmentations come from a source other than the solver.

The solver stores compressed solutions, one dict each. A table stores one row for each choice of values at the listed
generators, one column for each of these, and the generators that are free: they take every value, independently of the
rows and of each other. As a sequence its items are the dicts that compressed solutions would be, so a table can stand
wherever a list of compressed solutions is read. Code that needs speed reads the array.
"""
from __future__ import annotations

import itertools
from collections.abc import Callable, Collection, Mapping, Sequence
from typing import TYPE_CHECKING, Any, overload

import numpy as np
import sympy

from ..polynomials import UNSET_VAR

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol


class AugTable(Sequence[dict[Any, Any]]):
    """Augmentations over Z/p, one row for each choice of values at the listed generators.

    Item i is the dict {generator: int} of row i, with UNSET_VAR at the free generators. A slice is a table again. The
    array is read-only through the table. Nothing here checks that the rows are different or that they are
    augmentations: that is up to whoever makes the table.

    A table with no rows says that there is no augmentation. One with one row and no columns says that there is one
    choice, the empty one, as for a DGA with no generator of degree 0.

    :param values: integers, with values[a, c] the value of row a at generators[c]
    :param generators: the generator of each column
    :param free: the generators that take every value
    """

    def __init__(self, values: np.ndarray, generators: Sequence[Symbol], free: Sequence[Symbol] = ()) -> None:
        if values.ndim != 2 or not np.issubdtype(values.dtype, np.integer):
            raise ValueError(f"A table needs a 2-dimensional array of integers, not {values.ndim} dimensions of "
                             f"{values.dtype}")
        if values.shape[1] != len(generators):
            raise ValueError(f"The table has {values.shape[1]} columns for {len(generators)} generators")
        self.values = values.view()
        self.values.flags.writeable = False
        self.generators = tuple(generators)
        self.free = tuple(free)
        if len({*self.generators, *self.free}) != len(self.generators) + len(self.free):
            raise ValueError(f"A generator is listed twice: columns {self.generators}, free {self.free}")

    def __len__(self) -> int:
        """The number of rows. n_augmentations also counts the values of the free generators."""
        return len(self.values)

    @overload
    def __getitem__(self, index: int) -> dict[Any, Any]: ...

    @overload
    def __getitem__(self, index: slice) -> AugTable: ...

    def __getitem__(self, index: int | slice) -> dict[Any, Any] | AugTable:
        if isinstance(index, slice):
            return AugTable(self.values[index], self.generators, self.free)
        row = dict(zip(self.generators, self.values[index].tolist(), strict=True))
        return {**row, **dict.fromkeys(self.free, UNSET_VAR)}

    def __repr__(self) -> str:
        return f"AugTable({len(self)} rows, generators={self.generators}, free={self.free})"

    def __reduce__(self) -> tuple[Any, ...]:
        """Pickle the array and the names, and check them again on loading."""
        return AugTable, (self.values, self.generators, self.free)

    def validate(self, generators: Collection[Symbol], p: int) -> None:
        """Raise ValueError unless the listed and the free generators are together exactly the given ones, and every
        value lies in 0, ..., p - 1."""
        have, wanted = {*self.generators, *self.free}, set(generators)
        if have != wanted:
            raise ValueError("A table of augmentations must have exactly the generators of degree 0: missing "
                             f"{sorted(map(str, wanted - have))}, not of degree 0 {sorted(map(str, have - wanted))}")
        if self.values.size and not (self.values.min() >= 0 and self.values.max() < p):
            raise ValueError(f"The values of a table of augmentations over Z/{p} must lie in 0, ..., {p - 1}, not "
                             f"{self.values.min()}, ..., {self.values.max()}")

    def relabeled(self, names: Mapping[Symbol, Symbol]) -> AugTable:
        """The same table with every generator g called names[g]."""
        return AugTable(self.values, [names[g] for g in self.generators], [names[g] for g in self.free])

    def n_augmentations(self, p: int) -> int:
        """The number of augmentations over Z/p: the rows times p for each free generator."""
        return len(self) * p ** len(self.free)

    def expand(self, p: int, fill_na: int | None = None) -> list[dict[Any, Any]]:
        """Every augmentation over Z/p as a dict {generator: sympy Integer}, the form that
        polynomials.expand_zero_set_from_unset gives. The rows stay in order and the free generators vary fastest, the
        last one first, so a table with rows in lexicographic order gives a list in lexicographic order.

        :param fill_na: give every free generator this value only, in place of all values
        """
        if fill_na is not None and fill_na not in range(p):
            raise ValueError(f"fill_na must lie in 0, ..., {p - 1}, not {fill_na}")
        integers = [sympy.Integer(v) for v in range(p)]
        choices = itertools.product(integers if fill_na is None else [integers[fill_na]], repeat=len(self.free))
        free_values = [dict(zip(self.free, choice, strict=True)) for choice in choices]
        output = []
        for row in self.values:
            listed = dict(zip(self.generators, [integers[v] for v in row.tolist()], strict=True))
            output += [{**listed, **free} for free in free_values]
        return output


# What DGA(aug_source=...) takes: called with the options that set_augmentations passes on, it returns a table of every
# augmentation whose columns are generators of the DGA, or raises.
AugSource = Callable[..., AugTable]

# What DGA(aug_shortcut=...) takes: called with no arguments just before the solver would search, it returns every
# augmentation, as such a table or as an empty list when there are none, or None to let the solver search.
AugShortcut = Callable[[], AugTable | list[dict[Any, Any]] | None]
