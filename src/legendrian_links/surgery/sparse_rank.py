"""Sparse integer matrices: ranks modulo primes, ranks over Q certified by fraction-free elimination, and persistence
ranks of a weight-filtered complex."""
from dataclasses import dataclass, field


@dataclass
class SparseMatrix:
    """A matrix stored by columns: columns[j] maps a row index to a nonzero integer entry.

    row_labels, when given, names each row (for the cyclic complex, the canonical word of that row)."""
    columns: list[dict[int, int]]
    n_rows: int
    row_labels: list = field(default=None)

    @property
    def n_columns(self):
        return len(self.columns)

    def to_dense(self):
        dense = [[0] * self.n_columns for _ in range(self.n_rows)]
        for j, col in enumerate(self.columns):
            for i, v in col.items():
                dense[i][j] = v
        return dense
