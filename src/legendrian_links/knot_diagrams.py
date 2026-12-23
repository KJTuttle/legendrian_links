"""Knots given by a grid or by a plat, for the functions that depend only on the knot type."""
from __future__ import annotations

from .grid_diagrams import GridDiagram
from .grid_moves import XO
from .plat_diagram import PlatDiagram


def knot_grid(diagram: GridDiagram | PlatDiagram) -> XO:
    """The X and O of a grid of a knot, or of the grid that a plat of a knot is converted to. Raises TypeError or
    ValueError for anything else."""
    if not isinstance(diagram, (GridDiagram, PlatDiagram)):
        raise TypeError(f"Expected a GridDiagram or a PlatDiagram, not {type(diagram).__name__}: make one with "
                        "GridDiagram.from_xo(X, O) or PlatDiagram(n_strands, front_crossings)")
    # Not diagram.grid_diagram: a plat made from a grid can have the other orientation
    grid = diagram.to_grid() if isinstance(diagram, PlatDiagram) else diagram
    if len(grid.components) != 1:
        kind = 'plat' if isinstance(diagram, PlatDiagram) else 'grid'
        raise ValueError(f"The theorems used here are about knots, and this {kind} has {len(grid.components)} "
                         "components")
    X, O = grid.to_xo()
    return XO(tuple(X), tuple(O))
