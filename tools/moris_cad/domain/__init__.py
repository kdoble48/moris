"""Grid and refinement assistant: from ``design.json`` to a Moris background grid.

See ``NOTES.md`` for what the assistant does, and how each rule follows from the Moris sources.
"""

from .design import Design, DesignError
from .grid import Grid, count_cells
from .propose import GridTooLarge, check, propose

__all__ = ["Design", "DesignError", "Grid", "GridTooLarge", "check", "count_cells", "propose"]
