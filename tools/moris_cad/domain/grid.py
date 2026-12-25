"""The Moris background grid: node signs, refinement levels and cut cells.

A cell counts as cut when its nodes do not all lie on the same side of a solid. That is the test
Moris uses, in ``Geometry_Engine::is_intersected`` and ``HMR::find_cells_intersected_by_levelset``.
A surface that passes through a cell without separating its nodes is therefore invisible to Moris.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

MAX_LATTICE_NODES = 150_000_000


@dataclass(frozen=True)
class Grid:
    """``elements`` are the base elements; every refinement level halves the cell size."""

    origin: tuple
    size: tuple
    elements: tuple
    initial_refinement: int = 0
    interface_refinement: int = 0
    order: int = 1

    def __post_init__(self):
        for name in ("origin", "size", "elements"):
            values = tuple(np.asarray(getattr(self, name)).tolist())
            if len(values) != 3 or not np.isfinite(values).all():
                raise ValueError(f"domain {name} needs three finite numbers, got {values}")
            object.__setattr__(self, name, values)
        if any(n != int(n) or n < 1 for n in self.elements):
            raise ValueError(f"domain elements must be positive whole numbers, got {self.elements}")
        object.__setattr__(self, "elements", tuple(int(n) for n in self.elements))
        if min(self.size) <= 0.0:
            raise ValueError(f"domain size must be positive, got {self.size}")
        for name in ("initial_refinement", "interface_refinement"):
            if getattr(self, name) != int(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f"{name} must be a whole number of at least 0")
        if self.order not in (1, 2, 3):
            raise ValueError("Moris supports B-spline orders 1, 2 and 3")

    @classmethod
    def from_domain(cls, domain: dict) -> Grid:
        try:
            return cls(
                domain["origin"],
                domain["size"],
                domain["elements"],
                domain.get("initial_refinement", 0),
                domain.get("interface_refinement", 0),
                domain.get("bspline_order", 1),
            )
        except KeyError as error:
            raise ValueError(f"the domain has no {error}") from error

    def as_domain(self) -> dict:
        return {
            "origin": list(self.origin),
            "size": list(self.size),
            "elements": list(self.elements),
            "initial_refinement": self.initial_refinement,
            "interface_refinement": self.interface_refinement,
            "bspline_order": self.order,
        }

    @property
    def base_cell(self) -> np.ndarray:
        return np.array(self.size) / np.array(self.elements)

    def cell(self, interface=True) -> np.ndarray:
        """Cell size at the surface, or after the uniform refinement only."""
        levels = self.initial_refinement + (self.interface_refinement if interface else 0)
        return self.base_cell / 2**levels

    def shape(self, level) -> np.ndarray:
        return np.array(self.elements) * 2**level

    @property
    def uniform_cells(self) -> int:
        """Cells after the uniform refinement, before any refinement at the surface."""
        return int(np.prod(self.shape(self.initial_refinement), dtype=object))

    def nodes(self, level) -> list[np.ndarray]:
        """Node coordinates per axis, including the inner nodes of higher-order cells."""
        counts = self.shape(level) * self.order
        return [o + s * (np.arange(n + 1) / n) for o, s, n in zip(self.origin, self.size, counts)]

    def lattice_nodes(self, level) -> int:
        return int(np.prod(self.shape(level) * self.order + 1, dtype=object))


@dataclass
class CellCount:
    """What the grid holds after refinement."""

    cells: int
    cut_cells: int
    cut_cells_by_solid: dict
    cells_by_level: dict
    cut_cells_by_level: dict
    hidden_crossings: dict = field(default_factory=dict)
    hidden_at: list | None = None

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def node_signs(solid, nodes) -> np.ndarray:
    """Inside flag of every lattice node, by parity along the x axis."""
    x, y, z = nodes
    toggles = np.zeros((len(x), len(y), len(z)), bool)
    iy, iz, t = solid.lattice_crossings(0, y, z)
    ix = np.searchsorted(x, t, "left")
    keep = ix < len(x)
    np.logical_xor.at(toggles, (ix[keep], iy[keep], iz[keep]), True)
    toggles[0] ^= solid.starts_inside(0, y, z)
    return np.logical_xor.accumulate(toggles, axis=0)


def hidden_crossings(solid, nodes):
    """Grid edges that a solid's surface crosses more than once, and the position of the first one.

    Moris finds at most one intersection per edge, and an even number of crossings leaves both nodes
    on the same side. Geometry is lost there.
    """
    count, position = 0, None
    for axis in range(3):
        u, v, w = (nodes[(axis + k) % 3] for k in (1, 2, 0))
        iu, iv, t = solid.lattice_crossings(axis, u, v)
        iw = np.searchsorted(w, t, "left")
        keep = (iw > 0) & (iw < len(w))
        iu, iv, iw, t = iu[keep], iv[keep], iw[keep], t[keep]
        if len(t) == 0:
            continue
        key = (iu * len(v) + iv) * len(w) + iw
        _, first, times = np.unique(key, return_index=True, return_counts=True)
        several = first[times > 1]
        count += len(several)
        if position is None and len(several):
            k = several[0]
            position = [0.0, 0.0, 0.0]
            position[axis], position[(axis + 1) % 3], position[(axis + 2) % 3] = map(
                float, (t[k], u[iu[k]], v[iv[k]])
            )
    return count, position


def cut_mask(signs, order) -> np.ndarray:
    """Cells whose nodes are not all on the same side."""
    every = some = signs
    for axis in range(3):
        count = (signs.shape[axis] - 1) // order

        def pick(array, offset):
            index = [slice(None)] * 3
            index[axis] = slice(offset, offset + (count - 1) * order + 1, order)
            return array[tuple(index)]

        all_axis, any_axis = pick(every, 0).copy(), pick(some, 0).copy()
        for offset in range(1, order + 1):
            all_axis &= pick(every, offset)
            any_axis |= pick(some, offset)
        every, some = all_axis, any_axis
    return some & ~every


def _dilate(mask, rings) -> np.ndarray:
    for _ in range(rings):
        for axis in range(3):
            grown = mask.copy()
            low = [slice(None)] * 3
            high = [slice(None)] * 3
            low[axis], high[axis] = slice(None, -1), slice(1, None)
            grown[tuple(low)] |= mask[tuple(high)]
            grown[tuple(high)] |= mask[tuple(low)]
            mask = grown
    return mask


def _children(mask) -> np.ndarray:
    return mask.repeat(2, axis=0).repeat(2, axis=1).repeat(2, axis=2)


def _parents(mask) -> np.ndarray:
    a, b, c = (n // 2 for n in mask.shape)
    return mask.reshape(a, 2, b, 2, c, 2).any(axis=(1, 3, 5))


class Refined:
    """Leaf cells and cut leaf cells per level, following the Moris refinement loop.

    Only solids in ``refining`` start a refinement. Each pass refines the cut cells of one level plus a
    buffer of ``max(order - 1, 1)`` rings, as set in ``Library_IO_Meshgen::load_HMR_parameters_from_xml``.
    A second buffer of ``order`` rings, from ``Parameters::get_staircase_buffer``, keeps levels graded.
    """

    def __init__(self, grid: Grid, solids: dict, refining=()):
        start = grid.initial_refinement
        last = start + (grid.interface_refinement if refining else 0)
        if grid.lattice_nodes(last) > MAX_LATTICE_NODES:
            raise MemoryError(
                f"counting cells needs {grid.lattice_nodes(last):,} grid points, "
                f"more than the {MAX_LATTICE_NODES:,} this tool handles"
            )
        self.grid = grid
        nodes = grid.nodes(last)
        cuts = {level: {} for level in range(start, last + 1)}
        for name, solid in solids.items():
            signs = node_signs(solid, nodes)
            for level in cuts:
                step = 2 ** (last - level)
                cuts[level][name] = cut_mask(signs[::step, ::step, ::step], grid.order)
        shape = tuple(grid.shape(start))
        refined = {level: np.zeros(tuple(grid.shape(level)), bool) for level in cuts}
        active = {start: np.ones(shape, bool)}

        def refine(level, want):
            refined[level] |= _dilate(want, max(grid.order - 1, 1))
            for upper in range(level, start, -1):
                # around a refined cell, cells up to ``order`` away must have at least its level
                refined[upper - 1] |= _parents(_dilate(refined[upper], grid.order))
            for lower in range(start, last):
                active[lower + 1] = _children(refined[lower])
                refined[lower] &= active[lower]

        def cut_leaves(level):
            found = np.zeros_like(active[level])
            for name in refining:
                found |= cuts[level][name]
            return found & active[level] & ~refined[level]

        for level in range(start, last):
            refine(level, cut_leaves(level))
        # The buffer can split a coarse cell whose children turn out to be cut. Moris then repeats until
        # every cut cell is on the finest level (queue_low_level_elements_for_refinement).
        while True:
            left = [level for level in range(start, last) if cut_leaves(level).any()]
            if not left:
                break
            refine(left[0], cut_leaves(left[0]))
        self.leaves = {level: active[level] & ~refined[level] for level in active}
        self.cut = {
            level: {name: mask & self.leaves[level] for name, mask in cuts[level].items()}
            for level in self.leaves
        }

    def cut_any(self, level) -> np.ndarray:
        return np.logical_or.reduce(list(self.cut[level].values()))


def count_cells(grid: Grid, solids: dict, refining=()) -> CellCount:
    """Count leaf cells, cut cells and lost crossings. ``refining`` names the solids that refine."""
    refined = Refined(grid, solids, refining)
    last = max(refined.leaves)
    hidden, where = {}, None
    for name, solid in solids.items():
        nodes = grid.nodes(last if name in refining else grid.initial_refinement)
        hidden[name], position = hidden_crossings(solid, nodes)
        where = where or position
    return CellCount(
        cells=int(sum(np.count_nonzero(mask) for mask in refined.leaves.values())),
        cut_cells=int(sum(np.count_nonzero(refined.cut_any(level)) for level in refined.leaves)),
        cut_cells_by_solid={
            name: int(sum(np.count_nonzero(refined.cut[level][name]) for level in refined.leaves))
            for name in solids
        },
        cells_by_level={str(level): int(np.count_nonzero(m)) for level, m in refined.leaves.items()},
        cut_cells_by_level={str(lv): int(np.count_nonzero(refined.cut_any(lv))) for lv in refined.leaves},
        hidden_crossings=hidden,
        hidden_at=where,
    )
