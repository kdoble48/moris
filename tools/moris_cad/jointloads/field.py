"""Stress at the integration points of a Moris result, from its displacements.

Moris solves on a regular grid and cuts the grid cells along the surface of the part.  It writes
each cut cell as many small triangles or tetrahedra.  With linear basis functions, the displacement
it solved for is linear along each axis inside a whole grid cell, and the small elements only
sample it at their nodes.  Reading each small element by itself gives a stress that is a little
off (strain energy about 2 % high on the lug bracket).  So where the grid is known, the
displacement of each cut cell is rebuilt from its nodes and checked against them, and the stress
is taken from that.  This gives back the strain energy that Moris reports, to many digits.
"""

from dataclasses import dataclass, field
from fnmatch import fnmatchcase

import numpy as np

from .elements import Rule, box_corners, box_gradients, box_values, family_of, rule_for

CHUNK = 20000  # elements handled at a time, to bound memory
FIT_TOLERANCE = 1e-6  # a rebuilt cell must match its nodes to this share of the largest displacement
GRID_TOLERANCE = 1e-6  # share of a cell by which whole cells may differ from the grid


@dataclass
class Grid:
    """The regular grid of whole cells behind the result."""

    origin: np.ndarray  # (dim,) a corner of the grid
    size: np.ndarray  # (dim,) edge lengths of a cell
    source: str  # "blocks" (read from the whole cells) or "file" (given by the user)


@dataclass
class Group:
    """Elements of one block that get their strain the same way."""

    block: str
    mode: str  # "cell": displacement rebuilt in the grid cell; "element": from the element's own nodes
    rule: Rule
    nodes: np.ndarray  # (elements, rule.nodes) mesh nodes that give each element its shape
    support: np.ndarray  # (elements, k) rows of Field.sites that carry displacement and weight
    volume: np.ndarray  # (elements,) in model units
    low: np.ndarray | None = None  # (elements, dim) low corner of each element's cell, in cell mode


@dataclass
class Totals:
    volume: float
    strain_energy: float
    first_moment: np.ndarray  # volume times center, (3,)
    forces: np.ndarray  # (joints, 3)
    moments: np.ndarray  # (joints, 3)


@dataclass
class Field:
    dim: int
    young: float
    poisson: float
    plane: str
    thickness: float
    coords: np.ndarray  # (nodes, 3) of the mesh
    sites: np.ndarray  # (sites, 3): the mesh nodes, then the corners of rebuilt cells
    moved: np.ndarray  # (sites, 3) displacement
    groups: list[Group] = field(default_factory=list)
    grid: Grid | None = None
    blocks: list[str] = field(default_factory=list)
    skipped_flat: int = 0  # elements with no volume
    skipped_no_value: int = 0  # elements with a node that has no displacement
    quadratic_blocks: list[str] = field(default_factory=list)
    cells_rebuilt: int = 0
    cells_not_rebuilt: int = 0  # cut cells whose nodes do not fit one displacement; read element by element

    @property
    def elements(self) -> int:
        return sum(len(group.nodes) for group in self.groups)

    def elements_by_mode(self, mode: str) -> int:
        return sum(len(group.nodes) for group in self.groups if group.mode == mode)

    @property
    def cell_size(self) -> float:
        """Edge of a grid cell, or of a large element where the grid is not known."""
        if self.grid is not None:
            return float(self.grid.size.max())
        sizes = np.concatenate([group.volume ** (1.0 / self.dim) for group in self.groups])
        return float(np.quantile(sizes, 0.9))

    def used_sites(self) -> np.ndarray:
        used = np.zeros(len(self.sites), dtype=bool)
        for group in self.groups:
            used[group.support] = True
        return used

    def _points(self, group: Group, rows: slice):
        """Position, volume share and site gradients at each integration point of some elements."""
        dim, rule = self.dim, group.rule
        corners = self.coords[group.nodes[rows]][:, :, :dim]
        for p in range(len(rule.weights)):
            jacobian = np.einsum("enx,nr->exr", corners, rule.gradients[p])
            position = np.zeros((len(corners), 3))
            position[:, :dim] = np.einsum("n,enx->ex", rule.values[p], corners)
            volume = np.abs(np.linalg.det(jacobian)) * rule.weights[p] * (self.thickness if dim == 2 else 1.0)
            if group.mode == "cell":
                gradients = box_gradients((position[:, :dim] - group.low[rows]) / self.grid.size, self.grid.size)
            else:
                gradients = np.zeros((len(corners), rule.nodes, 3))
                gradients[:, :, :dim] = np.einsum("nr,erx->enx", rule.gradients[p], np.linalg.inv(jacobian))
            yield position, volume, gradients

    def integrate(self, weights: np.ndarray | None = None, positions: np.ndarray | None = None) -> Totals:
        """Volume and strain energy, and for each row of ``weights`` (one value per site) the integral
        of ``stress . grad(weight)`` and its moment about the matching row of ``positions``."""
        count = 0 if weights is None else len(weights)
        totals = Totals(0.0, 0.0, np.zeros(3), np.zeros((count, 3)), np.zeros((count, 3)))
        for group in self.groups:
            for start in range(0, len(group.nodes), CHUNK):
                rows = slice(start, start + CHUNK)
                support = group.support[rows]
                shifts = self.moved[support]
                nodal = None if weights is None else weights[:, support]
                for position, volume, gradients in self._points(group, rows):
                    gradient_u = np.einsum("eki,ekx->eix", shifts, gradients)
                    strain = 0.5 * (gradient_u + gradient_u.transpose(0, 2, 1))
                    stress = _stress(strain, self.young, self.poisson, self.dim, self.plane)
                    totals.volume += float(volume.sum())
                    totals.strain_energy += float(0.5 * (np.einsum("eij,eij->e", stress, strain) * volume).sum())
                    totals.first_moment += (position * volume[:, None]).sum(axis=0)
                    if nodal is None:
                        continue
                    gradient_w = np.einsum("jek,ekx->jex", nodal, gradients)
                    density = np.einsum("eab,jeb->jea", stress, gradient_w) * volume[None, :, None]
                    totals.forces += density.sum(axis=1)
                    totals.moments += np.cross(position[None] - positions[:, None], density).sum(axis=1)
        return totals


def _stress(strain: np.ndarray, young: float, poisson: float, dim: int, plane: str) -> np.ndarray:
    trace = np.trace(strain, axis1=1, axis2=2)[:, None, None]
    eye = np.eye(3)[None]
    if dim == 2 and plane == "stress":
        stress = young / (1.0 - poisson**2) * ((1.0 - poisson) * strain + poisson * trace * eye)
        stress[:, 2, :] = stress[:, :, 2] = 0.0
        return stress
    lame = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    stress = young / (1.0 + poisson) * strain + lame * trace * eye
    if dim == 2:  # plane strain: the out-of-plane stress does no work here and is left out
        stress[:, 2, :] = stress[:, :, 2] = 0.0
    return stress


def _grid_from_blocks(coords: np.ndarray, whole: list[np.ndarray], dim: int) -> Grid | None:
    """The grid, if every whole cell is an axis-aligned box of one size."""
    if not whole:
        return None
    corners = np.concatenate([coords[conn][:, :, :dim] for conn in whole])
    low, extent = corners.min(axis=1), np.ptp(corners, axis=1)
    size = np.median(extent, axis=0)
    if not (size > 0.0).all() or (np.abs(extent - size) > GRID_TOLERANCE * size).any():
        return None
    # every corner of a box sits at its low or its high corner along each axis
    offset = (corners - low[:, None, :]) / size
    if (np.minimum(np.abs(offset), np.abs(offset - 1.0)) > GRID_TOLERANCE).any():
        return None
    steps = (low - low[0]) / size
    if (np.abs(steps - np.round(steps)) > GRID_TOLERANCE * np.maximum(1.0, np.abs(steps))).any():
        return None
    return Grid(low[0], size, "blocks")


def _rebuild(fld: Field, block: str, conn: np.ndarray, volume: np.ndarray, moved: np.ndarray, scale: float):
    """Split the cut elements of one block into those whose grid cell could be rebuilt, and the rest.

    Returns the cell-mode group (or None) and the rows of ``conn`` left for element mode.
    """
    dim, grid = fld.dim, fld.grid
    centers = fld.coords[conn][:, :, :dim].mean(axis=1)
    index = np.floor((centers - grid.origin) / grid.size).astype(np.int64)
    cells, inverse = np.unique(index, axis=0, return_inverse=True)
    inverse = inverse.reshape(-1)
    order = np.argsort(inverse, kind="stable")
    starts = np.searchsorted(inverse[order], np.arange(len(cells) + 1))
    corner_count = 2**dim
    fitted = np.zeros(len(cells), dtype=bool)
    values = np.zeros((len(cells), corner_count, 3))
    for cell in range(len(cells)):
        nodes = np.unique(conn[order[starts[cell] : starts[cell + 1]]])
        local = (fld.coords[nodes, :dim] - (grid.origin + cells[cell] * grid.size)) / grid.size
        if len(nodes) < corner_count or local.min() < -GRID_TOLERANCE or local.max() > 1.0 + GRID_TOLERANCE:
            continue
        matrix = box_values(local)
        solution, _, rank, _ = np.linalg.lstsq(matrix, moved[nodes], rcond=None)
        if rank == corner_count and np.abs(matrix @ solution - moved[nodes]).max() <= FIT_TOLERANCE * scale:
            fitted[cell], values[cell] = True, solution
    fld.cells_rebuilt += int(fitted.sum())
    fld.cells_not_rebuilt += int((~fitted).sum())
    in_cell = fitted[inverse]
    if not in_cell.any():
        return None, np.arange(len(conn))
    # each rebuilt cell gets its own corner sites after the sites that exist so far
    kept = np.flatnonzero(fitted)
    first = len(fld.sites)
    corners = np.zeros((len(kept), corner_count, 3))
    corners[:, :, :dim] = grid.origin + (cells[kept][:, None, :] + box_corners(dim)[None]) * grid.size
    fld.sites = np.concatenate([fld.sites, corners.reshape(-1, 3)])
    fld.moved = np.concatenate([fld.moved, values[kept].reshape(-1, 3)])
    place = np.full(len(cells), -1, dtype=np.int64)
    place[kept] = np.arange(len(kept))
    rows = np.flatnonzero(in_cell)
    support = first + place[inverse[rows]][:, None] * corner_count + np.arange(corner_count)[None]
    low = grid.origin + cells[inverse[rows]] * grid.size
    rule, _ = rule_for("TET" if dim == 3 else "TRI", dim + 1, exact=True)
    return Group(block, "cell", rule, conn[rows], support, volume[rows], low), np.flatnonzero(~in_cell)


def build(
    mesh,
    *,
    young: float,
    poisson: float,
    blocks=("*",),
    displacement=None,
    thickness: float = 1.0,
    plane: str = "stress",
    grid: dict | None = None,
    rebuild_cells: bool = True,
) -> Field:
    """Prepare the chosen blocks of a mesh from ``moris_cad.results.exodus`` for integration.

    ``young`` is in model units (force per length squared).  ``blocks`` are names or patterns.
    ``displacement`` names the nodal fields, by default UX, UY and UZ.  ``thickness`` and ``plane``
    ("stress" or "strain") apply to 2D models only.  ``grid`` gives ``origin`` and ``cell_size`` of
    the background grid when the result holds no whole cells to read it from.  With
    ``rebuild_cells`` off, every element is read by itself.
    """
    dim = mesh.dim
    names = list(displacement or ["UX", "UY", "UZ"][:dim])
    missing = [name for name in names[:dim] if name not in mesh.nodal]
    if missing:
        raise ValueError(f"the result has no nodal field {missing[0]!r}; it has {sorted(mesh.nodal)}")
    moved = np.zeros((len(mesh.coords), 3))
    for axis, name in enumerate(names[:dim]):
        moved[:, axis] = mesh.nodal[name]

    chosen = [b for b in mesh.blocks if len(b.conn) and any(fnmatchcase(b.name, pattern) for pattern in blocks)]
    if not chosen:
        raise ValueError(f"no block matches {list(blocks)}; the result has {[b.name for b in mesh.blocks]}")
    coords = np.zeros((len(mesh.coords), 3))
    coords[:, : mesh.coords.shape[1]] = mesh.coords
    fld = Field(dim, float(young), float(poisson), plane, float(thickness), coords, coords.copy(), moved.copy())

    prepared = []
    for block in chosen:
        rule, quadratic = rule_for(block.elem_type, block.conn.shape[1])
        if rule.dim != dim:
            raise ValueError(f"block {block.name} has {block.elem_type} elements in a {dim}D result")
        if quadratic:
            fld.quadratic_blocks.append(block.name)
        conn = block.conn[:, : rule.nodes]
        known = np.isfinite(moved[conn]).all(axis=(1, 2))
        fld.skipped_no_value += int((~known).sum())
        conn = conn[known]
        corners = coords[conn][:, :, :dim]
        determinants = np.abs(np.linalg.det(np.einsum("enx,pnr->pexr", corners, rule.gradients)))
        solid = (determinants > 1e-9 * np.ptp(corners, axis=1).max(axis=1)[None] ** dim).all(axis=0)
        fld.skipped_flat += int((~solid).sum())
        volume = (determinants * rule.weights[:, None]).sum(axis=0) * (thickness if dim == 2 else 1.0)
        if solid.any():
            prepared.append((block.name, family_of(block.elem_type), rule, conn[solid], volume[solid]))
            fld.blocks.append(block.name)
    if not prepared:
        raise ValueError("the chosen blocks hold no element with a displacement")

    if grid is not None:
        fld.grid = Grid(
            np.asarray(grid["origin"], dtype=float)[:dim],
            np.resize(np.asarray(grid["cell_size"], dtype=float), dim),
            "file",
        )
    elif rebuild_cells:
        fld.grid = _grid_from_blocks(coords, [conn for _, family, _, conn, _ in prepared if family in ("HEX", "QUAD")], dim)

    scale = max(float(np.abs(moved[conn]).max()) for _, _, _, conn, _ in prepared)
    for name, family, rule, conn, volume in prepared:
        if rebuild_cells and fld.grid is not None and family in ("TET", "TRI") and scale > 0.0:
            group, rest = _rebuild(fld, name, conn, volume, moved, scale)
            if group is not None:
                fld.groups.append(group)
            conn, volume = conn[rest], volume[rest]
        if len(conn):
            fld.groups.append(Group(name, "element", rule, conn, conn, volume))
    return fld
