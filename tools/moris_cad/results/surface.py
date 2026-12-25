"""Turn element blocks and side sets into polygons.

Node and side numbering is Exodus numbering. Moris writes its own numbering without
reordering, and the two agree for TET4/10 and HEX8/20/27 (``cl_MTK_Cell_Info_*.cpp``).
"""

from dataclasses import dataclass

import numpy as np

from .exodus import Mesh

# Corner nodes of each side, counterclockwise seen from outside.
_SIDES = {
    "tet": [(0, 1, 3), (1, 2, 3), (0, 3, 2), (0, 2, 1)],
    "hex": [(0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (0, 4, 7, 3), (0, 3, 2, 1), (4, 5, 6, 7)],
    "wedge": [(0, 1, 4, 3), (1, 2, 5, 4), (0, 3, 5, 2), (0, 2, 1), (3, 4, 5)],
    "pyramid": [(0, 1, 4), (1, 2, 4), (2, 3, 4), (0, 4, 3), (0, 3, 2, 1)],
    "tri": [(0, 1), (1, 2), (2, 0)],
    "quad": [(0, 1), (1, 2), (2, 3), (3, 0)],
}
_CORNERS = {"tet": 4, "hex": 8, "wedge": 6, "pyramid": 5, "tri": 3, "quad": 4}

# Edges in the order in which their midside nodes follow the corner nodes.
_EDGES = {
    "tet": [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)],
    "hex": [(0, 1), (1, 2), (2, 3), (0, 3), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (4, 7)],
    "wedge": [(0, 1), (1, 2), (0, 2), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (3, 5)],
    "tri": [(0, 1), (1, 2), (0, 2)],
    "quad": [(0, 1), (1, 2), (2, 3), (0, 3)],
}
_HEX27_FACE_CENTERS = (25, 24, 26, 23, 21, 22)

# Split a face, whose nodes are corners, then midsides, then center, so that every node is used.
_SPLIT = {
    2: [(0, 1)],
    3: [(0, 1, 2)],
    4: [(0, 1, 2, 3)],
    6: [(0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)],
    8: [(0, 4, 7), (4, 1, 5), (5, 2, 6), (6, 3, 7), (4, 5, 6, 7)],
    9: [(0, 4, 8, 7), (4, 1, 5, 8), (8, 5, 2, 6), (7, 8, 6, 3)],
}
_SPLIT_EDGE_WITH_MIDSIDE = [(0, 2), (2, 1)]


@dataclass
class Surface:
    """Polygons (or line segments, for the side sets of a 2D mesh) on the nodes they use."""

    nodes: np.ndarray  # index of each vertex in the mesh
    loops: np.ndarray  # vertex indices of all polygons, one after another
    sizes: np.ndarray  # number of vertices of each polygon
    edges: np.ndarray  # (segments, 2) vertex indices
    block: np.ndarray  # for each polygon, or for each segment if there are no polygons
    elem: np.ndarray


def shape_of(elem_type: str, nodes_per_elem: int) -> str | None:
    """Return the shape of an Exodus element type, or None for points, bars and unknown types."""
    name = elem_type.upper()
    for prefix, shape in (("TET", "tet"), ("HEX", "hex"), ("WEDGE", "wedge"), ("PRISM", "wedge"),
                          ("PYR", "pyramid"), ("TRI", "tri"), ("QUAD", "quad")):
        if name.startswith(prefix):
            return shape if nodes_per_elem >= _CORNERS[shape] else None
    if name.startswith("SHELL"):
        return "tri" if nodes_per_elem in (3, 6) else "quad" if nodes_per_elem >= 4 else None
    return None


def _element_face(shape: str, count: int) -> tuple[int, ...]:
    """Nodes of a 2D element seen as a face."""
    full = {"tri": (6, 3), "quad": (9, 8, 4)}[shape]
    return tuple(range(next(n for n in full if count >= n)))


def _side_nodes(shape: str, count: int, side: int) -> tuple[int, ...]:
    """Nodes of one side: corners, then midsides, then center, as far as the element has them."""
    corners = _SIDES[shape][side]
    edges = _EDGES.get(shape)
    if edges is None or count < _CORNERS[shape] + len(edges):
        return corners
    pairs = [corners] if len(corners) == 2 else list(zip(corners, corners[1:] + corners[:1]))
    nodes = corners + tuple(_CORNERS[shape] + edges.index(tuple(sorted(pair))) for pair in pairs)
    if shape == "hex" and count == 27:
        nodes += (_HEX27_FACE_CENTERS[side],)
    return nodes


def _boundary(conn: np.ndarray, shape: str) -> list[np.ndarray]:
    """For each side, the elements for which no other element in the block shares that side."""
    sides = _SIDES[shape]
    keys = np.full((len(sides), len(conn), 4), -1, dtype=np.int64)
    for s, corners in enumerate(sides):
        keys[s, :, :len(corners)] = np.sort(conn[:, corners], axis=1)
    _, inverse, counts = np.unique(keys.reshape(-1, 4), axis=0, return_inverse=True, return_counts=True)
    alone = (counts[inverse.ravel()] == 1).reshape(len(sides), len(conn))
    return [np.flatnonzero(row) for row in alone]


def _collect(pieces: list[tuple[np.ndarray, int, np.ndarray]]) -> Surface:
    """Build a surface from (nodes of each face, block index, element of each face) pieces."""
    polygons, owners = [], []
    for faces, block, elem in pieces:
        for corners in _SPLIT[faces.shape[1]]:
            polygons.append(faces[:, corners])
            owners.append(np.column_stack([np.full(len(elem), block), elem]))
    return _assemble(polygons, owners, [], [])


def _assemble(polygons, poly_owner, segments, segment_owner) -> Surface:
    loops, sizes, owners = [], [], []
    for corners, owner in zip(polygons, poly_owner):
        repeated = (np.diff(np.sort(corners, axis=1), axis=1) == 0).any(axis=1)
        loops.append(corners[~repeated].ravel())
        sizes.append(np.full((~repeated).sum(), corners.shape[1]))
        owners.append(owner[~repeated])
        # Collapsed elements repeat a node. Blender rejects such polygons, so drop the copy.
        for row, row_owner in zip(corners[repeated], owner[repeated]):
            kept = list(dict.fromkeys(row.tolist()))
            if len(kept) >= 3:
                loops.append(np.array(kept))
                sizes.append(np.array([len(kept)]))
                owners.append(row_owner[None])
    empty = np.zeros(0, dtype=np.int64)
    loops = np.concatenate([empty, *loops])
    sizes = np.concatenate([empty, *sizes])
    edges = np.concatenate([np.zeros((0, 2), dtype=np.int64), *segments])
    owner = np.concatenate([np.zeros((0, 2), dtype=np.int64), *(owners if len(sizes) else segment_owner)])
    nodes, index = np.unique(np.concatenate([loops, edges.ravel()]), return_inverse=True)
    return Surface(nodes, index[:len(loops)], sizes, index[len(loops):].reshape(-1, 2), owner[:, 0], owner[:, 1])


def block_surface(mesh: Mesh, index: int) -> Surface | None:
    """The outside of a 3D block, or all elements of a 2D block. None if the shape is not supported."""
    block = mesh.blocks[index]
    count = block.conn.shape[1]
    shape = shape_of(block.elem_type, count)
    if shape is None or not len(block.conn):
        return None
    if shape in ("tri", "quad"):
        nodes = _element_face(shape, count)
        return _collect([(block.conn[:, nodes], index, np.arange(len(block.conn)))])
    return _collect([(block.conn[elems][:, _side_nodes(shape, count, side)], index, elems)
                     for side, elems in enumerate(_boundary(block.conn, shape))])


def side_set_surface(mesh: Mesh, index: int) -> Surface | None:
    """The polygons of a side set in 3D, or its line segments in 2D."""
    side_set = mesh.side_sets[index]
    polygons, poly_owner, segments, segment_owner = [], [], [], []
    for b in np.unique(side_set.block):
        conn = mesh.blocks[b].conn
        shape = shape_of(mesh.blocks[b].elem_type, conn.shape[1])
        if shape is None:
            continue
        for side in np.unique(side_set.side[side_set.block == b]):
            elem = side_set.elem[(side_set.block == b) & (side_set.side == side)]
            owner = np.column_stack([np.full(len(elem), b), elem])
            # In 3D space a flat element has two faces as sides 1 and 2, and its edges follow.
            flat = shape in ("tri", "quad")
            if flat and mesh.dim == 3 and side < 2:
                nodes = _element_face(shape, conn.shape[1])
                splits, is_edge = _SPLIT[len(nodes)], False
            else:
                local = side - 2 if flat and mesh.dim == 3 else side
                if local >= len(_SIDES[shape]):
                    raise ValueError(f"side set {side_set.name}: a {shape} element has no side {side + 1}")
                nodes = _side_nodes(shape, conn.shape[1], local)
                is_edge = flat
                splits = _SPLIT_EDGE_WITH_MIDSIDE if flat and len(nodes) == 3 else _SPLIT[len(nodes)]
            for corners in splits:
                (segments if is_edge else polygons).append(conn[elem][:, nodes][:, corners])
                (segment_owner if is_edge else poly_owner).append(owner)
    surface = _assemble(polygons, poly_owner, segments, segment_owner)
    return surface if len(surface.nodes) else None
