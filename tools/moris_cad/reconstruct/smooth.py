"""Smoothing that keeps volume and holds chosen vertices on given shapes."""

from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix, diags

from .shapes import Cylinder, Plane
from .surface import Surface, half_edges

# A hold is (vertex indices, shape). A shape of None pins the vertices in place.
Hold = tuple[np.ndarray, Plane | Cylinder | None]


def neighbour_edges(faces: np.ndarray) -> np.ndarray:
    """Every pair (vertex, neighbour), in both directions."""
    edges, _ = half_edges(faces)
    return np.unique(np.concatenate([edges, edges[:, ::-1]]), axis=0)


def averaging(edges: np.ndarray, count: int):
    """Matrix that replaces each vertex by the mean of its neighbours."""
    matrix = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(count, count)).tocsr()
    degree = np.asarray(matrix.sum(axis=1)).ravel()
    return diags(1.0 / np.maximum(degree, 1)) @ matrix


def apply_holds(points: np.ndarray, start: np.ndarray, holds: list[Hold], rounds: int = 1) -> np.ndarray:
    """Put held vertices back on their shapes; repeat for vertices on several shapes."""
    points = points.copy()
    for _ in range(rounds):
        for index, shape in holds:
            if shape is not None:
                points[index] = shape.project(points[index])
    for index, shape in holds:
        if shape is None:
            points[index] = start[index]
    return points


def limit_move(points: np.ndarray, start: np.ndarray, limit: float) -> np.ndarray:
    move = points - start
    length = np.linalg.norm(move, axis=1, keepdims=True)
    return start + move * np.minimum(1.0, limit / np.maximum(length, 1e-300))


def taubin(
    surface: Surface,
    iterations: int,
    limit: float,
    holds: list[Hold] = (),
    shrink: float = 0.5,
    grow: float = -0.53,
) -> Surface:
    """Taubin smoothing: a shrinking step, then a slightly larger growing step.

    No vertex ends more than ``limit`` from where it started, except where a
    hold moves it onto a design surface. The volume lost is put back by a small
    uniform offset of the free vertices.
    """
    start = apply_holds(surface.vertices, surface.vertices, holds, 20)
    mean = averaging(neighbour_edges(surface.faces), len(start))
    points = start
    for _ in range(iterations):
        for factor in (shrink, grow):
            points = apply_holds(points + factor * (mean @ points - points), start, holds)
        points = limit_move(points, start, limit)

    target = Surface(start, surface.faces).volume()
    free = np.ones(len(start), dtype=bool)
    for index, _ in holds:
        free[index] = False
    for _ in range(3):
        now = Surface(points, surface.faces)
        vectors = now.area_vectors()
        normal = np.zeros_like(points)
        for corner in range(3):
            np.add.at(normal, surface.faces[:, corner], vectors)
        normal /= np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-300)
        area = np.linalg.norm(vectors, axis=1) * free[surface.faces].mean(axis=1)
        if area.sum() <= 0:
            break
        points = points + np.where(free[:, None], normal, 0) * (target - now.volume()) / area.sum()
        points = limit_move(points, start, limit)
    points = apply_holds(points, start, holds, 20)
    return Surface(points, surface.faces, surface.element_size, surface.side_sets)
