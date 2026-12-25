"""Pull a smoothed surface onto the planes and cylinders found on it."""

from __future__ import annotations

from itertools import combinations

import numpy as np

from .shapes import Patch, face_neighbours
from .smooth import averaging, neighbour_edges
from .surface import Surface, groups


def assign_faces(
    surface: Surface,
    original: np.ndarray,
    shapes: list,
    label: np.ndarray,
    reach: float,
    fixed: np.ndarray | None = None,
    exact: np.ndarray | None = None,
) -> np.ndarray:
    """Spread each shape's label over the rounded strip that smoothing left at its rim.

    ``label`` holds the shape index per face, or -1. A strip face joins the shape
    that its vertices, before smoothing, were closest to. ``fixed`` faces keep
    their label. ``exact`` marks shapes whose rim is already sharp, so they do not spread.
    """
    label = label.copy()
    if not shapes:
        return label
    distance = np.column_stack([np.abs(s.signed_distance(original))[surface.faces].mean(axis=1) for s in shapes])
    if exact is not None:
        distance[:, exact] = np.inf
    pairs = face_neighbours(surface.faces)
    pairs = np.concatenate([pairs, pairs[:, ::-1]])

    def spread(allowed: np.ndarray, reach: float, rounds: int) -> None:
        for _ in range(rounds):
            edge = pairs[(label[pairs[:, 0]] < 0) & allowed[pairs[:, 0]] & (label[pairs[:, 1]] >= 0)]
            offer = label[edge[:, 1]]
            gap = distance[edge[:, 0], offer]
            good = gap < reach
            if not good.any():
                break
            order = np.argsort(-gap[good], kind="stable")  # the closest is written last
            label[edge[good, 0][order]] = offer[good][order]

    everywhere = label < 0 if fixed is None else (label < 0) & ~fixed
    size = surface.element_size
    spread(everywhere, reach, 4)
    # Small islands left between shapes are noise, so they may reach further.
    free = (label < 0) & everywhere
    link = pairs[free[pairs].all(axis=1)]
    island = groups(len(label), link[:, 0], link[:, 1])
    small = np.bincount(island, weights=surface.areas())[island] < 16 * size**2
    spread(free & small, 2 * reach, 20)

    distance[~(distance < 2 * reach)] = np.inf
    rows = np.arange(len(label))
    for _ in range(3):
        before = label.copy()
        # A face with two neighbours in another patch joins it, so borders have no teeth.
        for _ in range(10):
            votes = np.zeros((len(label), len(shapes)), dtype=np.int8)
            known = label[pairs[:, 1]] >= 0
            np.add.at(votes, (pairs[known, 0], label[pairs[known, 1]]), 1)
            winner = votes.argmax(axis=1)
            change = (votes[rows, winner] >= 2) & (winner != label) & np.isfinite(distance[rows, winner])
            if fixed is not None:
                change &= ~fixed
            # Neighbours that switch in the same round would swap for ever.
            change[pairs[change[pairs[:, 0]] & change[pairs[:, 1]] & (pairs[:, 0] < pairs[:, 1]), 1]] = False
            if not change.any():
                break
            label[change] = winner[change]
        # A bit of a patch that is cut off from the rest goes to the patch around it.
        link = pairs[(label[pairs[:, 0]] == label[pairs[:, 1]]) & (label[pairs[:, 0]] >= 0)]
        part = groups(len(label), link[:, 0], link[:, 1])
        extent = np.bincount(part, weights=surface.areas())
        largest = np.zeros(len(shapes))
        np.maximum.at(largest, label[label >= 0], extent[part[label >= 0]])
        stray = (label >= 0) & (extent[part] < 16 * size**2) & (extent[part] < largest[label])
        if fixed is not None:
            stray &= ~fixed
        label[stray] = -1
        spread(stray, 2 * reach, 20)
        if np.array_equal(label, before):
            break
    return label


def snap(
    surface: Surface, original: np.ndarray, shapes: list, label: np.ndarray, limit: float, pinned: np.ndarray
) -> Surface:
    """Project vertices onto the shapes of the faces around them.

    A vertex between two shapes goes to their intersection, which brings back
    sharp edges. Vertices that would have to move further than ``limit`` from
    their position before smoothing stay where they are.
    """
    if not shapes:
        return surface
    count = len(surface.vertices)
    member = np.zeros((count, len(shapes)), dtype=bool)
    on = label >= 0
    for corner in range(3):
        member[surface.faces[on, corner], label[on]] = True
    member[pinned] = False
    edges = neighbour_edges(surface.faces)
    _add_corners(surface.vertices, original, shapes, member, edges, limit)

    def project(points):
        points = points.copy()
        ranks = member.sum(axis=1)
        for k in range(len(shapes)):
            index = np.flatnonzero(member[:, k] & (ranks == 1))
            points[index] = shapes[k].project(points[index])
        shared = [(k, np.flatnonzero(member[:, k] & (ranks > 1))) for k in range(len(shapes))]
        for _ in range(30):
            for k, index in shared:
                points[index] = shapes[k].project(points[index])
        return points

    points = project(surface.vertices)
    far = np.linalg.norm(points - original, axis=1) > limit
    member[far] = False
    points[far] = surface.vertices[far]

    # Even out the points inside each shape and along each sharp edge.
    ranks = member.sum(axis=1)
    inside = member[edges[:, 0]].any(axis=1) & ~(member[edges[:, 0]] & ~member[edges[:, 1]]).any(axis=1)
    edges = edges[inside]
    # Corners stay, and so do the ends of a sharp edge, or averaging would shorten it.
    movable = np.bincount(edges[:, 0], minlength=count) >= 2
    movable &= ranks < 3
    movable[surface.faces[~on]] = False  # the border with free-form areas stays too
    mean = averaging(edges, count)
    for _ in range(100):
        moved = points + 0.5 * (mean @ points - points)
        points = np.where(movable[:, None], moved, points)
        points = np.where(movable[:, None], project(points), points)
    return Surface(points, surface.faces, surface.element_size, surface.side_sets)


def _add_corners(vertices, original, shapes, member, edges, limit) -> None:
    """Give each corner of three shapes a vertex, if smoothing left none that touches all three."""
    near = member.copy()
    for _ in range(2):
        spread = near.copy()
        np.logical_or.at(spread, edges[:, 0], near[edges[:, 1]])
        near = spread
    best: dict[tuple, list] = {}
    for vertex in np.flatnonzero((near.sum(axis=1) >= 3) & member.any(axis=1)):
        for triple in combinations(np.flatnonzero(near[vertex]), 3):
            if not member[vertex, list(triple)].any():
                continue
            point = vertices[vertex][None]
            for _ in range(30):
                for k in triple:
                    point = shapes[k].project(point)
            miss = max(abs(shapes[k].signed_distance(point)[0]) for k in triple)
            gap = np.linalg.norm(point[0] - original[vertex])
            if gap > limit or miss > 1e-3 * limit:
                continue
            found = best.setdefault(triple, [])
            # The same three shapes can meet twice, such as a cylinder across an edge.
            for i, (other, _, place) in enumerate(found):
                if np.linalg.norm(place - point[0]) < 0.1 * limit:
                    if gap < other:
                        found[i] = (gap, vertex, point[0])
                    break
            else:
                found.append((gap, vertex, point[0]))
    for triple, found in best.items():
        for _, vertex, _ in found:
            if not (
                member[:, list(triple)].all(axis=1) & (np.linalg.norm(vertices - vertices[vertex], axis=1) < limit)
            ).any():
                member[vertex, list(triple)] = True


def patch_labels(patches: list[Patch], count: int, offset: int = 0) -> np.ndarray:
    label = np.full(count, -1)
    for i, patch in enumerate(patches):
        label[patch.faces] = i + offset
    return label
