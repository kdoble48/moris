"""2D results: clean the outline as curves, then extrude it once to a plate.

Working on the outline keeps both flat sides exact and the walls straight,
which smoothing an extruded triangle mesh does not.
"""

from __future__ import annotations

import manifold3d
import numpy as np

from .exodus import Block, ExodusMesh, ReconstructError
from .held import Held
from .surface import Surface

# An outline is a list of rings of points. Material is on the left of each ring.
Outline = list[np.ndarray]


def _area(ring: np.ndarray) -> float:
    x, y = (ring - ring.mean(axis=0)).T
    return 0.5 * float(x @ np.roll(y, -1) - y @ np.roll(x, -1))


def _build(rings: Outline, thickness: float, size: float) -> Surface:
    """Extrude rings. The first two faces per outline segment, in ring order, are its wall."""
    points = np.concatenate(rings)
    count = len(points)
    following = np.concatenate(
        [np.roll(np.arange(len(r)), -1) + start for r, start in zip(rings, np.cumsum([0, *map(len, rings)]))]
    )
    here = np.arange(count)
    walls = np.stack(
        [
            np.column_stack([here, following, following + count]),
            np.column_stack([here, following + count, here + count]),
        ],
        axis=1,
    ).reshape(-1, 3)
    cap = np.asarray(manifold3d.triangulate(rings), dtype=np.int64)
    faces = np.concatenate([walls, cap[:, ::-1], cap + count])
    vertices = np.column_stack([np.tile(points, (2, 1)), np.repeat([0.0, thickness], count)])
    return Surface(vertices, faces, size)


def _divide(ring: np.ndarray, spacing: float) -> np.ndarray:
    """Split long segments evenly, keeping every point."""
    parts = []
    for a, b in zip(ring, np.roll(ring, -1, axis=0)):
        steps = max(1, int(np.ceil(np.linalg.norm(b - a) / spacing - 1e-6)))
        parts.append(a + (b - a) * (np.arange(steps) / steps)[:, None])
    return np.concatenate(parts)


def raw_plate(
    mesh: ExodusMesh, blocks: list[Block], thickness: float, keep: np.ndarray | None, small: float
) -> tuple[Surface, Outline, dict]:
    """Join the elements to an outline. Islands and holes as wide as a cube of ``small`` elements are removed."""
    if thickness <= 0:
        raise ReconstructError("the thickness must be positive")
    polygons = []
    lengths = []
    for block in blocks:
        corners = block.corners
        if keep is not None:
            corners = corners[keep[block.first_element : block.first_element + len(corners)]]
        ring = mesh.points[corners]
        x, y = np.moveaxis(ring - ring[:, :1], 2, 0)
        turn = np.einsum("ij,ij->i", x, np.roll(y, -1, axis=1)) - np.einsum("ij,ij->i", y, np.roll(x, -1, axis=1))
        polygons += [r if t > 0 else r[::-1] for r, t in zip(ring, turn) if t != 0]
        if block.shape == "quad" or all(b.shape == "tri" for b in blocks):
            lengths.append(np.linalg.norm(ring[:, 1] - ring[:, 0], axis=1))
    if not polygons:
        raise ReconstructError("no elements are left after the field threshold")
    size = float(np.median(np.concatenate(lengths)))
    # Closing by a hair joins elements whose shared nodes differ in the last digits.
    hair = 1e-6 * size
    joined = manifold3d.CrossSection(polygons)
    joined = joined.offset(hair, manifold3d.JoinType.Miter).offset(-hair, manifold3d.JoinType.Miter)
    rings = [np.asarray(r) for r in joined.to_polygons()]
    areas = [_area(r) for r in rings]
    largest = int(np.argmax(areas))
    gone = [i for i, a in enumerate(areas) if i != largest and abs(a) <= small ** (2 / 3) * size**2]
    removed = {
        kind: {"count": len(found), "volume": sum(abs(a) for a in found) * thickness}
        for kind, found in (
            ("specks", [areas[i] for i in gone if areas[i] > 0]),
            ("pores", [areas[i] for i in gone if areas[i] < 0]),
        )
    }
    rings = [_divide(r, size / 2) for i, r in enumerate(rings) if i not in gone]
    return _build(rings, thickness, size), rings, removed


def _resample(points: np.ndarray, spacing: float) -> np.ndarray:
    """Even steps along an open line; both ends stay."""
    along = np.append(0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1)))
    if along[-1] <= 0:
        return points[[0, -1]]
    steps = max(1, round(along[-1] / spacing))
    place = np.linspace(0, along[-1], steps + 1)
    return np.column_stack([np.interp(place, along, points[:, k]) for k in range(2)])


def _thin(points: np.ndarray, tolerance: float) -> np.ndarray:
    """Douglas-Peucker: indices of the points to keep, including both ends."""
    keep, stack = {0, len(points) - 1}, [(0, len(points) - 1)]
    while stack:
        a, b = stack.pop()
        if b - a < 2:
            continue
        line = points[b] - points[a]
        inner = points[a + 1 : b] - points[a]
        t = np.clip(inner @ line / max(line @ line, 1e-300), 0, 1)
        gap = np.linalg.norm(inner - t[:, None] * line, axis=1)
        if gap.max() > tolerance:
            middle = a + 1 + int(gap.argmax())
            keep.add(middle)
            stack += [(a, middle), (middle, b)]
    return np.array(sorted(keep))


def _smooth(points: np.ndarray, closed: bool, iterations: int, limit: float) -> np.ndarray:
    """Taubin smoothing of a line; the ends of an open one are fixed."""
    start, moved = points, points
    for _ in range(iterations):
        for factor in (0.5, -0.53):
            step = 0.5 * (np.roll(moved, 1, axis=0) + np.roll(moved, -1, axis=0)) - moved
            if not closed:
                step[[0, -1]] = 0
            moved = moved + factor * step
        shift = moved - start
        length = np.linalg.norm(shift, axis=1, keepdims=True)
        moved = start + shift * np.minimum(1, limit / np.maximum(length, 1e-300))
    return moved


def clean_plate(
    raw: Surface, outline: Outline, thickness: float, held: list[Held], iterations: int, tolerance: float
) -> tuple[Surface, np.ndarray]:
    """Smooth the free parts of the outline. Marked parts and the straight outer border stay.

    Returns the plate and a label per face: 0, or 1 plus the index of the held patch.
    """
    size = raw.element_size
    total = sum(len(r) for r in outline)
    mark = np.zeros(total, dtype=int)  # per segment
    for i, patch in enumerate(held):
        walls = patch.faces[patch.faces < 2 * total] // 2
        mark[walls[mark[walls] == 0]] = i + 1
    every = np.concatenate(outline)
    low, high = every.min(axis=0), every.max(axis=0)
    near = 1e-4 * size

    rings, labels, first = [], [], 0
    for ring in outline:
        after = np.roll(ring, -1, axis=0)
        group = mark[first : first + len(ring)].copy()
        first += len(ring)
        # Negative groups are the four sides of the outer border.
        for side in range(4):
            axis, level = side % 2, (low if side < 2 else high)[side % 2]
            border = (np.abs(ring[:, axis] - level) < near) & (np.abs(after[:, axis] - level) < near)
            group[border & (group == 0)] = -1 - side
        change = np.flatnonzero(group != np.roll(group, 1))
        if not len(change):
            runs = [(int(group[0]), np.vstack([ring, ring[:1]]), True)]
        else:
            ring, group = np.roll(ring, -change[0], axis=0), np.roll(group, -change[0])
            starts = [*(change - change[0]), len(ring)]
            closed_ring = np.vstack([ring, ring[:1]])
            runs = [(int(group[a]), closed_ring[a : b + 1], False) for a, b in zip(starts, starts[1:])]
        points, tags = [], []
        for tag, line, whole in runs:
            if tag == 0:
                line = _resample(line, size / 2)
                if whole:
                    line = _smooth(line[:-1], True, iterations, size)
                    far = int(np.linalg.norm(line - line[0], axis=1).argmax())
                    line = np.vstack([line, line[:1]])
                    pick = np.append(
                        _thin(line[: far + 1], tolerance * size)[:-1], far + _thin(line[far:], tolerance * size)
                    )
                    line = line[pick]
                else:
                    line = _smooth(line, False, iterations, size)
                    line = line[_thin(line, tolerance * size)]
            else:
                if tag > 0 and held[tag - 1].shape is not None:
                    line = held[tag - 1].shape.project(np.column_stack([line, np.zeros(len(line))]))[:, :2]
                line = line[_thin(line, 1e-6 * size)]
            points.append(line[:-1])
            tags += [max(tag, 0)] * (len(line) - 1)
        ring = np.concatenate(points)
        if len(ring) >= 3:
            rings.append(ring)
            labels.append(np.array(tags))
    clean = _build(rings, thickness, size)
    label = np.zeros(len(clean.faces), dtype=int)
    walls = np.repeat(np.concatenate(labels), 2)
    label[: len(walls)] = walls
    return clean, label
