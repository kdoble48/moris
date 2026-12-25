"""Fix the mesh defects that have one sensible answer, and say what was changed.

Crossing surfaces and non-manifold edges are left alone, because the right fix depends
on what the user meant. Run the checks again after a repair.
"""

import numpy as np

from .checks import SLIVER, build_edges, find_duplicates, find_flipped, zero_area


def compact(v: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Drop vertices that no triangle uses."""
    used, inverse = np.unique(t, return_inverse=True)
    return v[used], inverse.reshape(-1, 3)


def flip_slivers(v: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, int]:
    """Remove flat triangles that have three distinct corners on one line.

    Triangulating a polygon with a vertex in the middle of a side creates these. The
    middle vertex is moved into the neighbour across the long side, which keeps the
    surface closed and does not change its shape.
    """
    t = t.copy()
    fixed = 0
    for _ in range(10):
        bad = np.flatnonzero(zero_area(v, t))
        if not len(bad):
            break
        owner = {}
        for k, tri in enumerate(t.tolist()):
            for i in range(3):
                owner.setdefault((tri[i], tri[(i + 1) % 3]), []).append(k)
        touched, changed = set(), False
        for k in bad.tolist():
            tri = t[k].tolist()
            lengths = [np.linalg.norm(v[tri[(i + 1) % 3]] - v[tri[i]]) for i in range(3)]
            if min(lengths) <= SLIVER * max(lengths):
                continue  # Two corners coincide. Welding handles that.
            i = int(np.argmax(lengths))
            a, c, b = tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]
            across = owner.get((c, a), [])
            if len(across) != 1 or len(owner[(a, c)]) != 1 or k in touched or across[0] in touched:
                continue
            m = across[0]
            d = next(x for x in t[m].tolist() if x not in (a, c))
            if d == b:
                continue
            t[k], t[m] = (b, a, d), (c, b, d)
            # Neighbours changed as well, so leave them for the next pass.
            touched.update((k, m))
            for x, y in ((c, b), (b, c), (b, a), (a, b), (d, a), (a, d), (c, d), (d, c)):
                touched.update(owner.get((x, y), []))
            fixed, changed = fixed + 1, True
        if not changed:
            break
    return t, fixed


def _boundary_loops(t: np.ndarray) -> list[list[int]]:
    """Return simple closed loops along open edges, directed to close the surface."""
    directed = {(a, b) for tri in t.tolist() for a, b in zip(tri, tri[1:] + tri[:1])}
    following = {}
    for a, b in directed:
        if (b, a) not in directed:
            following.setdefault(b, []).append(a)
    loops = []
    while following:
        start = min(following)
        loop, node = [], start
        while node in following and len(following[node]) == 1:
            loop.append(node)
            node = following.pop(node)[0]
        if node == start and len(loop) >= 3:
            loops.append(loop)
        elif not loop:
            del following[start]  # Several holes meet at this vertex.
    return loops


def _clip_ears(points: np.ndarray) -> list[tuple[int, int, int]] | None:
    """Triangulate a nearly flat simple polygon. Return None if that fails."""
    normal = np.cross(points, np.roll(points, -1, axis=0)).sum(axis=0)
    if not np.linalg.norm(normal):
        return None
    normal /= np.linalg.norm(normal)
    u = np.cross(normal, np.eye(3)[np.argmin(abs(normal))])
    u /= np.linalg.norm(u)
    xy = np.column_stack([points @ u, points @ np.cross(normal, u)])
    area = lambda a, b, c: (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])  # noqa: E731
    small = SLIVER * float(np.ptp(xy, axis=0).max()) ** 2
    left, ears = list(range(len(points))), []
    while len(left) > 3:
        for i in range(len(left)):
            a, b, c = left[i - 1], left[i], left[(i + 1) % len(left)]
            if area(xy[a], xy[b], xy[c]) <= small:
                continue
            blocked = any(
                min(area(xy[a], xy[b], xy[p]), area(xy[b], xy[c], xy[p]), area(xy[c], xy[a], xy[p]))
                >= -small
                for p in left
                if p not in (a, b, c)
            )
            if not blocked:
                ears.append((a, b, c))
                del left[i]
                break
        else:
            return None
    return ears + [tuple(left)]


def repair_mesh(v: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Weld, remove flat and duplicate triangles, fill holes and fix normals."""
    v, t = np.asarray(v, dtype=float), np.asarray(t, dtype=np.int64)
    notes = []

    # Weld positions that fall in the same cell, or that single precision cannot separate.
    before = len(np.unique(t))
    size = float(np.ptp(v[np.unique(t)], axis=0).max())
    step = max(1e-6 * size, 4e-7 * float(np.abs(v).max()))
    if step > 0:
        # Two shifted grids, so that a pair split by one cell border is joined by the other.
        for shift in (0.0, 0.5):
            _, first, inverse = np.unique(
                np.floor(v / step + shift), axis=0, return_index=True, return_inverse=True
            )
            v, t = v[first], inverse.ravel()[t]
    welded = before - len(np.unique(t))
    if welded:
        notes.append(f"merged {welded} duplicate vertices")

    distinct = (t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 2] != t[:, 0])
    t = t[distinct]
    t = t[~find_duplicates(v, t)]
    removed = len(distinct) - len(t)
    if removed:
        notes.append(f"removed {removed} collapsed or duplicate triangles")
    if not len(t):
        return v, t, notes

    # Consistent directions first, so that hole outlines can be followed.
    flipped, _ = find_flipped(v, t, build_edges(t))
    t[flipped] = t[flipped, ::-1]
    count = int(flipped.sum())

    for loop in _boundary_loops(t):
        cap = _clip_ears(v[loop])
        if cap:
            t = np.vstack([t, np.array(loop)[np.array(cap)]])
            notes.append(
                "filled a hole with %d edges near (%.4g, %.4g, %.4g)"
                % (len(loop), *v[loop].mean(axis=0))
            )

    t, slivers = flip_slivers(v, t)
    if slivers:
        notes.append(f"re-cut {slivers} flat triangles")

    # Closing a hole gives the shell a volume, which settles which side is outside.
    flipped, _ = find_flipped(v, t, build_edges(t))
    t[flipped] = t[flipped, ::-1]
    count += int(flipped.sum())
    if count:
        notes.append("corrected flipped normals")
    return *compact(v, t), notes
