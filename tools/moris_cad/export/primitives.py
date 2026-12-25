"""Turn an object marked as a primitive into the parameters of `design.json`.

Conventions, where the shared contract leaves room:
- `center` is the middle of the bounding height, also for a cone.
- `axis` is the local +Z axis. For a cone it points from the base to the tip.
- `height` of a capsule includes both round ends.
- `axis` of a plane is its normal. The solid is on the side the normal points away from.
"""

import numpy as np

from . import ExportError
from .checks import signed_volume

KINDS = ("box", "cylinder", "capsule", "cone", "torus", "sphere", "ellipsoid", "plane")
TOLERANCE = 1e-3


def distance(kind: str, params: dict, points: np.ndarray) -> np.ndarray:
    """Signed distance, negative inside. For an ellipsoid it is a close estimate."""
    p = np.asarray(points, dtype=float) - params["center"]
    if kind == "sphere":
        return np.linalg.norm(p, axis=1) - params["radius"]
    if kind in ("box", "ellipsoid"):
        half = np.asarray(params["size"]) / 2
        if kind == "ellipsoid":
            scaled = np.linalg.norm(p / half, axis=1)
            slope = np.linalg.norm(p / half**2, axis=1)
            return scaled * (scaled - 1) / np.maximum(slope, 1e-300)
        q = abs(p) - half
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)

    z = p @ np.asarray(params["axis"])
    if kind == "plane":
        return z
    r = np.sqrt(np.maximum(np.einsum("ij,ij->i", p, p) - z**2, 0))
    if kind == "torus":
        return np.hypot(r - params["major_radius"], z) - params["minor_radius"]
    radius, half = params["radius"], params["height"] / 2
    if kind == "capsule":
        return np.hypot(r, np.maximum(abs(z) - (half - radius), 0)) - radius
    if kind == "cylinder":
        q = np.column_stack([r - radius, abs(z) - half])
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
    if kind == "cone":
        base = np.hypot(np.maximum(r - radius, 0), z + half)
        along = np.clip(((radius - r) * radius + (z + half) * 2 * half), 0, None)
        along = np.minimum(along / (radius**2 + 4 * half**2), 1)
        slant = np.hypot(r - radius * (1 - along), z + half - 2 * half * along)
        inside = (abs(z) <= half) & (r <= radius * (half - z) / (2 * half))
        return np.where(inside, -1, 1) * np.minimum(base, slant)
    raise ValueError(f"unknown primitive kind '{kind}'")


def _expected_volume(kind: str, params: dict, points: np.ndarray) -> float | None:
    """Volume of a faceted box, cylinder or cone, or None for the other kinds.

    All corners of a gear or a wedge can lie on a cylinder or a box, so for these kinds
    the position of the corners is not enough.
    """
    if kind == "box":
        return float(np.prod(params["size"]))
    if kind not in ("cylinder", "cone"):
        return None
    xy = points[:, :2] - params["center"][:2]
    rim = xy[np.hypot(*xy.T) > (1 - TOLERANCE) * params["radius"]]
    angles = np.sort(np.arctan2(rim[:, 1], rim[:, 0]))
    sides = int((np.diff(angles, append=angles[0] + 2 * np.pi) > 1e-4).sum())
    area = sides / 2 * np.sin(2 * np.pi / max(sides, 1)) * params["radius"] ** 2
    return float(area * params["height"] / (3 if kind == "cone" else 1))


def fit(
    name: str,
    kind: str,
    local: np.ndarray,
    matrix: np.ndarray,
    triangles: np.ndarray | None = None,
) -> dict:
    """Return the parameters of the primitive that a mesh or empty stands for.

    `local` holds the object's vertices in its own axes, and `matrix` (4x4) takes them to
    export coordinates. Raises `ExportError` when the vertices do not lie on the primitive, or
    when the volume that `triangles` enclose is wrong for it.
    """
    linear, offset = matrix[:3, :3], matrix[:3, 3]
    scale = np.linalg.norm(linear, axis=0)
    if scale.min() <= 1e-9 * scale.max():
        raise ExportError(f"'{name}' has a scale of zero on one axis")
    axes = linear / scale
    if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-5):
        raise ExportError(
            f"'{name}' is sheared, so it is not a {kind}. Apply its scale in Blender, "
            "or set moris_kind to 'mesh'"
        )

    if kind == "plane":
        points = local @ linear.T + offset
        params = {"center": points.mean(axis=0), "axis": axes[:, 2]}
        size = max(float(np.ptp(points, axis=0).max()), 1e-300)
        error = float(abs(distance(kind, params, points)).max())
        return _finish(name, kind, params, error, size)

    p = local * scale  # Real lengths, still along the object's own axes.
    low, high = p.min(axis=0), p.max(axis=0)
    size, middle = high - low, (low + high) / 2
    if kind in ("box", "ellipsoid"):
        # The contract has no orientation for these two, so only quarter turns can be exported.
        turn = np.round(axes)
        if not np.allclose(axes, turn, atol=1e-5):
            raise ExportError(
                f"'{name}' is a rotated {kind}, and design.json can only describe one that "
                "is lined up with the world axes. Set moris_kind to 'mesh' to export its surface"
            )
        params = {"center": middle, "size": size}
    else:
        # The mean is the true axis position for any regular ring, whatever its vertex count.
        middle[:2] = p[:, :2].mean(axis=0)
        r = np.linalg.norm(p[:, :2] - middle[:2], axis=1)
        params = {"center": middle}
        if kind == "sphere":
            middle[2] = p[:, 2].mean()
            params["radius"] = np.linalg.norm(p - middle, axis=1).max()
        elif kind == "torus":
            params |= {
                "axis": np.array([0, 0, 1.0]),
                "major_radius": (r.max() + r.min()) / 2,
                "minor_radius": (r.max() - r.min()) / 2,
            }
        else:
            params |= {"axis": np.array([0, 0, 1.0]), "radius": r.max(), "height": size[2]}
            if kind == "cone" and r[p[:, 2] > middle[2]].size and not np.isclose(
                r[np.argmax(p[:, 2])], 0, atol=TOLERANCE * size.max()
            ):
                raise ExportError(
                    f"'{name}' has no tip at its local +Z end, so it is not a cone. "
                    "Set moris_kind to 'mesh'"
                )
    if size.min() <= 0:
        raise ExportError(f"'{name}' is flat, so it is not a {kind}")
    error = float(abs(distance(kind, params, p)).max())
    expected = _expected_volume(kind, params, p)
    if triangles is not None and expected is not None:
        if abs(abs(signed_volume(p, triangles)) - expected) > 0.01 * expected:
            raise ExportError(
                f"'{name}' is marked as a {kind}, but it does not have the volume of one. "
                "Set moris_kind to 'mesh'"
            )

    params["center"] = axes @ params["center"] + offset
    if "axis" in params:
        params["axis"] = axes[:, 2]
    if "size" in params:
        params["size"] = abs(turn) @ params["size"]
    return _finish(name, kind, params, error, float(size.max()))


def _finish(name: str, kind: str, params: dict, error: float, size: float) -> dict:
    if error > TOLERANCE * size:
        raise ExportError(
            f"'{name}' is marked as a {kind}, but its surface is up to {error:.3g} away from "
            "one. Set moris_kind to 'mesh', or remove the edits and modifiers that change it"
        )
    # Clear rounding noise such as 6e-17, relative to the size of the object.
    clean = lambda x, unit: float(f"{0.0 if abs(x) < 1e-7 * unit else x:.9g}")  # noqa: E731
    return {
        key: [clean(x, 1.0 if key == "axis" else size) for x in value]
        if np.ndim(value)
        else clean(value, size)
        for key, value in params.items()
    }
