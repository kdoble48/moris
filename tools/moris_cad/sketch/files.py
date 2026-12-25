"""Files that Moris, `design.json` and people read."""

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from .errors import SketchError
from .model import Sketch
from .profile import Profile, _segment, drawing_size
from .solid import Mesh


def _write_obj(path: str | Path, vertices: np.ndarray, faces: np.ndarray) -> None:
    """The only OBJ dialect the Moris loader reads: single spaces, no comments.

    It decides between 2D and 3D by counting spaces, and it reads coordinates in
    single precision, so vertices that would merge there are refused here.
    """
    vertices = np.asarray(vertices, dtype=float)
    if len(np.unique(vertices.astype(np.float32), axis=0)) != len(
        np.unique(vertices, axis=0)
    ):
        raise SketchError(
            "Some details are too small for Moris, which reads coordinates in single "
            "precision. Move the sketch closer to the origin or use a coarser tolerance."
        )
    lines = ["v " + " ".join(repr(float(c) + 0.0) for c in vertex) for vertex in vertices]
    lines += ["f " + " ".join(str(int(i) + 1) for i in face) for face in faces]
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")


def write_mesh_obj(path: str | Path, mesh: Mesh) -> None:
    _write_obj(path, mesh.vertices, mesh.triangles)


def write_outline_obj(path: str | Path, profile: Profile) -> dict[str, list[int]]:
    """Write a 2D OBJ of line segments and return the segments of each entity.

    Outer loops run counter-clockwise, like `projects/GEN/SDF/test/data/rhombus.obj`,
    and holes run clockwise, so material is always on the left.
    """
    edges, faces, offset = [], {}, 0
    for loop in profile.loops:
        count = len(loop.points)
        for i in range(count):
            faces.setdefault(loop.edges[i], []).append(len(edges))
            edges.append((offset + i, offset + (i + 1) % count))
        offset += count
    _write_obj(path, np.vstack([loop.points for loop in profile.loops]), np.array(edges))
    return faces


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def write_svg(path: str | Path, sketch: Sketch, profile: Profile | None = None) -> None:
    """A picture of the sketch: filled material, outlines, dashed guides, point names."""
    size = drawing_size(sketch)
    scale, margin = 640 / size, 50
    shapes: list[tuple[np.ndarray, bool, bool]] = []
    for entity in sketch.entities.values():
        if entity.kind == "circle":
            angles = np.linspace(0, 2 * math.pi, 65)[:-1]
            points = np.array(sketch.points[entity.points[0]]) + entity.radius * np.column_stack(
                (np.cos(angles), np.sin(angles))
            )
            shapes.append((points, True, entity.construction))
            continue
        ends = [np.array(sketch.points[name]) for name in entity.points[-2:]]
        points = np.vstack((_segment(sketch, entity, *ends).points(size / 1000), ends[1]))
        shapes.append((points, False, entity.construction))
    names = list(sketch.points)
    corners = np.vstack([np.array(list(sketch.points.values()))] + [s[0] for s in shapes])
    low, high = corners.min(axis=0), corners.max(axis=0)

    def place(points: np.ndarray) -> np.ndarray:
        return np.column_stack(
            ((points[:, 0] - low[0]) * scale + margin, (high[1] - points[:, 1]) * scale + margin)
        )

    def trace(points: np.ndarray, closed: bool) -> str:
        text = "M" + " L".join(f"{x:.2f} {y:.2f}" for x, y in place(points))
        return text + ("Z" if closed else "")

    width, height = (high - low) * scale + 2 * margin
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width:.0f} {height:.0f}" '
        f'width="{width:.0f}" height="{height:.0f}" font-family="sans-serif" font-size="14">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]
    if profile is not None:
        filled = "".join(trace(loop.points, True) for loop in profile.loops)
        parts.append(f'<path d="{filled}" fill="#cfe0f3" fill-rule="evenodd"/>')
    for points, closed, construction in shapes:
        style = 'stroke="#999" stroke-dasharray="6 4"' if construction else 'stroke="#1f4e85"'
        parts.append(f'<path d="{trace(points, closed)}" fill="none" stroke-width="2" {style}/>')
    for name, (x, y) in zip(names, place(np.array(list(sketch.points.values())))):
        label = name.replace("&", "&amp;").replace("<", "&lt;")
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="#c0392b"/>')
        parts.append(f'<text x="{x + 6:.2f}" y="{y - 6:.2f}" fill="#333">{label}</text>')
    Path(path).write_text("\n".join(parts) + "\n</svg>\n", encoding="utf-8")
