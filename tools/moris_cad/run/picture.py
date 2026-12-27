"""A picture of a result that explains itself, drawn with numpy and matplotlib only, so it needs no display."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

_UP = np.array([0.0, 0.0, 1.0])
_HEIGHTS = (0.55, -0.55)


@dataclass
class Mark:
    """A place on the part to point at. With a direction, an arrow is drawn, as for a load."""

    text: str
    point: np.ndarray
    normal: np.ndarray  # outward direction of the surface there, not normalized if it is not flat
    direction: np.ndarray | None = None
    others: list[np.ndarray] = field(default_factory=list)  # more places that the text is about


@dataclass
class Skin:
    """Triangles with one value each. ``drawn`` says which of their edges belong to an element."""

    corners: np.ndarray  # (triangles, 3, 3), counterclockwise from outside
    values: np.ndarray
    drawn: np.ndarray  # (triangles, 3), edge i goes from corner i to the next
    marks: list[Mark] = field(default_factory=list)


def choose_view(marks: list[Mark]) -> np.ndarray:
    """The direction towards the viewer, out of eight, from which most loads and then supports are seen."""
    def score(view: np.ndarray) -> float:
        seen = 0.0
        for mark in marks:
            length = np.linalg.norm(mark.normal)
            if length > 0:
                seen += (3.0 if mark.direction is not None else 1.0) * min(float(mark.normal @ view) / length, 0.3)
        return seen + (0.2 if view[2] > 0 else 0.0)

    views = [np.array([x, y, height]) for height in _HEIGHTS for x, y in ((0.62, -1.0), (1.0, 0.62), (-0.62, 1.0), (-1.0, -0.62))]
    return max((view / np.linalg.norm(view) for view in views), key=score)


def _axes(view: np.ndarray) -> np.ndarray:
    """Rows: right, up and towards the viewer."""
    right = np.cross(_UP, view)
    right /= np.linalg.norm(right)
    return np.array([right, np.cross(view, right), view])


def rasterize(skin: Skin, axes: np.ndarray, low: np.ndarray, scale: float, shape: tuple[int, int]
              ) -> tuple[np.ndarray, np.ndarray]:
    """Index of the triangle seen in each pixel, -1 for none, and whether an element edge runs through it."""
    height, width = shape
    depth = np.full(shape, -np.inf)
    owner = np.full(shape, -1, dtype=np.int64)
    edge = np.zeros(shape, dtype=bool)
    turned = skin.corners @ axes.T
    flat = (turned[..., :2] - low) * scale
    area = np.cross(np.c_[flat[:, 1] - flat[:, 0], np.zeros(len(flat))], np.c_[flat[:, 2] - flat[:, 0], np.zeros(len(flat))])[:, 2]
    first = np.maximum(np.floor(flat.min(axis=1)).astype(int), 0)
    last = np.minimum(np.ceil(flat.max(axis=1)).astype(int) + 1, [width, height])
    for index in np.flatnonzero(area > 1e-9):  # The others face away.
        (x0, y0), (x1, y1) = first[index], last[index]
        if x0 >= x1 or y0 >= y1:
            continue
        x, y = np.meshgrid(np.arange(x0, x1) + 0.5, np.arange(y0, y1) + 0.5)
        corners = flat[index]
        # Distance to the three edges in pixels, positive inside. Edge i lies opposite corner i + 2.
        distances, weights = [], []
        for i in range(3):
            (ax, ay), (bx, by) = corners[i], corners[(i + 1) % 3]
            cross = (bx - ax) * (y - ay) - (by - ay) * (x - ax)
            distances.append(cross / max(np.hypot(bx - ax, by - ay), 1e-12))
            weights.append(cross / area[index])
        z = weights[1] * turned[index, 0, 2] + weights[2] * turned[index, 1, 2] + weights[0] * turned[index, 2, 2]
        window = np.s_[y0:y1, x0:x1]
        front = (np.minimum.reduce(weights) >= -1e-9) & (z > depth[window])
        if not front.any():
            continue
        depth[window][front] = z[front]
        owner[window][front] = index
        near = np.zeros_like(front)
        for i in np.flatnonzero(skin.drawn[index]):
            near |= distances[i] < 0.9
        edge[window][front] = near[front]
    return owner, edge


def draw(skin: Skin, path: str | Path, title: str, subtitle: str, caption: str, value_label: str,
         value_range: tuple[float, float] | None = None, view: np.ndarray | None = None) -> None:
    """Save the picture: the part colored by its values, faint element edges, the marks, and a labeled color bar."""
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import colormaps
    from matplotlib import pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    view = choose_view(skin.marks) if view is None else np.asarray(view, float) / np.linalg.norm(view)
    axes = _axes(view)
    plane = (skin.corners @ axes.T)[..., :2].reshape(-1, 2)
    low, high = plane.min(axis=0), plane.max(axis=0)
    margin = 0.13 * (high - low).max()
    low, high = low - margin, high + margin
    span = high - low
    width = 1080 * 2  # Twice the size of the figure, for smooth outlines.
    ratio = min(max(span[1] / span[0], 0.55), 1.15)
    height = 2 * int(width * ratio / 2)
    scale = min(width / span[0], height / span[1])
    low = low - (np.array([width, height]) / scale - span) / 2
    owner, edge = rasterize(skin, axes, low, scale, (height, width))

    known = skin.values[np.isfinite(skin.values)]
    norm = Normalize(*(value_range or (float(known.min()), float(known.max()))))
    normals = np.cross(skin.corners[:, 1] - skin.corners[:, 0], skin.corners[:, 2] - skin.corners[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-300)
    light = view + 0.45 * axes[1] - 0.35 * axes[0]
    shade = 0.62 + 0.38 * np.clip(normals @ (light / np.linalg.norm(light)), 0, 1)
    colors = colormaps["viridis"](norm(np.nan_to_num(skin.values)))[:, :3] * shade[:, None]
    image = np.ones((height, width, 3))
    seen = owner >= 0
    image[seen] = colors[owner[seen]]
    # Where elements are small in the picture, their edges fill much of it. They get fainter there, or they would hide the colors.
    strength = 0.28 * min(1.0, 0.25 * seen.sum() / max(edge.sum(), 1))
    image[edge] = (1 - strength) * image[edge] + strength
    image = image.reshape(height // 2, 2, width // 2, 2, 3).mean(axis=(1, 3))

    lines = title.count("\n") + 1, subtitle.count("\n") + 1, caption.count("\n") + 1
    head, foot = 0.42 * lines[0] + 0.27 * lines[1] + 0.25, 0.95 + 0.27 * lines[2] + 0.1
    size = (6.4, 6.4 * ratio + head + foot)
    figure = plt.figure(figsize=size, dpi=170)
    part = figure.add_axes((0, foot / size[1], 1, 6.4 * ratio / size[1]))
    part.imshow(np.clip(image, 0, 1), origin="lower", extent=(0, width, 0, height), interpolation="antialiased")
    part.set_axis_off()
    figure.text(0.03, 1 - 0.12 / size[1], title, fontsize=17, weight="bold", va="top")
    figure.text(0.03, 1 - (0.2 + 0.36 * lines[0]) / size[1], subtitle, fontsize=12.5, va="top")
    bar = figure.add_axes((0.08, (foot - 0.3) / size[1], 0.84, 0.17 / size[1]))
    above = known.max() > norm.vmax * (1 + 1e-9)
    figure.colorbar(ScalarMappable(norm, "viridis"), cax=bar, orientation="horizontal", extend="max" if above else "neither")
    bar.tick_params(labelsize=12)
    bar.set_xlabel(value_label, fontsize=13)
    figure.text(0.03, (0.27 * lines[2] + 0.08) / size[1], caption, fontsize=12.5, va="top")

    _draw_marks(part, skin.marks, axes, low, scale, seen)
    figure.savefig(path)
    plt.close(figure)


def draw_history(history: list[dict], path: str | Path, title: str, subtitle: str, units: str,
                 full: dict) -> None:
    """Save a chart of the strain energy and the volume of every design. ``full`` has the values of the part as it was."""
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator

    figure, (top, bottom) = plt.subplots(2, 1, figsize=(6.4, 7.4), dpi=170, sharex=True, layout="constrained")
    # The line under the title belongs to the figure, so that it starts at its left border too.
    figure.suptitle(" ", fontsize=17 + 15 * (subtitle.count("\n") + 1))
    figure.text(0.03, 0.985, title, fontsize=17, weight="bold", va="top")
    figure.text(0.03, 0.94, subtitle, fontsize=12.5, va="top")
    steps = range(1, len(history) + 1)
    for axes, key, unit, color, name in ((top, "strain_energy_J", "J", "#c8102e", "Strain energy, J"),
                                         (bottom, "volume", f"{units}³", "#0b5cad", f"Volume of material, {units}³")):
        values = [entry[key] for entry in history]
        axes.plot(steps, values, color=color, lw=2.4, marker="o", ms=4)
        axes.annotate(f"{values[-1]:,.3g} {unit}" if values[-1] < 1000 else f"{values[-1]:,.0f} {unit}", (steps[-1], values[-1]),
                      xytext=(0, 12), textcoords="offset points", ha="right", color=color, fontsize=13, weight="bold")
        axes.axhline(full[key], color="#444444", lw=1.6, ls="--")
        axes.annotate(f"full part: {full[key]:,.3g} {unit}" if full[key] < 1000 else f"full part: {full[key]:,.0f} {unit}",
                      (1, full[key]), xytext=(0, -6), textcoords="offset points", ha="left", va="top", color="#444444", fontsize=12)
        axes.set_ylabel(name, fontsize=13)
        axes.set_ylim(0, 1.12 * max(*values, full[key]) if max(values) < 50 * sorted(values)[len(values) // 2] else 5 * values[0])
        axes.tick_params(labelsize=12)
        axes.yaxis.set_major_formatter(lambda value, _: f"{value:,.0f}" if value >= 1000 else f"{value:g}")
        axes.grid(alpha=0.3)
        axes.spines[["top", "right"]].set_visible(False)
    bottom.set_xlabel("Design number", fontsize=13)
    bottom.xaxis.set_major_locator(MaxNLocator(integer=True))
    figure.savefig(path)
    plt.close(figure)


def _draw_marks(part, marks: list[Mark], axes: np.ndarray, low: np.ndarray, scale: float, seen: np.ndarray) -> None:
    """Loads as red arrows and supports as black dots, with their text beside the part. ``seen`` is where the part is."""
    height, width = seen.shape
    taken = seen.copy()
    box = {"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "none", "alpha": 0.88}
    for mark in marks:
        place = (axes[:2] @ mark.point - low) * scale
        flat = axes[:2] @ mark.direction if mark.direction is not None else np.zeros(2)
        if np.linalg.norm(flat) > 0:
            color, along = "#c8102e", flat / np.linalg.norm(flat)
            # An arrow that pushes ends on the face, and one that pulls begins there, so neither covers the part.
            pushes = mark.direction @ mark.normal < -1e-9 * np.linalg.norm(mark.direction)
            tail, tip = (place - 0.15 * width * along, place) if pushes else (place, place + 0.15 * width * along)
            part.annotate("", xy=tip, xytext=tail, arrowprops={"arrowstyle": "-|>", "color": color, "lw": 3.2, "mutation_scale": 24})
            for step in np.linspace(tail, tip, 40):
                _take(taken, step, np.array([0.02, 0.02]) * width)
            text = _beside(taken, tail if pushes else tip, -along if pushes else along, len(mark.text))
        else:
            hidden = mark.normal @ axes[2] < 0
            color, text = "#1a1a1a", _beside(taken, place, axes[:2] @ mark.normal, len(mark.text))
            for point in [place, *((axes[:2] @ other - low) * scale for other in mark.others)]:
                part.plot(*zip(point, text), color=color, lw=1.4, ls=":" if hidden else "-")
                part.plot(*point, "o", color=color, ms=6, mfc="none" if hidden else color)
        _take(taken, text, _text_size(len(mark.text), width))
        part.text(*text, mark.text, color=color, fontsize=13, weight="bold", ha="center", va="center", bbox=box)
    part.set_xlim(0, width)
    part.set_ylim(0, height)


def _text_size(letters: int, width: int) -> np.ndarray:
    """Half the width and height of a text beside the part, in pixels."""
    return np.array([0.0075 * letters + 0.015, 0.028]) * width


def _take(taken: np.ndarray, middle: np.ndarray, half: np.ndarray) -> None:
    low, high = np.maximum(middle - half, 0).astype(int), np.maximum(middle + half, 0).astype(int)
    taken[low[1]:high[1], low[0]:high[0]] = True


def _beside(taken: np.ndarray, place: np.ndarray, along: np.ndarray, letters: int) -> np.ndarray:
    """The nearest free spot for a text, if possible on the side of ``place`` that ``along`` points to."""
    height, width = taken.shape
    half = _text_size(letters, width)
    preferred = np.arctan2(along[1], along[0])
    best, spot = np.inf, np.clip(place, half, [width, height] - half)
    for turn in np.linspace(-np.pi, np.pi, 24, endpoint=False):
        way = np.array([np.cos(preferred + turn), np.sin(preferred + turn)])
        for distance in np.arange(0.02, 1.0, 0.01) * width:
            middle = place + distance * way
            low, high = (middle - half).astype(int), (middle + half).astype(int)
            if (low >= 0).all() and (high < [width, height]).all() and not taken[low[1]:high[1], low[0]:high[0]].any():
                cost = distance / width + 0.08 * abs(turn)
                if cost < best:
                    best, spot = cost, middle
                break
    return spot
