"""The legend of a result in the 3D view. It lies flat in the corner of the view, whatever the view shows.

In a render, the block Drawing only draws the same legend and pins it to the corner of the picture.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import bpy

from . import nodes, result

TICKS, STEPS = 5, 32
_handler = None


@dataclass(frozen=True)
class Legend:
    """What the legend says."""

    title: tuple[str, ...]
    quantity: str
    ticks: tuple[str, ...]  # from the lowest to the highest
    notes: tuple[str, ...]


def shown_result(context):
    """The result to explain: the active object, or else the first one in view."""
    def is_shown(obj) -> bool:
        return obj is not None and result.PART in obj and result.MODIFIER in obj.modifiers and obj.visible_get()

    if is_shown(context.view_layer.objects.active):
        return context.view_layer.objects.active
    return next((obj for obj in context.view_layer.objects if is_shown(obj)), None)


def legend_of(obj, depsgraph) -> Legend | None:
    """The legend of a result, or None if it is switched off."""
    modifier = obj.modifiers[result.MODIFIER]
    if not modifier.show_viewport or not result.get_input(modifier, "Color Bar"):
        return None
    attributes = obj.evaluated_get(depsgraph).data.attributes
    if "moris_scale" not in attributes or not len(attributes["moris_scale"].data):
        return None
    # The nodes know the scale. Their first point is one of the part.
    low, top, warp = attributes["moris_scale"].data[0].vector
    movement = attributes["moris_is_movement"].data[0].value > 0.5
    digits = min(max(2 - math.floor(math.log10(max(top, 1e-3))), 0), 4)
    notes = [f"Movement drawn {warp:.{int(warp % 1 > 0.05)}f} times as large"] if warp > 0 else []
    if "moris_says_share" in attributes and attributes["moris_says_share"].data[0].value > 0.5:
        notes.append(f"Shown at {100 * attributes['moris_share'].data[0].value:.0f}% of the load")
    if "moris_says_design" in attributes:
        number, compliance, percent = attributes["moris_design"].data[0].vector
        stress, volume, _ = attributes["moris_design_more"].data[0].vector
        notes.append(f"{f'Design {number:.0f}' if number > 0.5 else 'Starting shape'}, {volume:.1f} cm³, {percent:.0f}% of the material")
        notes.append(f"Compliance {compliance:.2f} J" + (f", largest stress {stress:.0f} MPa" if stress > 0 else ""))
    if "moris_says_above" in attributes:
        notes.append(f"Colored above {attributes['moris_above'].data[0].value:.{3 * movement}f} {'mm' if movement else 'MPa'}")
    return Legend(
        tuple(result.get_input(modifier, "Title").splitlines()),
        "Movement, mm" if movement else "von Mises stress, MPa",
        tuple(f"{low + (top - low) * tick / (TICKS - 1):.{digits}f}" for tick in range(TICKS)),
        tuple(notes))


@lru_cache(maxsize=8)
def _colors(display: str, view: str, look: str, exposure: float, gamma: float) -> tuple[tuple[float, ...], ...]:
    """The colors of the scale as the 3D view shows them. It changes the colors of the part, so the legend has to follow."""
    colors = [nodes.viridis(step / STEPS) for step in range(STEPS + 1)]
    try:
        import PyOpenColorIO as ocio

        folder = Path(bpy.utils.resource_path("LOCAL")) / "datafiles" / "colormanagement"
        config = ocio.Config.CreateFromFile(str(folder / "config.ocio"))
        transform = ocio.LegacyViewingPipeline()
        transform.setDisplayViewTransform(ocio.DisplayViewTransform(src=ocio.ROLE_SCENE_LINEAR, display=display, view=view))
        if look != "None":
            transform.setLooksOverrideEnabled(True)
            transform.setLooksOverride(look)
        processor = transform.getProcessor(config).getDefaultCPUProcessor()
        gain = 2.0 ** exposure
        return tuple((*(max(c, 0.0) ** (1 / gamma) for c in processor.applyRGB([gain * c for c in color[:3]])), 1.0) for color in colors)
    except Exception:  # noqa: BLE001  a legend in nearly the right colors is better than none
        return tuple((*(1.055 * c ** (1 / 2.4) - 0.055 if c > 0.0031308 else 12.92 * c for c in color[:3]), 1.0) for color in colors)


def _draw() -> None:
    context = bpy.context
    space = context.space_data
    if not space.overlay.show_overlays:
        return
    obj = shown_result(context)
    legend = legend_of(obj, context.evaluated_depsgraph_get()) if obj is not None else None
    if legend is None:
        return
    import blf
    import gpu
    from gpu_extras.batch import batch_for_shader

    scale = context.preferences.system.ui_scale
    line, gap, bar = 18 * scale, 12 * scale, (16 * scale, 190 * scale)
    blf.size(0, 13 * scale)
    text = (*legend.title, legend.quantity, *legend.notes)
    width = max(blf.dimensions(0, words)[0] for words in text) + 2 * gap
    height = bar[1] + line * len(text) + 3.5 * gap
    tools = next((region.width for region in context.area.regions if region.type == "TOOLS" and region.width > 1), 0)
    if width + tools + 2 * gap > context.region.width or height + 2 * gap > context.region.height:
        return  # the view is too small
    left, bottom = tools + gap, gap

    def fill(corners, colors, faces) -> None:
        shader = gpu.shader.from_builtin("SMOOTH_COLOR")
        batch_for_shader(shader, "TRIS", {"pos": corners, "color": colors}, indices=faces).draw(shader)

    def write(words: str, x: float, y: float) -> None:
        blf.position(0, x, y, 0)
        blf.draw(0, words)

    gpu.state.blend_set("ALPHA")
    fill([(left, bottom), (left + width, bottom), (left + width, bottom + height), (left, bottom + height)],
         [(0.09, 0.09, 0.09, 0.85)] * 4, [(0, 1, 2), (0, 2, 3)])
    gpu.state.blend_set("NONE")
    blf.color(0, 0.95, 0.95, 0.95, 1.0)
    x, y = left + gap, bottom + gap
    for words in reversed(legend.notes):
        write(words, x, y)
        y += line
    y += gap / 2
    settings = context.scene.view_settings
    colors = _colors(context.scene.display_settings.display_device, settings.view_transform, settings.look, settings.exposure, settings.gamma)
    fill([(x + side * bar[0], y + bar[1] * step / STEPS) for step in range(STEPS + 1) for side in (0, 1)],
         [color for color in colors for _ in (0, 1)],
         [face for k in range(0, 2 * STEPS, 2) for face in ((k, k + 1, k + 3), (k, k + 3, k + 2))])
    for tick, words in enumerate(legend.ticks):
        write(words, x + bar[0] + 8 * scale, y + bar[1] * tick / (TICKS - 1) - 5 * scale)
    y += bar[1] + gap
    write(legend.quantity, x, y)
    y += line + gap / 2
    for words in reversed(legend.title):
        write(words, x, y)
        y += line


def register() -> None:
    global _handler
    _handler = bpy.types.SpaceView3D.draw_handler_add(_draw, (), "WINDOW", "POST_PIXEL")


def unregister() -> None:
    bpy.types.SpaceView3D.draw_handler_remove(_handler, "WINDOW")
