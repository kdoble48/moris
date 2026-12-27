"""The Moris tab in the sidebar of the 3D view, and the menu in the node editor."""

from __future__ import annotations

import textwrap

import bpy

from . import nodes, read


def _lines(layout, text: str, icon: str = "NONE", width: int = 38) -> None:
    """Labels do not wrap by themselves."""
    column = layout.column(align=True)
    for paragraph in text.splitlines():
        for line in textwrap.wrap(paragraph, width):
            column.label(text=line, icon=icon)
            icon = "BLANK1" if icon != "NONE" else icon


class MORIS_PT_panel(bpy.types.Panel):
    bl_label = "Moris"
    bl_idname = "MORIS_PT_panel"
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = "Moris"

    def draw(self, context):
        layout, part = self.layout, context.active_object
        if part is None or part.type != "MESH":
            _lines(layout, "Select the part, or start from the example.", "INFO")
            self._start(layout, context, None)
            return
        layout.label(text=part.name, icon="MESH_DATA")
        if not read.is_set_up(part):
            self._start(layout, context, part)
            return
        _lines(layout, "Loads, supports, material and grid are in the nodes of this part.", "GEOMETRY_NODES")
        if part.mode == "EDIT":
            self._marks(layout)
        layout.operator("moris.write", icon="FILE_TICK")

    def _start(self, layout, context, part) -> None:
        if part is not None:
            layout.operator("moris.add_nodes", icon="GEOMETRY_NODES")
        layout.operator("moris.add_example", icon="MESH_CUBE")
        if read.scene_to_mm(context.scene) != 1.0:
            layout.operator("moris.use_mm", icon="DRIVER_DISTANCE")

    def _marks(self, layout) -> None:
        box = layout.box()
        box.label(text="Mark the selected faces as")
        for name in ("support", "load"):
            row = box.row(align=True)
            row.operator("moris.mark_faces", text=name.title()).name = name
            clear = row.operator("moris.mark_faces", text="", icon="X")
            clear.name, clear.clear = name, True
        _lines(box, "Moris Pick Marked finds them by this name.")


class MORIS_MT_nodes(bpy.types.Menu):
    bl_label = "Moris"
    bl_idname = "MORIS_MT_nodes"

    def draw(self, context):
        for name in nodes.GROUPS:
            self.layout.operator("moris.add_group", text=name).name = name


def add_menu(self, context) -> None:
    if context.space_data.tree_type == "GeometryNodeTree":
        self.layout.menu("MORIS_MT_nodes")


CLASSES = (MORIS_PT_panel, MORIS_MT_nodes)
