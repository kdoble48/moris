"""The Moris tab in the sidebar of the 3D view, the menu in the node editor, and the preferences."""

from __future__ import annotations

import textwrap
from pathlib import Path

import bpy

from . import deck, nodes, ops, read, result, run


class MorisPreferences(bpy.types.AddonPreferences):
    bl_idname = __package__

    python: bpy.props.StringProperty(name="Python", subtype="FILE_PATH", default="python3",
                                     description="Python 3.13 with the packages of tools/moris_cad/addon/requirements.txt")
    folder: bpy.props.StringProperty(name="Moris Folder", subtype="DIR_PATH",
                                     description="A Moris checkout. Empty if the add-on is linked from one")
    where: bpy.props.EnumProperty(name="Moris Runs", default="program", items=(
        ("program", "On This Computer", "A Moris that was built here"),
        ("docker", "In Docker", "The Moris container"),
        ("wsl", "In Docker inside WSL", "The Moris container, from Blender for Windows")))
    program: bpy.props.StringProperty(name="Program", default="moris", description="How to start Moris")
    image: bpy.props.StringProperty(name="Image", default="moris:hot", description="Name of the Docker image")
    distribution: bpy.props.StringProperty(name="Distribution", description="Name of the WSL distribution. Empty for the default one")
    processes: bpy.props.IntProperty(name="Processes", default=1, min=1, soft_max=16)

    def tools(self) -> Path | None:
        """The folder ``tools`` of the checkout."""
        if not self.folder:
            return run.tools_folder()
        folder = Path(bpy.path.abspath(self.folder)) / "tools"
        return folder if (folder / "moris_cad/addon/worker.py").is_file() else None

    def worker_options(self) -> list[str]:
        options = ["--where", self.where, "--processes", str(self.processes)]
        if self.where == "program":
            return [*options, "--program", self.program]
        return [*options, "--image", self.image, *(["--distribution", self.distribution] if self.distribution else [])]

    def draw(self, context):
        layout = self.layout
        layout.use_property_split = True
        layout.prop(self, "python")
        if self.folder or run.tools_folder() is None:
            layout.prop(self, "folder")
            if self.tools() is None:
                layout.label(text="This is not a Moris checkout of the develop branch", icon="ERROR")
        layout.prop(self, "where")
        if self.where == "program":
            layout.prop(self, "program")
        else:
            layout.prop(self, "image")
        if self.where == "wsl":
            layout.prop(self, "distribution")
        layout.prop(self, "processes")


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
        layout, active = self.layout, context.active_object
        part = ops.part_of(active)
        if part is None or part.type != "MESH":
            _lines(layout, "Select the part, or start from the example.", "INFO")
            self._start(layout, context, None)
            return
        layout.label(text=part.name, icon="MESH_DATA")
        if not read.is_set_up(part):
            self._start(layout, context, part)
            return
        _lines(layout, "Loads, supports, material and grid are in the nodes of this part.", "GEOMETRY_NODES")
        if deck.tree_of(active, shown=False) is not None:
            shown = deck.tree_of(active) is not None
            layout.operator("moris.deck", text="Hide Input Deck" if shown else "Show Input Deck", icon="TEXT")
        if part.mode == "EDIT":
            self._marks(layout)
        self._run(layout, context, part)
        self._shown(layout, active, part)
        self._result(layout, context, part)

    def _start(self, layout, context, part) -> None:
        if part is not None:
            layout.operator("moris.add_nodes", icon="GEOMETRY_NODES")
        layout.operator("moris.add_example", icon="MESH_CUBE")
        if not read.in_mm(context.scene):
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

    def _run(self, layout, context, part) -> None:
        current = ops.CURRENT
        seen = ops.look(context, part)
        if seen is not None:
            box = layout.box()
            box.label(text=f"Only {part.name} is solved:" if seen.fingerprint else f"{part.name} cannot be solved yet:")
            for line in seen.lines:
                _lines(box, line)
        row = layout.row()
        row.scale_y = 1.5
        if current is not None and current.busy:
            row.operator("moris.stop", icon="CANCEL")
            layout.label(text=f"{current.stage}, {current.seconds:.0f} s", icon="SORTTIME")
            return
        row.operator("moris.run", icon="PLAY")
        if read.has_node(part, "Optimize"):
            row.operator("moris.run", text="Optimize", icon="MOD_REMESH").optimize = True
        layout.operator("moris.write", icon="FILE_TICK")
        if current is not None and current.error:
            _lines(layout, current.error, "ERROR")
        if current is not None and current.folder == ops.run_folder(part):
            for warning in current.warnings:
                _lines(layout, warning, "ERROR")

    def _shown(self, layout, active, part) -> None:
        """One button for the part and each of its results."""
        roles = [("part", "Part"), *((role, text) for role, text in (
            (result.RESULT, "Result"), (result.DESIGNS, "Designs"), (result.OPTIMIZED, "Optimized")) if result.find(part, role))]
        if len(roles) < 2:
            return
        row = layout.row(align=True)
        for role, text in roles:
            row.operator("moris.show", text=text, depress=active == (part if role == "part" else result.find(part, role))).role = role
        if active is not None and active.get(result.ROLE) == result.DESIGNS:
            _lines(layout, "The modifier Moris Designs has the number of the design. Play shows one per frame.", "INFO")

    def _result(self, layout, context, part) -> None:
        report = result.report_of(part)
        if report is None:
            return
        reports = [report, *([report["optimized"]] if "optimized" in report else [])]
        box = layout.box()
        if ops.is_outdated(context, part, result.find(part, result.RESULT)):
            _lines(box, "The part has changed since this result.", "ERROR")
        box.label(text=result.describe_loads(report["regions"]))
        column = box.column(align=True)
        rows = [] if len(reports) == 1 else [("", ["Part", "Optimized"])]
        rows += [(name, [f"{result.number(entry[key])} {unit}" for entry in reports]) for name, key, unit in (
            ("Stress", "largest_stress_MPa", "MPa"), ("Movement", "largest_displacement_mm", "mm"),
            ("Compliance", "compliance_J", "J"), ("Volume", "volume_mm3", "mm³"), ("Cell size", "cell_size_mm", "mm"),
            ("Run time", "seconds", "s"))]
        for name, values in rows:
            row = column.split(factor=0.36)
            row.label(text=name)
            for value in values:
                row.label(text=value)
        if len(reports) == 2:
            shape = reports[1]
            _lines(box, f"{shape['designs']} designs in {result.number(shape['seconds_optimization'])} s")
            for reason in shape["unfinished"]:
                _lines(box, f"Do not use this shape: {reason}", "ERROR")


class MORIS_MT_nodes(bpy.types.Menu):
    bl_label = "Moris"
    bl_idname = "MORIS_MT_nodes"

    def draw(self, context):
        for name in nodes.GROUPS:
            self.layout.operator("moris.add_group", text=name).name = name


def add_menu(self, context) -> None:
    if context.space_data.tree_type == "GeometryNodeTree":
        self.layout.menu("MORIS_MT_nodes")


CLASSES = (MorisPreferences, MORIS_PT_panel, MORIS_MT_nodes)
