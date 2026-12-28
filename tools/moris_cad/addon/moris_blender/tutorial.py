"""Interactive tutorials with the example parts. Each step watches the scene, and the next one opens once it is done.

Each has a scene of its own and they share a workspace, so nothing of the user's file changes. The state is on the scene, so it is saved
with the file. To add a step, add a `Step` to the steps of a `Course`.
"""

from __future__ import annotations

import json
import time
import traceback
from collections.abc import Callable
from dataclasses import dataclass, replace

import bpy
from mathutils import Euler, Vector

from . import deck, nodes, ops, outcome, read, result, starter
from .panel import lines

NAME = "Moris Tutorial"  # of the workspace
_STATE = "moris_tutorial"  # on the scene: the course, the step, what it started from, what the last one showed, and where the user came from
END = "end"
_SETTLED = 0.8  # seconds without a change before a step counts as done, so that nobody is interrupted while dragging a value


class Lesson:
    """The part of a tutorial and its result, with short ways to their values. Lengths are in mm."""

    def __init__(self, scene):
        self.scene = scene
        self.course = COURSES.get(state_of(scene).get("course"), COURSES["bracket"])
        self.part = next((obj for obj in scene.objects if self.course.is_about(obj)), None)
        self.shown = next((obj for obj in scene.objects if self.part is not None and obj.get(result.PART) == self.part
                           and result.MODIFIER in obj.modifiers), None)

    def tree(self, on: str):
        """The nodes of the part or of its result."""
        obj, name = (self.part, starter.MODIFIER) if on == "part" else (self.shown, result.MODIFIER)
        return obj.modifiers[name].node_group if obj is not None else None

    def block(self, name: str, on: str = "part"):
        tree = self.tree(on)
        return (starter if on == "part" else outcome).blocks_of(tree).get(name) if tree is not None else None

    def value(self, name: str, block: str = "", on: str = "part"):
        """An input of a block, or of the modifier of the part. None if it is not there."""
        if not block:
            found = result.get_input(self.part.modifiers[starter.MODIFIER], name) if self.part is not None else None
            return list(found) if hasattr(found, "__len__") else found
        node = self.block(block, on)
        return node.inputs[name].default_value if node is not None and name in node.inputs else None

    def set(self, name: str, value, block: str = "", on: str = "part") -> None:
        if not block:
            result.set_input(self.part.modifiers[starter.MODIFIER], name, value)
        elif (node := self.block(block, on)) is not None:
            node.inputs[name].default_value = value
        (self.part if on == "part" else self.shown).update_tag()

    def mm(self, length: float) -> float:
        """A length in mm in the unit of the scene."""
        return length / read.scene_to_mm(self.scene)

    def clicked(self) -> str | None:
        """The name of the active node of the part."""
        tree = self.tree("part")
        return tree.nodes.active.name if tree is not None and tree.nodes.active is not None else None

    def report(self) -> dict | None:
        """What Moris said about the part as it is now. None while there is no such result."""
        if self.shown is None or (ops.CURRENT is not None and ops.CURRENT.busy) or ops.is_outdated(bpy.context, self.part, self.shown):
            return None
        return result.report_of(self.shown)

    def totals(self) -> dict | None:
        """The values of the last result, also if it is older than the part."""
        report = result.report_of(self.shown)
        return {name: report.get(name) for name in _TOTALS} if report is not None else None


_TOTALS = ("largest_displacement_mm", "volume_mm3", "largest_stress_MPa", "cell_size_mm", "seconds")


def missing(lesson: Lesson, step: Step) -> str:
    """Why a step can't be done, if the user has deleted what it is about. Empty if everything is there."""
    if step.on == "result" and result.report_of(lesson.shown) is None:
        return "The result is gone. Go Back to solve the part again, or Skip this step."
    if step.node and step.node not in getattr(lesson.tree(step.on), "nodes", ()):
        return f"The block {step.node.removeprefix('Result ')} is gone. Bring it back with Ctrl Z, or Start Over."
    return ""


@dataclass(frozen=True)
class Step:
    key: str
    title: str
    task: str
    learned: Callable[[Lesson, object], str]  # what to see once it is done, from what the step started with
    watch: Callable[[Lesson], object]  # a value that the user changes. None as long as there is none
    done: Callable[[object, object], bool] = lambda now, before: now != before
    before: Callable[[Lesson], object] | None = None  # what the step starts from, if not the value that it watches
    do: Callable[[Lesson], None] | None = None  # does it for the user. None if the step is a single click in the panel
    on: str = "part"  # which nodes it is about: those of the part, or of its result
    node: str = ""  # the node to bring into view
    click: bool = False  # the user has to click the node, so it is not selected
    confirm: str = ""  # for a step without anything to change: what the button for the next one says


@dataclass(frozen=True)
class Course:
    """A tutorial about one of the example parts."""

    title: str
    description: str
    part: str  # what the texts call it
    inputs: frozenset[str]  # of the modifier, by which its part is known
    steps: tuple[Step, ...]
    view: tuple[float, float, float]  # how the 3D view is turned to the part
    number: int  # Blender keeps it in the menu

    def step(self, key: str) -> Step | None:
        return next((step for step in self.steps if step.key == key), None)

    def is_about(self, obj) -> bool:
        modifier = obj.modifiers.get(starter.MODIFIER)
        if modifier is None or modifier.type != "NODES" or modifier.node_group is None:
            return False
        return self.inputs <= {item.name for item in modifier.node_group.interface.items_tree}


def _shading(lesson: Lesson) -> str | None:
    """How the 3D view draws. Only two of the ways show the colors of a result."""
    return next((area.spaces.active.shading.type for area, _ in _areas(lesson.scene, "VIEW_3D")), None)


def _shade(lesson: Lesson, kind: str) -> None:
    for area, _ in _areas(lesson.scene, "VIEW_3D"):
        area.spaces.active.shading.type = kind


def _solved(lesson: Lesson, _) -> str:
    report = lesson.report()
    return f"Moris took {result.number(report['seconds'])} s. What you see now is the result, an object of its own with nodes of its own."


def _change(lesson: Lesson, before, name: str) -> str:
    """How a value differs between the last result and the one before it."""
    now = result.number(lesson.totals()[name])
    return f"from {result.number(before[name])} to {now}" if before else f"to {now}"


def _solved_again(lesson: Lesson, before) -> str:
    movement, volume = _change(lesson, before, "largest_displacement_mm"), _change(lesson, before, "volume_mm3")
    return f"The largest movement went {movement} mm. The price is material: it went {volume} mm³."


def _new_force(lesson: Lesson, _) -> str:
    seen = ops.look(bpy.context, lesson.part)
    if seen is None:
        return "It is the total over all orange faces together."
    if not seen.fingerprint:
        return f"The force is set, but the part can't be solved as it is: {seen.lines[0]}"
    return f"{seen.lines[1]}. It is the total over all orange faces together."


def _chosen_material(lesson: Lesson, _) -> str:
    name = lesson.value("Material", "Material")
    modulus = nodes.MATERIALS[name][0] if name in nodes.MATERIALS else lesson.value("Young's Modulus", "Material")
    return f"{name}: Young's modulus {modulus:g} GPa. Aluminum has {nodes.MATERIALS['Aluminum'][0]:g} GPa. The larger it is, the less the part moves."


_BRACKET = (
    Step("part", "Add the part", "Click Add Example Bracket, below.",
         lambda lesson, _: "An L bracket, 80 mm long. Red: held at its two bolt holes. Orange: pushed down at the end.",
         lambda lesson: lesson.part.name if lesson.part is not None else None, lambda now, before: now is not None),
    Step("blocks", "Find its setup", "The nodes in the middle are all that Moris needs to know, one block for each step. Click the block Supports.",
         lambda lesson, _: "This block picks the walls of the two bolt holes and holds them in X, Y and Z.",
         Lesson.clicked, lambda now, before: now == "Supports", do=lambda lesson: None, node="Supports", click=True),
    Step("length", "Change the shape", "At the far right, under the wrench, set Length to 100 mm.",
         lambda lesson, _: "The foot is longer, and the load went along with its end. The nodes pick the faces again after each change.",
         lambda lesson: lesson.value("Length"), do=lambda lesson: lesson.set("Length", lesson.mm(100.0))),
    Step("loose", "Make a mistake", "On the block Supports, turn off Hold Y.",
         lambda lesson, _: "The texts beside the blocks now say OUT OF DATE: nothing stops the part from sliding along Y, so Moris can't solve it.",
         lambda lesson: lesson.value("Hold Y", "Supports"), lambda now, before: now is False,
         do=lambda lesson: lesson.set("Hold Y", False, "Supports"), node="Supports"),
    Step("held", "Repair it", "Turn Hold Y on again.",
         lambda lesson, _: "The part is held in all directions again, so it can be solved.",
         lambda lesson: lesson.value("Hold Y", "Supports"), lambda now, before: now is True,
         do=lambda lesson: lesson.set("Hold Y", True, "Supports"), node="Supports"),
    Step("force", "Change the load", "At the far right, set the Z value of Force to -1500. It is in N, and minus means down.",
         _new_force, lambda lesson: lesson.value("Force"), lambda now, before: now != before and any(now),
         do=lambda lesson: lesson.set("Force", (0.0, 0.0, -1500.0)), node="Loads"),
    Step("deck", "Read the input deck", "The text beside Loads is what this block writes into the Moris input deck. Find your force in it.",
         lambda lesson, _: "Each block has such a text. It only shows the deck, so change the block and not the text.",
         lambda lesson: None, do=lambda lesson: None, confirm="Found It", node="Loads"),
    Step("material", "Choose the material", "On the block Material, choose Steel.", _chosen_material,
         lambda lesson: lesson.value("Material", "Material"), do=lambda lesson: lesson.set("Material", "Steel", "Material"), node="Material"),
    Step("cells", "See the grid", "On the block Drawing only, turn on Show Cells.",
         lambda lesson, _: "Moris cuts the part out of this grid. So no mesh has to be fitted to the part, whatever its shape is.",
         lambda lesson: lesson.value("Show Cells", "Drawing only"), lambda now, before: now is True,
         do=lambda lesson: lesson.set("Show Cells", True, "Drawing only"), node="Drawing only"),
    Step("size", "Set the cell size", "On the block Grid, set Cell Size to 3 mm.",
         lambda lesson, _: "Larger cells solve faster and are less exact. They are fine for a first look.",
         lambda lesson: lesson.value("Cell Size", "Grid"), do=lambda lesson: lesson.set("Cell Size", lesson.mm(3.0), "Grid"), node="Grid"),
    Step("solve", "Solve it", "Click Solve This Part, below. Blender stays usable while Moris runs.", _solved,
         Lesson.report, lambda now, before: now is not None),
    Step("colors", "Show the colors", "With the mouse over the 3D view, press Z and choose Material Preview.",
         lambda lesson, _: f"The colors are the stress. Yellow is the largest, {result.number(result.report_of(lesson.shown)['largest_stress_MPa'])} MPa. "
                           "The scale is in the corner. Blender needs a moment the first time.",
         _shading, lambda now, before: now in ("MATERIAL", "RENDERED"),
         do=lambda lesson: _shade(lesson, "MATERIAL"), on="result"),
    Step("movement", "Show the movement", "These nodes belong to the result. On the block Colors, set Show to Movement.",
         lambda lesson, _: "The scale in the corner of the 3D view is in mm now. The held end stays, and the free end moves most.",
         lambda lesson: lesson.value("Show", "Colors", "result"), do=lambda lesson: lesson.set("Show", "Movement", "Colors", "result"),
         on="result", node="Result Colors"),
    Step("exaggerate", "Make it visible", "On the block Movement, set Exaggerate to 20.",
         lambda lesson, _: f"The part is drawn with {lesson.value('Exaggerate', 'Movement', 'result'):g} times its real movement. The scale says so too.",
         lambda lesson: lesson.value("Exaggerate", "Movement", "result"), lambda now, before: now != before and now > 0,
         do=lambda lesson: lesson.set("Exaggerate", 20.0, "Movement", "result"), on="result", node="Result Movement"),
    Step("back", "Go back to the part", "Click Show Part, below.",
         lambda lesson, _: "The part and its result are two objects. This button swaps them.",
         lambda lesson: lesson.part is not None and lesson.part.visible_get(), lambda now, before: now is True, on="result"),
    Step("thicker", "Make it stiffer", "At the far right, set Thickness to 14 mm.",
         lambda lesson, _: "Below it says that the part has changed since its result. The old values stay until you solve again.",
         lambda lesson: lesson.value("Thickness"), do=lambda lesson: lesson.set("Thickness", lesson.mm(14.0))),
    Step("again", "Solve it again", "Click Solve This Part once more. The result keeps its settings.", _solved_again,
         Lesson.report, lambda now, before: now is not None, before=Lesson.totals),
)
_IN_COMMON = {step.key: step for step in _BRACKET}


def _same_stress(lesson: Lesson, before) -> str:
    return (f"The largest stress went {_change(lesson, before, 'largest_stress_MPa')} MPa, "
            f"but the largest movement only {_change(lesson, before, 'largest_displacement_mm')} mm.")


def _settled(lesson: Lesson, before) -> str:
    return (f"The largest stress went {_change(lesson, before, 'largest_stress_MPa')} MPa. Halve the cells until it hardly changes, "
            f"and then trust it. Moris took {result.number(lesson.totals()['seconds'])} s.")


def _lighter(lesson: Lesson, before) -> str:
    return (f"The volume went {_change(lesson, before, 'volume_mm3')} mm³, the largest movement {_change(lesson, before, 'largest_displacement_mm')} mm "
            f"and the largest stress {_change(lesson, before, 'largest_stress_MPa')} MPa.")


def _as_solid(lesson: Lesson, before) -> str:
    return (f"The largest movement went {_change(lesson, before, 'largest_displacement_mm')} mm, and the time {_change(lesson, before, 'seconds')} s. "
            "So use 2D to try shapes, and 3D for what is not flat.")


def _plate_grid(lesson: Lesson, flat: bool, cell: float) -> None:
    lesson.set("Solve in 2D", flat, "Grid")
    lesson.set("Cell Size", lesson.mm(cell), "Grid")


_PLATE = (
    Step("part", "Add the plate", "Click Add Example Plate (2D), below.",
         lambda lesson, _: "An aluminum plate, 120 x 50 x 6 mm. Red: held at two bolt holes. Orange: pulled down at the third one.",
         lambda lesson: lesson.part.name if lesson.part is not None else None, lambda now, before: now is not None),
    Step("grid", "Find what makes it 2D", "The nodes in the middle are all that Moris needs to know. Click the block Grid.",
         lambda lesson, _: "Solve in 2D is on. Moris then solves only the outline of the plate, in flat cells, and counts the thickness in. "
                           "That fits a flat plate that is loaded along itself.",
         Lesson.clicked, lambda now, before: now == "Grid", do=lambda lesson: None, node="Grid", click=True),
    replace(_IN_COMMON["solve"], task="Click Solve This Part, below. It takes a few seconds."),
    _IN_COMMON["colors"],
    Step("where", "Find the largest stress", "Zoom in on the holes with the mouse wheel, and find the yellow spots.",
         lambda lesson, _: "They are on the edges of the two held holes. The stress changes a lot within a few mm there, and large cells miss some of it.",
         lambda lesson: None, do=lambda lesson: None, on="result", confirm="Found Them"),
    Step("cells", "Use smaller cells", "Is that stress exact? Try it: on the block Grid, set Cell Size to 1 mm.",
         lambda lesson, _: "In 2D, half the cell size makes 4 times as many cells. In 3D it makes 8 times as many.",
         lambda lesson: lesson.value("Cell Size", "Grid"), do=lambda lesson: lesson.set("Cell Size", lesson.mm(1.0), "Grid"), node="Grid"),
    Step("again", "Solve it again", "Click Solve This Part once more.", _same_stress,
         Lesson.report, lambda now, before: now is not None, before=Lesson.totals),
    Step("finer", "Halve the cells again", "On the block Grid, set Cell Size to 0.5 mm.",
         lambda lesson, _: "If the stress changes less this time, it is getting close to its true value.",
         lambda lesson: lesson.value("Cell Size", "Grid"), do=lambda lesson: lesson.set("Cell Size", lesson.mm(0.5), "Grid"), node="Grid"),
    Step("settled", "Solve it a third time", "Click Solve This Part.", _settled,
         Lesson.report, lambda now, before: now is not None, before=Lesson.totals),
    _IN_COMMON["movement"],
    replace(_IN_COMMON["exaggerate"], task="On the block Movement, set Exaggerate to 50.",
            do=lambda lesson: lesson.set("Exaggerate", 50.0, "Movement", "result")),
    Step("opening", "Save weight", "At the far right, under the wrench, set Opening Radius to 18 mm.",
         lambda lesson, _: "The outline is new, and nothing else has to be set up again.",
         lambda lesson: lesson.value("Opening Radius"), do=lambda lesson: lesson.set("Opening Radius", lesson.mm(18.0))),
    Step("lighter", "Solve the lighter plate", "Click Solve This Part.", _lighter,
         Lesson.report, lambda now, before: now is not None, before=Lesson.totals),
    replace(_IN_COMMON["back"], task="When you have seen enough of the result, click Show Part, below."),
    Step("across", "Make a mistake", "At the far right, set the Z value of Force to -300. That pushes across the plate.",
         lambda lesson, _: "The texts beside the blocks now say OUT OF DATE: in 2D, a plate has no movement along Z, so it can't take this load.",
         lambda lesson: lesson.value("Force"), lambda now, before: now[2] != 0.0,
         do=lambda lesson: lesson.set("Force", (*lesson.value("Force")[:2], -300.0)), node="Loads"),
    Step("along", "Repair it", "Set the Z value of Force to 0 again.",
         lambda lesson, _: "The load is along the plate again, so it can be solved in 2D.",
         lambda lesson: lesson.value("Force"), lambda now, before: now[2] == 0.0 and any(now),
         do=lambda lesson: lesson.set("Force", (*lesson.value("Force")[:2], 0.0)), node="Loads"),
    Step("solid", "Check it in 3D", "On the block Grid, set Cell Size to 2 mm and turn off Solve in 2D.",
         lambda lesson, _: "Now Moris solves the plate as a solid. The larger cells keep the time short.",
         lambda lesson: [lesson.value("Solve in 2D", "Grid"), lesson.value("Cell Size", "Grid")],
         lambda now, before: now[0] is False and now[1] != before[1], do=lambda lesson: _plate_grid(lesson, False, 2.0), node="Grid"),
    Step("compare", "Solve it in 3D", "Click Solve This Part. It takes about a minute or two. Skip it if you don't want to wait.", _as_solid,
         Lesson.report, lambda now, before: now is not None, before=Lesson.totals),
)

COURSES = {
    "bracket": Course("3D Bracket", "Set up, solve and improve a bracket", "bracket", frozenset({"Fillet", "Thickness", "Force"}),
                      _BRACKET, (1.1, 0.0, 0.6), 0),
    "plate": Course("2D Plate", "Solve a flat plate in seconds, and find out how far to trust the stress", "plate",
                    frozenset({"Opening Radius", "Thickness", "Force"}), _PLATE, (0.45, 0.0, 0.0), 1),
}


# --- the state ---------------------------------------------------------------------------------------------------


def state_of(scene) -> dict | None:
    return json.loads(scene[_STATE]) if scene is not None and _STATE in scene else None


def _save(scene, state: dict) -> None:
    scene[_STATE] = json.dumps(state)


def _is_done(step: Step, lesson: Lesson, before) -> bool:
    now = step.watch(lesson)
    return now is not None and step.done(now, before)


def enter(scene, key: str, learned: str = "", finished: str = "") -> None:
    """Open a step. ``learned`` is what the step ``finished`` has shown."""
    state, lesson = state_of(scene), Lesson(scene)
    before = None
    if key != END:
        step = lesson.course.step(key)
        before = (step.before or step.watch)(lesson)
    _save(scene, state | {"step": key, "before": before, "learned": learned, "finished": finished})
    if key != END:
        point_to(lesson, step)
    ops.redraw(bpy.context)


def following(key: str, lesson: Lesson) -> str:
    """The step after ``key``, without those that need a result if there is none."""
    steps = lesson.course.steps
    left = (step.key for step in steps[steps.index(lesson.course.step(key)) + 1:] if lesson.shown is not None or step.on == "part")
    return next(left, END)


def earlier(key: str, lesson: Lesson) -> str | None:
    """The last step before ``key`` that can be done again. One that is done as it stands would only open the next one."""
    steps = lesson.course.steps
    order = steps if key == END else steps[:steps.index(lesson.course.step(key))]
    return next((step.key for step in reversed(order) if (lesson.shown is not None or step.on == "part")
                 and not _is_done(step, lesson, step.watch(lesson))), None)


def finish_step(scene) -> None:
    """Open the next step, and say what the last one has shown."""
    state, lesson = state_of(scene), Lesson(scene)
    step = lesson.course.step(state["step"])
    try:
        learned = step.learned(lesson, state["before"])
    except Exception:  # a text is not worth stopping the tutorial
        traceback.print_exc()
        learned = ""
    enter(scene, following(step.key, lesson), learned, step.title)


# --- where to look -----------------------------------------------------------------------------------------------


def _areas(scene, kind: str):
    """Every area of a kind in the windows that show the tutorial, with what an operator needs to run there."""
    for window in bpy.context.window_manager.windows:
        if window.scene == scene:
            for area in window.screen.areas:
                if area.type == kind:
                    region = next((region for region in area.regions if region.type == "WINDOW"), None)
                    yield area, {"window": window, "screen": window.screen, "area": area, "region": region}


def point_to(lesson: Lesson, step: Step) -> None:
    """Show the object that a step is about, and bring its node into view."""
    part, shown = lesson.part, lesson.shown
    if part is None:
        return
    target, other = (part, shown) if step.on == "part" or shown is None else (shown, part)
    if other is not None:
        ops.show_only(target, other)
    else:
        bpy.context.view_layer.objects.active = target
    target.select_set(False)  # it stays active. Blender draws the grid of a selected part in the color of the loads
    for area, _ in _areas(lesson.scene, "PROPERTIES"):
        try:
            area.spaces.active.context = "MODIFIER"
        except TypeError:  # Blender has not noticed the new active object yet, or something else is pinned
            pass
    tree = lesson.tree(step.on)
    node = tree.nodes.get(step.node) if tree is not None else None
    if node is None:
        return
    around = [node, *(frame for frame in (tree.nodes.get(f"Deck {step.node}"),) if frame is not None)]
    for other_node in tree.nodes:
        other_node.select = other_node in around
    tree.nodes.active = node
    if not bpy.app.background:
        for _, place in _areas(lesson.scene, "NODE_EDITOR"):
            with bpy.context.temp_override(**place):
                if bpy.ops.node.view_selected.poll():
                    bpy.ops.node.view_selected()
    if step.click:
        for other_node in around:
            other_node.select = False
        tree.nodes.active = tree.nodes.get("End")


def _look_at(scene, obj, turn: tuple[float, float, float]) -> None:
    """Turn the 3D views to an object, in the room that the sidebar and the color bar of a result leave."""
    corners = [obj.matrix_world @ Vector(corner) for corner in obj.bound_box]
    middle = sum(corners, Vector()) / len(corners)
    size = 2.3 * max((corner - middle).length for corner in corners)  # some room around it, because it gets longer
    for area, place in _areas(scene, "VIEW_3D"):
        view, region = area.spaces.active.region_3d, place["region"]
        taken = {other.type: other.width for other in area.regions}
        left, right = taken.get("TOOLS", 0), taken.get("UI", 0)
        largest = max(region.width, region.height)
        scale = size / max(min(region.width - left - right, region.height), 0.2 * largest)  # of the scene for each pixel
        view.view_rotation = Euler(turn).to_quaternion()
        view.view_location = middle + view.view_rotation @ Vector(((right - left) / 2 * scale, -0.12 * region.height * scale, 0.0))
        view.view_distance = scale * largest * area.spaces.active.lens / 72.0  # Blender's sensor is 72 mm wide in a view


# --- watching ----------------------------------------------------------------------------------------------------

_seen: tuple[str, object, float] | None = None  # the step, the value that would finish it, and since when it is there
_failed = ""  # the last error of a look, to print it only once


def tick() -> float | None:
    """Look whether the step is done, and again after an error, because Blender drops a timer that raises one."""
    global _failed
    try:
        return _look()
    except Exception as error:
        if repr(error) != _failed:
            _failed = repr(error)
            traceback.print_exc()
        return 1.0


def _look() -> float | None:
    """Returns the seconds until the next look, or None if no scene has a tutorial."""
    global _seen
    if not any(_STATE in scene for scene in bpy.data.scenes):
        return None
    window = next((window for window in bpy.context.window_manager.windows if _STATE in window.scene), None)
    if window is None:
        return 1.0
    with bpy.context.temp_override(window=window):
        scene = window.scene
        state, lesson = state_of(scene), Lesson(scene)
        if state["step"] == END:
            return 1.0
        step = lesson.course.step(state["step"])
        if step is None:  # from another version of the add-on
            enter(scene, lesson.course.steps[0].key)
            return 0.25
        now = step.watch(lesson)
        if now is None or not step.done(now, state["before"]):
            _seen = None
        elif _seen is None or _seen[:2] != (step.key, now):
            _seen = step.key, now, time.monotonic()
        elif time.monotonic() - _seen[2] >= _SETTLED:
            _seen = None
            finish_step(scene)
            if step.key == "part":
                _look_at(scene, Lesson(scene).part, lesson.course.view)
                _shade(lesson, "SOLID")  # the other tutorial may have changed it, and a step is about that
    return 0.25


@bpy.app.handlers.persistent
def follow(*_) -> None:
    """Start to watch, also after a file with a tutorial was opened."""
    if not bpy.app.timers.is_registered(tick) and any(_STATE in scene for scene in bpy.data.scenes):
        bpy.app.timers.register(tick, first_interval=0.25)


# --- the workspace -----------------------------------------------------------------------------------------------


def _split(window, area, share: float):
    """Cut the right side off an area. ``share`` is what stays on the left. Returns the new area, on the side that Blender puts it."""
    there = {other.as_pointer() for other in window.screen.areas}
    with bpy.context.temp_override(window=window, screen=window.screen, area=area, region=area.regions[-1]):
        bpy.ops.screen.area_split(direction="VERTICAL", factor=share)
    return next(other for other in window.screen.areas if other.as_pointer() not in there)


def _build_workspace(window):
    """Make a workspace with the 3D view, the nodes and the properties side by side. Blender has to redraw at each ``yield``."""
    before = window.workspace
    with bpy.context.temp_override(window=window):
        bpy.ops.workspace.duplicate()
    yield
    if window.workspace == before:
        return
    window.workspace.name = NAME
    largest = max(window.screen.areas, key=lambda area: area.width * area.height)
    for area in list(window.screen.areas):
        if area != largest:
            with bpy.context.temp_override(window=window, screen=window.screen, area=area):
                bpy.ops.screen.area_close()
    yield
    for share in (0.8, 0.52):
        _split(window, min(window.screen.areas, key=lambda area: area.x), share)
        yield
    for area, kind in zip(sorted(window.screen.areas, key=lambda area: area.x), ("VIEW_3D", "GeometryNodeTree", "PROPERTIES")):
        area.ui_type = kind
    yield
    for area in window.screen.areas:
        if area.type == "VIEW_3D":
            space = area.spaces.active
            space.show_region_ui = True
            space.overlay.show_outline_selected = False  # it hides the colors of supports and loads
            space.clip_start, space.clip_end = 1.0, 10000.0  # in mm. The usual range lets the colors flicker
        elif area.type == "NODE_EDITOR":
            area.spaces.active.show_region_ui = False
    yield
    for area in window.screen.areas:
        if area.type == "VIEW_3D":
            region = next(region for region in area.regions if region.type == "UI")
            region.active_panel_category = "Moris"
            area.tag_redraw()


def _open_workspace(window) -> None:
    """Go to the workspace of the tutorial, and make it if it is not there."""
    if NAME in bpy.data.workspaces:
        window.workspace = bpy.data.workspaces[NAME]
        return
    steps = _build_workspace(window)

    def one() -> float | None:
        try:
            next(steps)
        except StopIteration:
            return None
        except (RuntimeError, ReferenceError, TypeError, AttributeError) as error:  # the tutorial also works in the areas that there are
            print(f"Moris: the workspace of the tutorial is not complete: {error}")
            return None
        return 0.2

    bpy.app.timers.register(one, first_interval=0.05)


# --- the buttons -------------------------------------------------------------------------------------------------


class MORIS_OT_tutorial(bpy.types.Operator):
    bl_idname = "moris.tutorial"
    bl_label = "Moris Tutorial"
    bl_description = "Learn the add-on step by step with an example part. It opens in a scene and a workspace of its own"
    bl_options = {"REGISTER", "UNDO"}

    course: bpy.props.EnumProperty(name="Part", items=[(key, course.title, course.description, course.number) for key, course in COURSES.items()])

    def execute(self, context):
        window = context.window
        course = COURSES[self.course]
        scene = next((scene for scene in bpy.data.scenes if _STATE in scene and Lesson(scene).course == course), None)
        came_from = {"scene": context.scene.name, "workspace": window.workspace.name if window is not None else ""}
        if _STATE in context.scene:  # from one tutorial to the other. Leaving goes to the scene before both
            came_from = {name: state_of(context.scene)[name] for name in came_from}
        if scene is None:
            scene = bpy.data.scenes.new(f"{NAME}: {course.title}")
            settings = scene.unit_settings
            settings.system, settings.scale_length, settings.length_unit = "METRIC", 0.001, "MILLIMETERS"
            _save(scene, came_from | {"course": self.course, "step": course.steps[0].key, "before": None, "learned": "", "finished": ""})
        elif scene != context.scene:
            _save(scene, state_of(scene) | came_from)
        if window is not None:
            window.scene = scene
            if not bpy.app.background:
                _open_workspace(window)
        follow()
        return {"FINISHED"}


class _InTutorial:
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return _STATE in context.scene


class MORIS_OT_tutorial_do(_InTutorial, bpy.types.Operator):
    bl_idname = "moris.tutorial_do"
    bl_label = "Do It for Me"
    bl_description = "Do this step, and open the next one"

    def execute(self, context):
        lesson = Lesson(context.scene)
        step = lesson.course.step(state_of(context.scene)["step"])
        if step is None or step.do is None or lesson.part is None:
            return {"CANCELLED"}
        if reason := missing(lesson, step):
            self.report({"WARNING"}, reason)
            return {"CANCELLED"}
        step.do(lesson)
        context.view_layer.update()
        finish_step(context.scene)
        return {"FINISHED"}


class MORIS_OT_tutorial_go(_InTutorial, bpy.types.Operator):
    bl_idname = "moris.tutorial_go"
    bl_label = "Go to Step"
    bl_options = {"REGISTER", "UNDO"}

    to: bpy.props.EnumProperty(name="To", items=(
        ("BACK", "Back", "Go back to the last step that can be done again"),
        ("SKIP", "Skip", "Go on without doing this step"),
        ("FIND", "Where?", "Bring what this step is about into view again"),
        ("OVER", "Start Over", "Delete the part of the tutorial with its result, and begin again")))

    @classmethod
    def description(cls, context, properties):
        return cls.bl_rna.properties["to"].enum_items[properties.to].description

    def execute(self, context):
        scene, lesson = context.scene, Lesson(context.scene)
        key = state_of(scene)["step"]
        if self.to == "OVER":
            _clear(lesson)
            enter(scene, lesson.course.steps[0].key)
        elif self.to == "FIND" and key != END:
            point_to(lesson, lesson.course.step(key))
        elif self.to == "SKIP" and key != END:
            enter(scene, following(key, lesson))
        elif self.to == "BACK" and (last := earlier(key, lesson)) is not None:
            enter(scene, last)
        return {"FINISHED"}


class MORIS_OT_tutorial_leave(_InTutorial, bpy.types.Operator):
    bl_idname = "moris.tutorial_leave"
    bl_label = "Leave Tutorial"
    bl_description = "Go back to your own scene. The tutorial stays in this file, and goes on where you left it"

    def execute(self, context):
        state, window = state_of(context.scene), context.window
        scene = bpy.data.scenes.get(state["scene"]) or next((scene for scene in bpy.data.scenes if _STATE not in scene), None)
        if scene is None or window is None:
            self.report({"INFO"}, "This file has no other scene")
            return {"CANCELLED"}
        window.scene = scene
        if state["workspace"] in bpy.data.workspaces:
            window.workspace = bpy.data.workspaces[state["workspace"]]
        return {"FINISHED"}


def _clear(lesson: Lesson) -> None:
    """Delete the part, its result, and what only they use."""
    objects = [obj for obj in (lesson.part, lesson.shown) if obj is not None]
    trees = [tree for tree in (lesson.tree("part"), lesson.tree("result")) if tree is not None]
    texts = {text for tree in trees for text in (tree.get(deck.MARK), *(node.text for node in tree.nodes if node.type == "FRAME"))
             if text is not None}
    trees += [node.node_tree for tree in list(trees) for node in tree.nodes if node.type == "GROUP" and node.node_tree is not None]
    meshes = [obj.data for obj in objects]
    for obj in objects:
        bpy.data.objects.remove(obj)
    for mesh in meshes:
        if not mesh.users:
            bpy.data.meshes.remove(mesh)
    for tree in dict.fromkeys(trees):
        if not tree.users:  # our own groups have a user of their own
            bpy.data.node_groups.remove(tree)
    for text in texts:
        if text.users == text.use_fake_user:
            bpy.data.texts.remove(text)


# --- the panel ---------------------------------------------------------------------------------------------------


class MORIS_PT_tutorial(bpy.types.Panel):
    bl_label = "Tutorial"
    bl_idname = "MORIS_PT_tutorial"
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = "Moris"
    bl_order = 0  # above the panel Moris, whose buttons it talks about

    @classmethod
    def poll(cls, context):
        return _STATE in context.scene

    def draw(self, context):
        layout, scene = self.layout, context.scene
        state, lesson = state_of(scene), Lesson(scene)
        order, step = lesson.course.steps, lesson.course.step(state["step"])
        number = order.index(step) if step is not None else len(order)
        layout.progress(factor=number / len(order), text=f"{number} of {len(order)} done")
        if state["learned"]:
            layout.label(text=state["finished"], icon="CHECKMARK")
            lines(layout, state["learned"], context)
        box = layout.box()
        if step is None:
            box.label(text="Tutorial done", icon="CHECKMARK")
            lines(box, "For a part of your own, select it and click Add Moris Nodes. It gets the same blocks.", context)
            box.operator("moris.tutorial_leave", text="Go to My Scene", icon="LOOP_BACK")
            for key, course in COURSES.items():
                if course != lesson.course:
                    box.operator("moris.tutorial", text=f"Tutorial: {course.title}", icon="HELP").course = key
            box.operator("moris.tutorial_go", text="Start Over", icon="FILE_REFRESH").to = "OVER"
            return
        if lesson.part is None and number:
            lines(box, f"The {lesson.course.part} of the tutorial is gone.", context, "ERROR")
            box.operator("moris.tutorial_go", text="Start Over", icon="FILE_REFRESH").to = "OVER"
            return
        box.label(text=f"{number + 1}. {step.title}", icon="PLAY")
        lines(box, step.task, context)
        gone = missing(lesson, step) if number else ""
        if gone:
            lines(box, gone, context, "ERROR")
            box.operator("moris.tutorial_go", text="Start Over", icon="FILE_REFRESH").to = "OVER"
        if step.watch is Lesson.report and ops.CURRENT is not None and ops.CURRENT.error:
            lines(box, "Moris gave no result. The reason is below. Python and Moris are set under Edit, Preferences, Add-ons, Moris.", context, "ERROR")
        if step.do is not None and not gone:
            box.operator("moris.tutorial_do", text=step.confirm or None, icon="CHECKMARK" if step.confirm else "AUTO")
        row = layout.row(align=True)
        for to, icon in (("BACK", "BACK"), ("FIND", "VIEWZOOM"), ("SKIP", "FORWARD")):
            part = row.row(align=True)
            part.enabled = number > 0
            part.operator("moris.tutorial_go", text={"BACK": "Back", "FIND": "Where?", "SKIP": "Skip"}[to], icon=icon).to = to
        layout.operator("moris.tutorial_leave", icon="X")


def add_to_help(self, _context) -> None:
    self.layout.operator_menu_enum("moris.tutorial", "course", icon="HELP")


CLASSES = (MORIS_OT_tutorial, MORIS_OT_tutorial_do, MORIS_OT_tutorial_go, MORIS_OT_tutorial_leave, MORIS_PT_tutorial)


def register() -> None:
    bpy.types.TOPBAR_MT_help.append(add_to_help)
    bpy.app.handlers.load_post.append(follow)


def unregister() -> None:
    bpy.types.TOPBAR_MT_help.remove(add_to_help)
    bpy.app.handlers.load_post.remove(follow)
    if bpy.app.timers.is_registered(tick):
        bpy.app.timers.unregister(tick)
