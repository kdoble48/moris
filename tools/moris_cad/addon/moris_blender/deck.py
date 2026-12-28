"""Shows the Moris input deck next to the blocks: each block has the lines that it writes on its right.

The worker writes the deck, with the same code as for a run, so the text is what Moris would get. It is written again half a second
after the last change of the part. It only goes this way: a change of the text changes nothing.
"""

from __future__ import annotations

import re
import time
from pathlib import Path

import bpy

from . import read, run, starter
from .setup import SetupError

MARK = "moris_deck"  # on the trees that show their deck. It is the text with the whole file
_ROWS = "moris_deck_rows"
_PART = "moris_deck_part"  # the name of the part that the texts are about. Copies of a part share its tree
STEPS = ("Geometry", "Supports", "Loads", "Material", "Grid")
WIDTH, FONT, LINE = 640, 12, 16


def preferences(context):
    return context.preferences.addons[__package__].preferences


# --- the text ----------------------------------------------------------------------------------------------------


def _step(section: str, item: str) -> str | None:
    """The block that writes an item of the deck, or None if no block does."""
    if section in ("HMR", "GEN"):
        return "Grid" if section == "HMR" else "Geometry"
    if re.search(r"support_\d", item) or ">SPNitsche</stabilization_name>" in item:
        return "Supports"
    if re.search(r"load_\d", item):
        return "Loads"
    return "Material" if re.search(r">(PropYoungs|PropPoisson|CMElastic)</(property|constitutive)_name>", item) else None


def split(deck: str, step_of=_step, steps=STEPS) -> tuple[dict[str, list[str]], int]:
    """The lines of the deck by block, and how many lines belong to none. ``step_of`` gives the block of an item in a section.

    `moris_cad.cases` writes one tag per line. The items, such as a property, are in a list in a section: FEM, PROPERTIES, Property."""
    found: dict[str, list[str]] = {step: [] for step in steps}
    others, path, item = 0, [], []
    for line in deck.splitlines():
        tag = re.fullmatch(r"\s*<(/?)(\w+)(.*)>", line)
        if tag is None:  # the header of the file, and comments
            others += 1
            continue
        closes, name, rest = tag.groups()
        if closes:
            path.pop()
        if len(path) < 3:
            others += 1
        else:
            item.append(line)
            place = path[1:3]
        if not closes and not rest.endswith(("/", f"</{name}")):
            path.append(name)
        if item and len(path) == 3:
            step = step_of(place[0], "\n".join(item))
            if step is None:
                others += len(item)
            else:
                heading = " > ".join(place)
                if heading not in found[step]:
                    found[step] += [*([""] if found[step] else []), heading]
                indent = len(item[0]) - len(item[0].lstrip())
                found[step] += [entry[indent:] for entry in item]
            item = []
    return found, others


# --- the nodes ---------------------------------------------------------------------------------------------------


def tree_of(obj, shown: bool = True):
    """The tree of ``obj`` that shows its deck. Without ``shown``, one that has the blocks for it."""
    if obj is None or obj.type != "MESH":
        return None
    trees = (modifier.node_group for modifier in obj.modifiers if modifier.type == "NODES" and modifier.node_group is not None)
    return next((tree for tree in trees if (MARK in tree if shown else starter.blocks_of(tree))), None)


def _uses(obj, tree) -> bool:
    """A deleted part can still be in the file, for example because its result refers to it."""
    return tree_of(obj) == tree and bool(obj.users_scene)


def part_of(tree):
    """The part to show the deck of. Of several with the same tree, it is the active one, or else the last one that was shown."""
    active = bpy.context.view_layer.objects.active
    # Blender does not compute hidden parts, so another one is better.
    return max((obj for obj in bpy.data.objects if _uses(obj, tree)), default=None,
               key=lambda obj: (obj.visible_get(), obj == active, obj.name == tree.get(_PART)))


def _frames(tree) -> dict[str, bpy.types.Node]:
    names = {step: f"Deck {step}" for step in starter.BLOCKS}
    return {step: tree.nodes[name] for step, name in names.items() if name in tree.nodes}


def new_frame(tree, name: str, color, text: str) -> bpy.types.Node:
    """A box with a text, in a darker shade of the color of its block."""
    frame = tree.nodes.new("NodeFrame")
    frame.name, frame.label, frame.label_size, frame.shrink = name, "Input deck, not written yet", FONT, False
    frame.use_custom_color, frame.color = True, tuple(0.45 * share for share in color)
    frame.text = bpy.data.texts.new(text)
    return frame


def height_of(frame) -> float:
    """Some room for the title, and for long lines that wrap."""
    return LINE * (len(frame.text.lines) + 7 if frame.text else 7)


def place(frame, block, height: float) -> None:
    frame.width, frame.height = WIDTH, height
    frame.location = (starter.WIDTH + 120, block.location.y)


def fill(tree, frame, name: str, content: str) -> None:
    """Write into the text of ``frame``, or into a new one if another tree has the same."""
    frame.text = _own(tree, frame.text, name)
    _write(frame.text, content)


def add(tree) -> None:
    """Put an empty text to the right of each block. `follow` fills them."""
    remove(tree)
    tree[MARK] = bpy.data.texts.new(f"{tree.name} deck.xml")
    for step in starter.blocks_of(tree):
        new_frame(tree, f"Deck {step}", starter.BLOCKS[step], f"{tree.name} deck, {step}")
    _arrange(tree)


def remove(tree) -> None:
    texts = [frame.text for frame in _frames(tree).values()] + [tree.get(MARK)]
    for frame in _frames(tree).values():
        tree.nodes.remove(frame)
    if MARK in tree:
        del tree[MARK]
    for key in (_ROWS, _PART):
        if key in tree:
            del tree[key]
    for text in texts:
        if text is not None and not _used_by_others(tree, text):
            bpy.data.texts.remove(text)
    starter.arrange(tree)


def _used_by_others(tree, text) -> bool:
    """A copy of a tree has the texts of the first one."""
    return any(text == other.get(MARK) or any(text == node.text for node in other.nodes if node.type == "FRAME")
               for other in bpy.data.node_groups if other != tree)


def _own(tree, text, name: str):
    return bpy.data.texts.new(name) if text is None or _used_by_others(tree, text) else text


def _arrange(tree) -> None:
    """Make room for the texts. Nodes that the user moved stay there until a text gets longer or shorter."""
    frames = _frames(tree)
    heights = {step: height_of(frame) for step, frame in frames.items()}
    if tree.get(_ROWS) == str(heights):
        return
    tree[_ROWS] = str(heights)
    starter.arrange(tree, heights)
    blocks = starter.blocks_of(tree)
    for step, frame in frames.items():
        if step in blocks:
            place(frame, blocks[step], heights[step])


def _write(text, content: str) -> None:
    if text.as_string() != content:
        text.from_string(content)


def show(tree, name: str, deck: str) -> None:
    """Put the lines of the deck of the part ``name`` next to the blocks that write them."""
    tree[_PART] = name
    tree[MARK] = whole = _own(tree, tree.get(MARK), f"{tree.name} deck.xml")
    _write(whole, deck)
    found, others = split(deck)
    found["Drawing only"] = ["Draws supports, loads and cells. Nothing of it is in the deck.", "",
                             f"No block writes the other {others} lines of the deck, such as the solver and the output.",
                             "The whole deck is in the Text Editor:", whole.name]
    found["Optimize"] = ["Only the button Optimize uses this. Moris then gets an input of its own for the shape,", "in the folder shape of the run."]
    for step, frame in _frames(tree).items():
        fill(tree, frame, f"{tree.name} deck, {step}", "\n".join(found[step]))
        frame.label = (f"Not in this input deck: {name}" if step == "Optimize" else
                       f"Input deck, {step.lower() if step in STEPS else 'the rest'}: {name}")
    _arrange(tree)


def complain(tree, name: str, problem: str) -> None:
    """Say on the texts that they are not those of the part ``name`` as it is now."""
    tree[_PART] = name
    for frame in _frames(tree).values():
        # Blender cuts titles after 63 characters.
        frame.label = f"OUT OF DATE, {name}: {problem.splitlines()[0].removeprefix(f'{name} ')}"


# --- following the part ------------------------------------------------------------------------------------------

_CHANGED: dict[str, float] = {}  # trees whose deck has to be written again, and when they changed last
_WRITTEN: dict[str, tuple[str, str]] = {}  # the part and its fingerprint for each tree whose texts are right
_CURRENT: tuple[run.Run, str, tuple[str, str]] | None = None  # the worker, its tree, and what will be in _WRITTEN
_wait = 0.5  # seconds without a change before the deck is written


def follow(*trees) -> None:
    """Write the decks in these trees soon."""
    for tree in trees:
        _CHANGED[tree.name] = time.monotonic()
    if _CHANGED and not bpy.app.timers.is_registered(tick):
        bpy.app.timers.register(tick, first_interval=0.2)


def _trees() -> list:
    return [tree for tree in bpy.data.node_groups if MARK in tree]


def follow_all(*_) -> None:
    follow(*_trees())


def follow_choice(*_) -> None:
    """Notice that the user went to another part with the same tree, or deleted the one that is shown."""
    active = bpy.context.view_layer.objects.active
    for tree in _trees():
        name = tree.get(_PART)
        if not name:
            continue
        if (tree_of(active) == tree and active.name != name and active.visible_get()) or not _uses(bpy.data.objects.get(name), tree):
            follow(tree)


@bpy.app.handlers.persistent
def note_changes(_scene, depsgraph) -> None:
    changed = (update.id.original for update in depsgraph.updates
               if (update.is_updated_geometry or update.is_updated_transform) and isinstance(update.id, bpy.types.Object))
    follow(*(tree for tree in map(tree_of, changed) if tree is not None))
    follow_choice()


@bpy.app.handlers.persistent
def restart(*_) -> None:
    """After a file was opened. The parts in it may have the names of others."""
    stop()
    _watch()
    follow_all()


@bpy.app.handlers.persistent
def write_again(*_) -> None:
    """An undo brings back the texts of an earlier time."""
    _WRITTEN.clear()
    follow_all()


def stop() -> None:
    global _CURRENT
    if _CURRENT is not None:
        _CURRENT[0].stop()
    _CURRENT = None
    _CHANGED.clear()
    _WRITTEN.clear()
    if bpy.app.timers.is_registered(tick):
        bpy.app.timers.unregister(tick)


def tick() -> float | None:
    """One look at the worker and at the changed parts. Returns the seconds until the next one, or None if nothing is left to do."""
    global _CURRENT
    if _CURRENT is not None:
        worker, name, written = _CURRENT
        worker.update()
        if worker.busy:
            return 0.1
        _CURRENT = None
        tree, part = bpy.data.node_groups.get(name), written[0]
        if tree is None or MARK not in tree:
            pass
        elif not _uses(bpy.data.objects.get(part), tree):
            follow(tree)
        elif worker.done:
            show(tree, part, Path(worker.done["deck"]).read_text(encoding="utf-8"))
            _WRITTEN[name] = written
        else:
            complain(tree, part, worker.error)
        _redraw()
    pause = None
    for name, changed in list(_CHANGED.items()):
        tree = bpy.data.node_groups.get(name)
        part = part_of(tree) if tree is not None and MARK in tree else None
        if part is None:
            del _CHANGED[name]
            if tree is not None and _PART in tree:
                del tree[_PART]
        elif not part.visible_get() or part.mode == "EDIT":
            pause = pause or 1.0  # Blender does not compute it now, for example behind its result
        elif time.monotonic() - changed < _wait:
            pause = 0.2
        else:
            del _CHANGED[name]
            _start(tree, part)
            return 0.1
    return pause


def _start(tree, part) -> None:
    """Have the deck of ``part`` written, unless it is there already."""
    global _CURRENT, _wait
    started = time.monotonic()
    try:
        settings = preferences(bpy.context)
        tools = settings.tools()
        if tools is None:
            raise SetupError("Set the Moris folder in the add-on's preferences.")
        setup = read.read(part, bpy.context.scene, bpy.context.evaluated_depsgraph_get())
        written = (part.name, setup.fingerprint())
        if _WRITTEN.get(tree.name) == written:
            return
        folder = Path(bpy.app.tempdir) / "moris_deck"
        setup.write(folder)
    except SetupError as error:
        _WRITTEN.pop(tree.name, None)
        complain(tree, part.name, str(error))
        _redraw()
        return
    _WRITTEN.pop(tree.name, None)
    worker = run.Run(folder)
    worker.start(bpy.path.abspath(settings.python), tools, ["--deck"])
    _CURRENT = worker, tree.name, written
    _wait = max(0.5, 3 * (time.monotonic() - started))  # Blender stands still while a part is read, so large ones less often


def _redraw() -> None:
    for window in bpy.context.window_manager.windows:
        for area in window.screen.areas:
            if area.type == "NODE_EDITOR":
                area.tag_redraw()


_OWNER = object()


def _watch() -> None:
    """The scale of the scene and the choice of the active part change no part, so Blender does not report them as changes."""
    bpy.msgbus.clear_by_owner(_OWNER)
    for name in ("system", "scale_length"):
        bpy.msgbus.subscribe_rna(key=(bpy.types.UnitSettings, name), owner=_OWNER, args=(), notify=follow_all)
    bpy.msgbus.subscribe_rna(key=(bpy.types.LayerObjects, "active"), owner=_OWNER, args=(), notify=follow_choice)


class MORIS_OT_deck(bpy.types.Operator):
    bl_idname = "moris.deck"
    bl_label = "Show or Hide Input Deck"
    bl_description = "Show next to each block the lines of the Moris input deck that it writes. They follow the part"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return tree_of(context.active_object, shown=False) is not None

    def execute(self, context):
        tree = tree_of(context.active_object, shown=False)
        if MARK in tree:
            remove(tree)
        else:
            add(tree)
            _WRITTEN.pop(tree.name, None)
            follow(tree)
        return {"FINISHED"}


CLASSES = (MORIS_OT_deck,)


def register() -> None:
    bpy.app.handlers.depsgraph_update_post.append(note_changes)
    bpy.app.handlers.load_post.append(restart)
    bpy.app.handlers.undo_post.append(write_again)
    bpy.app.handlers.redo_post.append(write_again)
    _watch()


def unregister() -> None:
    bpy.app.handlers.depsgraph_update_post.remove(note_changes)
    bpy.app.handlers.load_post.remove(restart)
    bpy.app.handlers.undo_post.remove(write_again)
    bpy.app.handlers.redo_post.remove(write_again)
    bpy.msgbus.clear_by_owner(_OWNER)
    stop()
