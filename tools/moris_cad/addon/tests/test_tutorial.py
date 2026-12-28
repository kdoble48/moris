"""The tutorial in Blender, without a window and without Moris."""

import dataclasses
import json

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")

from moris_cad.addon.moris_blender import ops, read, result, starter, tutorial  # noqa: E402
from moris_cad.addon.moris_blender.tutorial import END, STEPS, Lesson, state_of  # noqa: E402


@pytest.fixture(autouse=True, scope="module")
def buttons():
    """The operators under other names, because the add-on is not switched on in the tests."""
    made = [type(f"MORIS_TEST_OT_{name}", (cls,), {"bl_idname": f"moris_test.{name}"}) for name, cls in (
        ("tutorial", tutorial.MORIS_OT_tutorial), ("tutorial_do", tutorial.MORIS_OT_tutorial_do),
        ("tutorial_go", tutorial.MORIS_OT_tutorial_go), ("tutorial_leave", tutorial.MORIS_OT_tutorial_leave))]
    for cls in made:
        bpy.utils.register_class(cls)
    yield
    for cls in made:
        bpy.utils.unregister_class(cls)


@pytest.fixture
def lesson(monkeypatch):
    """A tutorial that was just started."""
    bpy.ops.wm.read_factory_settings(use_empty=False)
    monkeypatch.setattr(tutorial, "_SETTLED", 0.0)
    monkeypatch.setattr(ops, "CURRENT", None)
    tutorial._seen = None
    ops.forget_parts()
    assert bpy.ops.moris_test.tutorial() == {"FINISHED"}
    yield lambda: Lesson(bpy.context.scene)
    if bpy.app.timers.is_registered(tutorial.tick):
        bpy.app.timers.unregister(tutorial.tick)


def step() -> str:
    return state_of(bpy.context.scene)["step"]


def watch() -> None:
    """What the timer does until it has seen that the step is done, or that it is not."""
    bpy.context.view_layer.update()
    for _ in range(3):
        tutorial.tick()


def solve(folder, lesson, movement: float) -> None:
    """A result as a run leaves it."""
    part = lesson().part
    np.savez(folder / "result.npz", points=np.array([[0, 0, 0], [100, 0, 0], [100, 40, 0], [0, 40, 0]], np.float32),
             loops=np.arange(4, dtype=np.int32), sizes=np.array([4], np.int32),
             displacement=np.array([[0, 0, 0], [0, 0, movement], [0, 0, movement], [0, 0, 0]], np.float32), stress=np.array([80.0], np.float32))
    setup = read.read(part, bpy.context.scene, bpy.context.evaluated_depsgraph_get())
    report = {"result": "result.npz", "name": part.name, "compliance_J": 0.5, "volume_mm3": 4000.0, "largest_stress_MPa": 80.0,
              "largest_displacement_mm": movement, "cell_size_mm": 4.0, "seconds": 12.0,
              "regions": [{"id": "load_1", "kind": "force", "value": [0, 0, -1500.0]}]}
    ops.forget_parts()
    ops.look(bpy.context, part)
    shown = result.show(part, read.placement(part), folder, report, 1.0)
    shown[result.SETUP] = setup.fingerprint()
    ops.show_only(shown, part)


def click(key: str, folder, lesson) -> None:
    """The steps that are a click in the panel."""
    if key == "part":
        starter.add_bracket(bpy.context, 1.0)
    elif key in ("solve", "again"):
        solve(folder, lesson, 0.31 if key == "solve" else 0.12)
    elif key == "back":
        ops.show_only(lesson().part, lesson().shown)


def go_to(key: str, folder, lesson) -> None:
    while step() != key:
        do(folder, lesson)


def do(folder, lesson) -> None:
    if tutorial._BY_KEY[step()].do is None:
        click(step(), folder, lesson)
        watch()
    else:
        assert bpy.ops.moris_test.tutorial_do() == {"FINISHED"}
        ops._CHANGED.add(lesson().part.name)  # Blender calls the handler only while the add-on is on


def test_all_steps_in_a_row(lesson, tmp_path):
    for entry in STEPS:
        assert step() == entry.key
        do(tmp_path, lesson)
        assert state_of(bpy.context.scene)["finished"] == entry.title and state_of(bpy.context.scene)["learned"]
        if entry.key == "force":
            assert "1,500 N along -Z" in state_of(bpy.context.scene)["learned"]
        if entry.key == "again":
            assert "from 0.31 to 0.12 mm" in state_of(bpy.context.scene)["learned"]
    assert step() == END
    watch()
    assert step() == END


@pytest.mark.parametrize("key", [entry.key for entry in STEPS if entry.do is not None and not entry.confirm and not entry.click])
def test_a_change_by_the_user_is_noticed(lesson, tmp_path, key):
    go_to(key, tmp_path, lesson)
    watch()
    assert step() == key  # nothing was changed yet
    tutorial._BY_KEY[key].do(lesson())
    watch()
    assert step() == tutorial.following(key, lesson())


def test_a_click_on_the_block_is_noticed(lesson, tmp_path):
    go_to("blocks", tmp_path, lesson)
    nodes = lesson().tree("part").nodes
    nodes.active = nodes["Loads"]
    watch()
    assert step() == "blocks"
    nodes.active = nodes["Supports"]
    watch()
    assert step() == "length"


def test_a_value_that_still_changes_does_not_count(lesson, tmp_path, monkeypatch):
    monkeypatch.setattr(tutorial, "_SETTLED", 1000.0)
    starter.add_bracket(bpy.context, 1.0)
    tutorial.enter(bpy.context.scene, "length")
    lesson().set("Length", 90.0)
    watch()
    assert step() == "length" and tutorial._seen[1] == 90.0
    lesson().set("Length", 100.0)
    watch()
    assert step() == "length" and tutorial._seen[1] == 100.0


def test_back_goes_to_a_step_that_can_be_done_again(lesson, tmp_path):
    go_to("force", tmp_path, lesson)
    assert bpy.ops.moris_test.tutorial_go(to="BACK") == {"FINISHED"}
    # The supports are held as they should be, so "Repair it" would only open the next step.
    assert step() == "loose"
    watch()
    assert step() == "loose"


def test_going_back_shows_the_part_again(lesson, tmp_path):
    go_to("movement", tmp_path, lesson)
    assert not lesson().part.visible_get()
    bpy.ops.moris_test.tutorial_go(to="BACK")
    assert step() == "size" and lesson().part.visible_get() and bpy.context.active_object == lesson().part


def test_without_moris_the_steps_about_results_are_left_out(lesson, tmp_path):
    go_to("solve", tmp_path, lesson)
    steps = []
    while step() != END:
        bpy.ops.moris_test.tutorial_go(to="SKIP")
        steps.append(step())
    assert steps == ["thicker", "again", END]


def test_start_over_leaves_nothing_behind(lesson, tmp_path):
    other = bpy.data.objects.new("Mine", bpy.data.meshes.new("Mine"))
    bpy.context.collection.objects.link(other)
    before = {name: {entry.name for entry in getattr(bpy.data, name) if not entry.name.startswith("Moris ")}
              for name in ("objects", "meshes", "node_groups", "texts")}
    go_to(END, tmp_path, lesson)
    bpy.ops.moris_test.tutorial_go(to="OVER")
    assert step() == "part" and lesson().part is None
    assert before == {name: {entry.name for entry in getattr(bpy.data, name) if not entry.name.startswith("Moris ")} for name in before}
    do(tmp_path, lesson)
    assert step() == "blocks"


def test_a_deleted_bracket_does_no_harm(lesson, tmp_path):
    go_to("exaggerate", tmp_path, lesson)
    bpy.data.objects.remove(lesson().part)
    watch()
    assert step() == "exaggerate" and lesson().part is None
    assert bpy.ops.moris_test.tutorial_do() == {"CANCELLED"}
    for to in ("FIND", "BACK", "SKIP", "OVER"):
        bpy.ops.moris_test.tutorial_go(to=to)
    assert step() == "part"


def test_a_part_that_cannot_be_read_gets_an_answer(lesson, tmp_path):
    go_to("force", tmp_path, lesson)
    nodes = lesson().tree("part").nodes
    nodes.remove(nodes["Supports"])
    ops._CHANGED.add(lesson().part.name)
    lesson().set("Force", (0.0, 0.0, -1500.0))
    watch()
    learned = state_of(bpy.context.scene)["learned"]
    assert step() == "deck" and "can't be solved as it is" in learned and ops.look(bpy.context, lesson().part).lines[0] in learned


@pytest.mark.parametrize("key", [entry.key for entry in STEPS if entry.node and not entry.confirm])
def test_a_deleted_block_is_named(lesson, tmp_path, key):
    go_to(key, tmp_path, lesson)
    entry = tutorial._BY_KEY[key]
    nodes = lesson().tree(entry.on).nodes
    assert not tutorial.missing(lesson(), entry)
    nodes.remove(nodes[entry.node])
    watch()
    assert step() == key and "is gone" in tutorial.missing(lesson(), entry)
    assert bpy.ops.moris_test.tutorial_do() == {"CANCELLED"}
    assert step() == key


@pytest.mark.parametrize("key", [entry.key for entry in STEPS if entry.on == "result"])
def test_a_deleted_result_is_named(lesson, tmp_path, key):
    go_to(key, tmp_path, lesson)
    bpy.data.objects.remove(lesson().shown)
    watch()
    assert step() == key and "The result is gone" in tutorial.missing(lesson(), tutorial._BY_KEY[key])
    bpy.ops.moris_test.tutorial_go(to="SKIP")
    assert step() == "thicker"


def test_an_error_does_not_stop_the_tutorial(lesson, tmp_path, monkeypatch, capsys):
    go_to("length", tmp_path, lesson)
    broken = dataclasses.replace(tutorial._BY_KEY["length"], learned=lambda lesson, before: [][0], watch=lambda lesson: 1 / 0)
    monkeypatch.setitem(tutorial._BY_KEY, "length", broken)
    assert [tutorial.tick(), tutorial.tick()] == [1.0, 1.0]
    assert capsys.readouterr().err.count("ZeroDivisionError") == 1
    tutorial.finish_step(bpy.context.scene)
    assert step() == "loose" and not state_of(bpy.context.scene)["learned"]


def test_the_users_scene_stays_as_it_is(lesson, tmp_path):
    mine = bpy.data.scenes["Scene"]
    things, scale = set(mine.objects), mine.unit_settings.scale_length
    go_to("length", tmp_path, lesson)
    assert bpy.context.scene != mine and read.in_mm(bpy.context.scene)
    assert bpy.ops.moris_test.tutorial_leave() == {"FINISHED"}
    assert bpy.context.scene == mine and (set(mine.objects), mine.unit_settings.scale_length) == (things, scale)
    assert bpy.ops.moris_test.tutorial() == {"FINISHED"}
    assert step() == "length" and len([scene for scene in bpy.data.scenes if tutorial._STATE in scene]) == 1


def test_a_tutorial_goes_on_after_opening_its_file(lesson, tmp_path):
    go_to("material", tmp_path, lesson)
    bpy.ops.wm.save_as_mainfile(filepath=str(tmp_path / "saved.blend"))
    bpy.ops.wm.open_mainfile(filepath=str(tmp_path / "saved.blend"))
    assert step() == "material"
    tutorial._BY_KEY["material"].do(lesson())
    watch()
    assert step() == "cells"


def test_a_step_of_another_version_starts_again(lesson):
    scene = bpy.context.scene
    scene[tutorial._STATE] = json.dumps(state_of(scene) | {"step": "gone"})
    watch()
    assert step() == "part"
