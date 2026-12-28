"""The nodes in Blender."""

import json
import math
import sys
import time
from itertools import pairwise
from types import SimpleNamespace

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")
import bmesh  # noqa: E402
from bpy_extras.object_utils import world_to_camera_view  # noqa: E402
from mathutils import Euler, Matrix, Vector  # noqa: E402

from moris_cad.addon import worker  # noqa: E402
from moris_cad.addon.moris_blender import (  # noqa: E402
    animate,
    clip,
    deck,
    designs,
    legend,
    nodes,
    ops,
    outcome,
    packages,
    read,
    result,
    starter,
)
from moris_cad.addon.moris_blender.run import tools_folder  # noqa: E402
from moris_cad.addon.moris_blender.setup import FORCE, PRESSURE, SetupError  # noqa: E402
from moris_cad.export.checks import check_mesh  # noqa: E402


@pytest.fixture(autouse=True)
def scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    settings = bpy.context.scene.unit_settings
    settings.system, settings.scale_length = "METRIC", 0.001
    return bpy.context.scene


def setup_of(obj):
    bpy.context.view_layer.update()
    return read.read(obj, bpy.context.scene, bpy.context.evaluated_depsgraph_get())


def add_block(size=(40.0, 10.0, 10.0)):
    bpy.ops.mesh.primitive_cube_add(size=1)
    obj = bpy.context.object
    obj.data.transform(Matrix.Diagonal((*size, 1)))
    return obj


def add_nodes(obj, build):
    """Give ``obj`` a node tree. ``build(sheet)`` puts nodes between its input and its output."""
    tree = bpy.data.node_groups.new("Test", "GeometryNodeTree")
    tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    geometry = tree.nodes.new("NodeGroupInput").outputs[0]

    def group(name, picked=None, **inputs):
        nonlocal geometry
        node = tree.nodes.new("GeometryNodeGroup")
        node.node_tree = nodes.ensure(name)
        for key, value in inputs.items():
            node.inputs[key.replace("_", " ")].default_value = value
        if "Geometry" in node.inputs:
            tree.links.new(geometry, node.inputs["Geometry"])
        if picked is not None:
            tree.links.new(picked.outputs["Selection"], node.inputs["Selection"])
        if "Geometry" in node.outputs:
            geometry = node.outputs["Geometry"]
        return node

    build(group)
    tree.links.new(geometry, tree.nodes.new("NodeGroupOutput").inputs[0])
    obj.modifiers.new("Moris", "NODES").node_group = tree


def test_every_node_builds():
    nodes.ensure_all()
    for name in (*nodes.GROUPS, *nodes.INNER):
        tree = nodes.ensure(name)
        assert tree.links and all(link.is_valid for link in tree.links), name
        assert nodes.ensure(name) is tree


def test_example_bracket():
    setup = setup_of(starter.add_bracket(bpy.context, 1.0))
    report = check_mesh(setup.vertices, setup.triangles)
    assert report.ok, report.messages()
    # Two plates, the fillet between them, less two holes.
    exact = 80 * 40 * 10 + 50 * 40 * 10 + (1 - math.pi / 4) * 8**2 * 40 - 2 * math.pi * 2.75**2 * 10
    assert report.volume == pytest.approx(exact, rel=1e-3)
    assert setup.problems() == []
    assert setup.area(setup.support == 7) == pytest.approx(2 * 2 * math.pi * 2.75 * 10, rel=2e-3)
    assert setup.area(setup.load == 1) == pytest.approx(40 * 10, rel=1e-5)


def test_starting_nodes_on_a_block():
    obj = add_block()
    assert not read.is_set_up(obj)
    starter.add_setup(obj, 1.0)
    assert read.is_set_up(obj)
    setup = setup_of(obj)
    assert setup.problems() == []
    # The arrows and the grid that the node Preview draws must not get into the part.
    assert len(setup.triangles) == 12
    assert setup.area(setup.support == 7) == pytest.approx(100) and setup.area(setup.load == 1) == pytest.approx(100)


@pytest.mark.parametrize("bracket", (False, True))
def test_blocks_stand_from_top_to_bottom(bracket):
    if bracket:
        obj = starter.add_bracket(bpy.context, 1.0)
    else:
        starter.add_setup(obj := add_block(), 1.0)
    tree = obj.modifiers[0].node_group
    blocks = starter.blocks_of(tree)
    assert list(blocks) == ["Geometry", "Supports", "Loads", "Material", "Grid", "Drawing only"]
    order = [tree.nodes["Start"], *blocks.values(), tree.nodes["End"]]
    heights = [node.location.y for node in order]
    assert heights == sorted(heights, reverse=True) and {node.location.x for node in order} == {0.0}
    # The geometry goes through all of them, one after the other. The example makes its own.
    for above, below in list(pairwise(order))[bracket:]:
        assert below.inputs["Geometry"].links[0].from_node == above


def test_values_on_the_blocks():
    obj = add_block()
    starter.add_setup(obj, 1.0)
    blocks = starter.blocks_of(obj.modifiers[0].node_group)
    blocks["Supports"].inputs["Side"].default_value = "-Z"
    blocks["Supports"].inputs["Hold X"].default_value = False
    blocks["Loads"].inputs["Force"].default_value = (300.0, 0.0, 0.0)
    obj.update_tag()
    setup = setup_of(obj)
    assert setup.holds() == [6] and setup.area(setup.support == 6) == pytest.approx(400)
    assert setup.load_value[setup.load == 1][0] == pytest.approx((300.0, 0.0, 0.0))


def test_parts_have_blocks_of_their_own():
    first, second = add_block(), add_block()
    for obj in (first, second):
        starter.add_setup(obj, 1.0)
    one, other = (starter.blocks_of(obj.modifiers[0].node_group) for obj in (first, second))
    for step in ("Geometry", "Supports", "Loads"):
        assert one[step].node_tree != other[step].node_tree
    assert one["Material"].node_tree == other["Material"].node_tree


def test_panel_says_what_is_solved():
    bracket = starter.add_bracket(bpy.context, 1.0)
    assert result.describe_setup(setup_of(bracket)) == ("Held: 2 places", "Loaded: 1,000 N along -Z", "Grid: 2.5 mm cells")
    ops.forget_parts()
    seen = ops.look(bpy.context, bracket)
    assert seen.lines[0] == "Held: 2 places" and seen.fingerprint == setup_of(bracket).fingerprint()

    block = add_block()
    add_nodes(block, lambda group: group("Material"))
    assert result.describe_setup(setup_of(block))[:2] == ("Held: nothing yet", "Loaded: nothing yet")
    block.scale = (2, 1, 1)
    bpy.context.view_layer.update()
    ops.forget_parts()
    assert "Apply its scale" in ops.look(bpy.context, block).lines[0]


def test_panel_follows_the_scale_of_the_scene(tmp_path, scene):
    scene.unit_settings.scale_length = 1.0
    part = add_block((0.04, 0.01, 0.01))
    starter.add_setup(part, 1000.0)
    shown = add_result(tmp_path, part)
    shown[result.SETUP] = setup_of(part).fingerprint()
    ops.forget_parts()
    assert ops.look(bpy.context, part).lines[-1] == "Grid: 1.33 mm cells" and not ops.is_outdated(bpy.context, part, shown)
    ops._CHANGED.clear()
    ops.MORIS_OT_use_mm.execute(None, bpy.context)
    assert ops.look(bpy.context, part).lines[-1] == "Grid: 0.00133 mm cells" and ops.is_outdated(bpy.context, part, shown)

    # Behind its result the part is hidden and can not be read again.
    scene.unit_settings.scale_length = 1.0
    assert not ops.is_outdated(bpy.context, part, shown)
    part.hide_set(True)
    scene.unit_settings.scale_length = 0.001
    assert ops.is_outdated(bpy.context, part, shown)


def test_a_scene_in_mm_is_known(scene):
    assert read.in_mm(scene)
    scene.unit_settings.scale_length = 1.0
    assert not read.in_mm(scene)


def test_loads_of_two_nodes_stay_apart():
    def build(group):
        group("Support", group("Pick Side", Side="-X"))
        group("Force", group("Pick Side", Side="+X"), Force=(0, 0, -200.0))
        group("Pressure", group("Pick Side", Side="+Z"), Pressure=2.5)
        group("Material", Material="Steel")
        group("Grid", Cell_Size=2.0, Quadratic=False)

    obj = add_block()
    add_nodes(obj, build)
    setup = setup_of(obj)
    assert setup.problems() == []
    assert setup.loads() == [1, 2]
    assert setup.load_kind[setup.load == 1][0] == FORCE and setup.load_kind[setup.load == 2][0] == PRESSURE
    assert setup.load_value[setup.load == 2][0][0] == pytest.approx(2.5)
    assert setup.area(setup.load == 2) == pytest.approx(400)
    assert setup.material[0] == pytest.approx(nodes.MATERIALS["Steel"])
    assert setup.cell == pytest.approx(2.0) and setup.order.max() == 1


def problems_of(build) -> str:
    obj = add_block()
    add_nodes(obj, lambda group: (build(group), group("Material")))
    return "\n".join(setup_of(obj).problems())


def test_nodes_without_faces_are_named():
    def missed(group):
        group("Support", group("Pick Side", Side="-X"))
        group("Support", group("Pick Hole", Radius=3.0))
        group("Force", group("Pick Hole", Radius=3.0))
        group("Force", group("Pick Side", Side="+X"))

    found = problems_of(missed)
    assert "Support 2, in the order" in found and "Load 1, in the order" in found
    assert "Support 1" not in found and "Load 2" not in found


def test_faces_that_two_nodes_pick_are_refused():
    def twice(group):
        group("Support", group("Pick Side", Side="-X"))
        group("Force", group("Pick Side", Side="+X"))
        group("Pressure", group("Pick Side", Side="+X"))

    found = problems_of(twice)
    assert "Load 1, in the order" in found and "picked by two loads" in found


def test_an_open_mesh_is_refused():
    obj = add_block()
    mesh = bmesh.new()
    mesh.from_mesh(obj.data)
    mesh.faces.ensure_lookup_table()
    mesh.faces.remove(mesh.faces[0])
    mesh.to_mesh(obj.data)
    mesh.free()
    starter.add_setup(obj, 1.0)
    assert "not closed at 4 edges" in "\n".join(setup_of(obj).problems())


def test_grid_preview_matches_the_design():
    def build(group):
        group("Grid", Cell_Size=2.0)
        group("Preview", Show_Cells=True)

    obj = add_block()
    add_nodes(obj, build)
    setup = setup_of(obj)
    assert setup.elements == [25, 10, 10] and len(setup.triangles) == 12


def test_faces_inside_a_box():
    box = bpy.data.objects.new("Box", None)
    box.empty_display_type = "CUBE"
    box.location, box.scale = (20, 0, 0), (3, 8, 8)
    bpy.context.collection.objects.link(box)
    obj = add_block()
    add_nodes(obj, lambda group: group("Support", group("Pick Box", Box=box)))
    assert setup_of(obj).area(setup_of(obj).support == 7) == pytest.approx(100)  # only the end at x = 20 mm
    box.location = (-20, 0, 0)
    setup = setup_of(obj)
    held = setup.vertices[setup.triangles[setup.support == 7]]
    assert np.allclose(held[..., 0], -20)


def test_no_box_picks_nothing():
    obj = add_block()
    add_nodes(obj, lambda group: group("Support", group("Pick Box")))
    assert setup_of(obj).holds() == []


def test_marked_faces():
    obj = add_block()
    marks = obj.data.attributes.new("moris_mark_clamp", "BOOLEAN", "FACE")
    marks.data[2].value = True
    add_nodes(obj, lambda group: group("Support", group("Pick Marked", Name="clamp")))
    assert (setup_of(obj).support == 7).sum() == 2


def test_scene_in_metres(scene):
    scene.unit_settings.scale_length = 1.0
    obj = add_block((0.04, 0.01, 0.01))
    starter.add_setup(obj, 1000.0)
    setup = setup_of(obj)
    assert np.ptp(setup.vertices, axis=0) == pytest.approx([40, 10, 10])
    assert setup.problems() == [] and setup.cell == pytest.approx(40 / 30)


def test_a_stretched_part_is_refused():
    obj = add_block()
    obj.scale = (2, 1, 1)
    with pytest.raises(SetupError, match="Apply its scale"):
        setup_of(obj)


def add_result(folder, part, **more):
    """A result as the worker writes it: one square that moves up by 0.5 mm on one side."""
    np.savez(folder / "result.npz", points=np.array([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]], np.float32),
             loops=np.arange(4, dtype=np.int32), sizes=np.array([4], np.int32),
             displacement=np.array([[0, 0, 0], [0, 0, 0.5], [0, 0, 0.5], [0, 0, 0]], np.float32), stress=np.array([80.0], np.float32))
    report = {"result": "result.npz", "name": part.name, "compliance_J": 0.5, "volume_mm3": 4000.0, "largest_stress_MPa": 80.0,
              "largest_displacement_mm": 0.5, "cell_size_mm": 2.0, "seconds": 12.0,
              "regions": [{"id": "load_1", "kind": "force", "value": [0, 0, -1000.0]}], **more}
    return result.show(part, read.placement(part), folder, report, 1.0)


def test_result_is_colored_and_moved(tmp_path):
    part = add_block()
    shown = add_result(tmp_path, part)
    modifier = shown.modifiers[0]
    for name, value in (("Exaggerate", 10.0), ("Color Bar", False), ("Cell Edges", False)):
        result.set_input(modifier, name, value)
    shown.update_tag()
    bpy.context.view_layer.update()
    geometry = shown.evaluated_get(bpy.context.evaluated_depsgraph_get()).evaluated_geometry()
    assert max(vertex.co.z for vertex in geometry.mesh.vertices) == pytest.approx(5.0)
    assert "moris_color" in geometry.mesh.attributes
    # A second run replaces the mesh and keeps the settings.
    assert add_result(tmp_path, part) is shown
    assert len([o for o in bpy.data.objects if o.name.endswith("result")]) == 1


def test_blocks_of_a_result_stand_next_to_their_deck(tmp_path):
    part = add_block()
    starter.add_setup(part, 1.0)
    setup_of(part).write(tmp_path)
    assert worker.main([str(tmp_path), "--deck"]) == 0
    shown = add_result(tmp_path, part, deck="case/part.xml")
    tree = shown.modifiers[0].node_group
    blocks = outcome.blocks_of(tree)
    assert list(blocks) == ["Output file", "Load", "Movement", "Colors", "Totals", "Drawing only"]
    heights = [node.location.y for node in blocks.values()]
    assert heights == sorted(heights, reverse=True) and {node.location.x for node in blocks.values()} == {0.0}
    for above, below in pairwise(blocks.values()):
        assert below.inputs["Geometry"].links[0].from_node == above

    frames = {block: tree.nodes[f"Deck Result {block}"] for block in blocks}
    lines = {block: frame.text.as_string() for block, frame in frames.items()}
    for block, expected in {"Output file": ("part.exo", "VON_MISES"), "Load": ("PropTraction_load_1<", "-1000.0"),
                            "Movement": ("IQIUX<", "IQIUY<", "IQIUZ<"), "Colors": ("IQIVonMises<",),
                            "Totals": ("IQIStrainEnergy<", "IQIVolume<", "PropUnit<")}.items():
        assert all(words in lines[block] for words in expected) and "PropArea" not in lines[block], block
        assert part.name in frames[block].label
    # Each text ends above the next one. The part does not show its deck because of this.
    for above, below in pairwise(frames.values()):
        assert above.location.y - above.height >= below.location.y
    assert deck.tree_of(shown) is None and deck.tree_of(shown, shown=False) is None


def test_results_have_settings_and_texts_of_their_own(tmp_path):
    (tmp_path / "one.xml").write_text(DECK.format("one.exo"))
    (tmp_path / "two.xml").write_text(DECK.format("two.exo"))
    first, second = (add_result(tmp_path, add_block(), deck=name) for name in ("one.xml", "two.xml"))
    result.set_input(first.modifiers[0], "Highest", 50.0)
    assert result.get_input(second.modifiers[0], "Highest") == 0.0
    one, two = (obj.modifiers[0].node_group.nodes["Deck Result Output file"].text.as_string() for obj in (first, second))
    assert "one.exo" in one and "two.exo" in two


DECK = """<ParameterLists>
  <VIS>
    <General>
      <OutputMesh>
        <File_Name>./ | {}</File_Name>
      </OutputMesh>
    </General>
  </VIS>
</ParameterLists>
"""


def test_a_result_of_an_older_version_gets_the_blocks(tmp_path):
    part = add_block()
    shown = add_result(tmp_path, part)
    old = nodes.Group("Result", "All nodes in one group")
    old.input("Geometry", "geometry")
    old.menu("Show", {"Stress": 0.0, "Movement": 1.0}, "Stress", "FLOAT")
    for name, kind, value in (("Exaggerate", "float", 0.0), ("Lowest", "float", 0.0), ("Highest", "float", 0.0), ("Smooth Colors", "bool", True),
                              ("Cell Edges", "bool", True), ("Color Bar", "bool", True), ("Title", "string", ""), ("Units per mm", "float", 1.0)):
        old.input(name, kind, value)
    modifier = shown.modifiers[0]
    modifier.node_group = old.tree
    for name, value in (("Show", "Movement"), ("Highest", 7.0), ("Cell Edges", False), ("Color Bar", False)):
        result.set_input(modifier, name, value)
    assert add_result(tmp_path, part) is shown
    assert outcome.is_ours(modifier.node_group)
    assert [result.get_input(modifier, name) for name in ("Show", "Highest", "Cell Edges", "Color Bar", "Smooth Colors")] == [
        "Movement", 7.0, False, False, True]
    assert "1,000 N" in result.get_input(modifier, "Title")


def drawn(shown) -> tuple[float, float, legend.Legend | None]:
    """The largest movement along z and the brightest red as drawn now, and the legend."""
    depsgraph = bpy.context.evaluated_depsgraph_get()
    geometry = shown.evaluated_get(depsgraph).evaluated_geometry()  # the mesh lives as long as this does
    mesh = geometry.mesh
    return (max(vertex.co.z for vertex in mesh.vertices), max(entry.color[0] for entry in mesh.attributes["moris_color"].data),
            legend.legend_of(shown, depsgraph))


@pytest.fixture
def animated(tmp_path, scene):
    """A result with an animation over 48 frames, without wires, which would be higher than the part."""
    scene.frame_start, scene.frame_end, scene.render.fps = 1, 48, 24
    part = add_block()
    shown = add_result(tmp_path, part)
    result.set_input(shown.modifiers[0], "Cell Edges", False)
    bpy.context.view_layer.objects.active = part
    assert bpy.ops.moris_test.animate() == {"FINISHED"}
    return shown


@pytest.fixture(autouse=True, scope="module")
def buttons():
    """The operators under other names, because the add-on is not switched on in the tests."""
    made = [type(f"MORIS_TEST_OT_{name}", (cls,), {"bl_idname": f"moris_test.{name}"}) for name, cls in (
        ("animate", animate.MORIS_OT_animate), ("animate_remove", animate.MORIS_OT_animate_remove),
        ("save_clip", animate.MORIS_OT_save_clip), ("stop_clip", animate.MORIS_OT_stop_clip))]
    for cls in made:
        bpy.utils.register_class(cls)
    yield
    for cls in made:
        bpy.utils.unregister_class(cls)


def test_the_load_builds_up_and_goes_back(animated, scene):
    assert animate.package_of(animated) == "LOAD" and scene.frame_current == 1
    assert (scene.frame_start, scene.frame_end) == (1, 48)
    warp = result.get_input(animated.modifiers[0], "Exaggerate")
    assert warp == 1.0  # 0.5 mm on a part of 14 mm
    red = {}
    for frame, share in ((1, 0.0), (1 + 0.3 * 48, 0.5), (1 + 0.6 * 48, 1.0), (1 + 0.7 * 48, 1.0), (49, 0.0)):
        scene.frame_set(int(frame), subframe=frame % 1)
        height, red[share], shown = drawn(animated)
        assert height == pytest.approx(0.5 * warp * share, abs=1e-4)
        assert f"Shown at {100 * share:.0f}% of the load" in shown.notes
        assert shown.ticks[-1] == "80.0"  # the scale is that of the full load all the time
    assert red[0.0] < red[1.0]


def test_a_result_without_the_block_load_gets_it(tmp_path, scene):
    part = add_block()
    shown = add_result(tmp_path, part)
    modifier = shown.modifiers[0]
    result.set_input(modifier, "Exaggerate", 7.0)
    result.set_input(modifier, "Color Bar", False)
    name, texts = modifier.node_group.name, len(bpy.data.texts)
    modifier.node_group.nodes.remove(outcome.blocks_of(modifier.node_group)["Load"])
    bpy.context.view_layer.objects.active = shown
    assert bpy.ops.moris_test.animate() == {"FINISHED"}
    assert "Load" in outcome.blocks_of(modifier.node_group) and animate.package_of(shown) == "LOAD"
    assert (modifier.node_group.name, len(bpy.data.texts)) == (name, texts)
    assert (result.get_input(modifier, "Exaggerate"), result.get_input(modifier, "Color Bar")) == (7.0, False)


def test_long_scenes_get_loops(animated, scene):
    scene.frame_start, scene.frame_end = 10, 249  # 10 s
    animate.add(animated, scene, "LOAD")
    for loop in range(3):
        scene.frame_set(10 + 80 * loop)
        assert drawn(animated)[0] == pytest.approx(0.0, abs=1e-5)
        scene.frame_set(10 + 80 * loop + 50)
        assert drawn(animated)[0] == pytest.approx(0.5, abs=1e-4)


def test_removing_the_animation_leaves_the_result_as_it_was(animated, scene):
    scene.frame_set(1)
    assert bpy.ops.moris_test.animate_remove() == {"FINISHED"}
    bpy.context.view_layer.update()
    assert animate.package_of(animated) is None
    modifier = animated.modifiers[0]
    assert [result.get_input(modifier, name) for name in ("Share of Load", "Name the Load", "Exaggerate")] == [1.0, False, 0.0]
    assert drawn(animated)[2].notes == ()


def test_a_new_run_keeps_the_animation(animated, tmp_path, scene):
    assert add_result(tmp_path, animated[result.PART]) is animated
    scene.frame_set(1 + 12)
    assert animate.package_of(animated) == "LOAD" and 0.0 < drawn(animated)[0] < 0.5


@pytest.mark.parametrize("size, movement, expected", ((167.0, 0.32, 20.0), (100.0, 0.001, 5000.0), (10.0, 3.0, 1.0), (10.0, 0.0, 1.0)))
def test_the_exaggeration_fits_the_part(size, movement, expected):
    assert packages.fitting_exaggeration(size, movement) == pytest.approx(expected)


@pytest.fixture
def optimized(animated, tmp_path, monkeypatch):
    """The same result with three designs: the block with all, 60 % and 40 % of its height."""
    monkeypatch.setattr(ops, "run_folder", lambda part: tmp_path)
    (tmp_path / "designs").mkdir()
    entries = []
    for number, (share, stress) in enumerate(((1.0, 50.0), (0.6, 160.0), (0.4, 120.0))):
        with np.load(tmp_path / "result.npz") as data:
            arrays = dict(data)
        arrays["points"] = arrays["points"] * [1.0, 1.0, share]
        arrays["stress"] = np.full_like(arrays["stress"], stress)
        np.savez(tmp_path / f"designs/{number}.npz", **arrays)
        entries.append({"number": 3 * number, "file": f"{number}.npz", "compliance_J": 1.0 + number, "share": share, "volume_mm3": 4000 * share,
                        "largest_stress_MPa": stress})
    (tmp_path / designs.FILE).write_text(json.dumps({"seconds": 300.0, "cell_size_mm": 1.0, "designs": entries}), encoding="utf-8")
    return animated


def test_designs_follow_each_other(optimized, scene):
    modifier, title = optimized.modifiers[0], result.get_input(optimized.modifiers[0], "Title")
    before = [node.name for node in outcome.blocks_of(modifier.node_group).values()]
    assert bpy.ops.moris_test.animate(package="DESIGNS") == {"FINISHED"}
    assert animate.package_of(optimized) == "DESIGNS"
    blocks = outcome.blocks_of(modifier.node_group)
    assert list(blocks)[:3] == ["Output file", "Design", "Load"] and blocks["Load"].label == "2  Load"
    assert [node.name for node in modifier.node_group.nodes if node.select] == ["Result Design"]
    seen = []
    for frame in (1, 16, 30, 48):
        scene.frame_set(frame)
        height, _, shown = drawn(optimized)
        seen.append((round(height, 3), shown.notes, shown.ticks[-1]))
    full = seen[0][0]
    assert [height for height, *_ in seen] == pytest.approx([full, 0.6 * full, 0.4 * full, 0.4 * full], abs=1e-3)
    assert seen[0][1] == ("Starting shape, 4.0 cm³, 100% of the material", "Compliance 1.00 J, largest stress 50 MPa")
    assert seen[1][1] == ("Design 3, 2.4 cm³, 60% of the material", "Compliance 2.00 J, largest stress 160 MPa")
    assert {ticks for *_, ticks in seen} == {"160"}  # one scale for all designs
    assert "3 designs" in result.get_input(modifier, "Title") and "300 s" in result.get_input(modifier, "Title")
    assert "160 MPa" in modifier.node_group.nodes["Deck Result Design"].text.as_string()
    assert bpy.ops.moris_test.animate_remove() == {"FINISHED"}
    assert [node.name for node in outcome.blocks_of(modifier.node_group).values()] == before
    assert (result.get_input(modifier, "Title"), result.get_input(modifier, "Highest")) == (title, 0.0)
    assert drawn(optimized)[0] == pytest.approx(full, abs=1e-3)


def test_designs_need_an_optimization(animated, tmp_path, monkeypatch):
    monkeypatch.setattr(ops, "run_folder", lambda part: tmp_path)
    assert not packages.PACKAGES["DESIGNS"].offered(animated)
    with pytest.raises(RuntimeError, match="needs an optimization"):
        bpy.ops.moris_test.animate(package="DESIGNS")
    assert animate.package_of(animated) == "LOAD"  # the other animation stays


def test_hot_spots_get_their_color_first(animated, scene):
    assert bpy.ops.moris_test.animate(package="HOT_SPOTS") == {"FINISHED"}

    def colored() -> float:
        depsgraph = bpy.context.evaluated_depsgraph_get()
        geometry = animated.evaluated_get(depsgraph).evaluated_geometry()
        colors = [tuple(entry.color)[:3] for entry in geometry.mesh.attributes["moris_color"].data]
        return sum(max(color) - min(color) > 1e-3 for color in colors) / len(colors)

    shares = []
    for frame in (1, 12, 24, 40):
        scene.frame_set(frame)
        shares.append(colored())
    assert shares == sorted(shares) and shares[0] < 0.5 and shares[-1] == 1.0
    scene.frame_set(1)
    assert "Colored above 80 MPa" in drawn(animated)[2].notes


def test_a_result_with_older_groups_gets_the_current_ones(animated, scene):
    assert bpy.ops.moris_test.animate_remove() == {"FINISHED"}
    tree = animated.modifiers[0].node_group
    outcome.blocks_of(tree)["Colors"].inputs["Lowest"].default_value = 20.0
    for group in bpy.data.node_groups:
        if "moris_version" in group:
            group["moris_version"] = nodes.VERSION - 1
    assert bpy.ops.moris_test.animate(package="HOT_SPOTS") == {"FINISHED"}
    blocks = outcome.blocks_of(tree)
    assert blocks["Colors"].inputs["Lowest"].default_value == 20.0
    assert all(node.node_tree["moris_version"] == nodes.VERSION for name, node in blocks.items() if name != "Output file")
    scene.frame_set(1)
    assert drawn(animated)[2].notes[-1].startswith("Colored above")


def test_hot_spots_need_the_colors(animated):
    remove_block(animated.modifiers[0].node_group, "Colors")
    with pytest.raises(RuntimeError, match="needs the block Colors"):
        bpy.ops.moris_test.animate(package="HOT_SPOTS")


def test_the_turntable_turns_once(animated, scene):
    assert bpy.ops.moris_test.animate(package="TURNTABLE") == {"FINISHED"}

    def corner():
        geometry = animated.evaluated_get(bpy.context.evaluated_depsgraph_get()).evaluated_geometry()
        return geometry.mesh.vertices[0].co.copy()

    scene.frame_set(1)
    start = corner()
    scene.frame_set(25)
    middle = Vector([(low + high) / 2 for low, high in zip(animated.bound_box[0], animated.bound_box[6])])
    assert (corner().xy - (2 * middle - start).xy).length < 1e-3  # half a turn
    scene.frame_set(49)
    assert (corner() - start).length < 1e-3


@pytest.mark.parametrize("package", list(packages.PACKAGES))
def test_a_clip_shows_the_part_above_the_legend(optimized, tmp_path, scene, package):
    assert bpy.ops.moris_test.animate(package=package) == {"FINISHED"}
    animated = optimized
    picture = bpy.data.scenes.new("Clip")
    job = clip.describe(animated, scene, *animate.frames(scene), Euler((0.9, 0.2, 0.5)).to_quaternion(), package != "TURNTABLE", package)
    clip.set_up(picture, animated, json.loads(json.dumps(job)), tmp_path / "clip.mp4")
    assert (picture.frame_start, picture.frame_end, picture.render.fps) == (1, 48, 24)
    layer = picture.view_layers[0]
    layer.update()
    # The part is in the picture at the full load, and above the legend.
    for corner in animated.data.vertices:
        for height in (0.0, 0.5):
            x, y, _ = world_to_camera_view(picture, picture.camera, animated.matrix_world @ (corner.co + Vector((0.0, 0.0, height))))
            assert 0.0 < x < 1.0 and 0.49 < y < 1.0


def test_title_says_what_the_result_is(tmp_path):
    shown = add_result(tmp_path, add_block())
    text = result.title(result.report_of(shown))
    for expected in ("1,000 N along -Z", "0.5 J", "0.5 mm", "2 mm cells", "12 s"):
        assert expected in text


def test_legend_of_the_view_follows_the_nodes(tmp_path):
    shown = add_result(tmp_path, add_block())

    def look():
        shown.update_tag()
        bpy.context.view_layer.update()
        return legend.legend_of(shown, bpy.context.evaluated_depsgraph_get())

    stress = look()
    assert stress.quantity == "von Mises stress, MPa" and stress.ticks == ("0.0", "20.0", "40.0", "60.0", "80.0")
    assert "1,000 N along -Z" in stress.title[0] and stress.notes == ()
    for name, value in (("Show", "Movement"), ("Exaggerate", 10.0), ("Highest", 1.0)):
        result.set_input(shown.modifiers[0], name, value)
    movement = look()
    assert movement.quantity == "Movement, mm" and movement.ticks[-1] == "1.00"
    assert movement.notes == ("Movement drawn 10 times as large",)
    result.set_input(shown.modifiers[0], "Color Bar", False)
    assert look() is None


@pytest.mark.parametrize("lens", ("PERSP", "ORTHO"))
def test_legend_of_a_render_is_in_the_corner(tmp_path, scene, lens):
    """Wherever the camera is, the card covers the lower left of the picture and not the upper right."""
    part = add_block()
    shown = add_result(tmp_path, part)
    part.hide_render = True
    camera = bpy.data.objects.new("Camera", bpy.data.cameras.new("Camera"))
    camera.data.type, camera.data.ortho_scale = lens, 60.0
    camera.location, camera.rotation_euler = (60.0, -50.0, 40.0), (1.1, 0.1, 0.8)
    scene.collection.objects.link(camera)
    scene.camera = camera
    scene.render.engine, scene.cycles.samples = "CYCLES", 1
    scene.render.resolution_x, scene.render.resolution_y = 160, 90
    scene.render.film_transparent = True
    scene.render.filepath = str(tmp_path / "picture.png")

    def covered() -> np.ndarray:
        shown.update_tag()
        bpy.ops.render.render(write_still=True)
        image = bpy.data.images.load(scene.render.filepath, check_existing=False)
        return np.array(image.pixels[:]).reshape(90, 160, 4)[..., 3]

    with_legend = covered()
    result.set_input(shown.modifiers[0], "Color Bar", False)
    added = np.argwhere(with_legend - covered() > 0.5)  # row from below, column
    assert added.min(axis=0) == pytest.approx([2, 2], abs=2)
    assert added.max(axis=0)[0] <= 50 and added.max(axis=0)[1] <= 76


def test_a_result_older_than_the_part_is_noticed(tmp_path):
    part = add_block()
    starter.add_setup(part, 1.0)
    shown = add_result(tmp_path, part)
    assert not ops.is_outdated(bpy.context, part, shown)  # unknown, such as in a file of another version
    shown[result.SETUP] = setup_of(part).fingerprint()
    ops.forget_parts()

    def outdated() -> bool:
        ops.note_changes(bpy.context.scene, bpy.context.evaluated_depsgraph_get())
        return ops.is_outdated(bpy.context, part, shown)

    assert not outdated()
    force = part.modifiers[0].node_group.nodes["Loads"]
    force.inputs["Force"].default_value = (0, 0, -500)
    ops._CHANGED.add(part.name)  # Blender calls the handler only while the add-on is on
    assert outdated()
    force.inputs["Force"].default_value = (0, 0, -1000)
    ops._CHANGED.add(part.name)
    assert not outdated()


# --- the input deck next to the blocks ---------------------------------------------------------------------------


@pytest.fixture
def decks(monkeypatch):
    """The add-on is not switched on in the tests, so there are no preferences, and nothing calls the timer."""
    settings = SimpleNamespace(python=sys.executable, tools=tools_folder)
    monkeypatch.setattr(deck, "preferences", lambda _: settings)
    monkeypatch.setattr(deck, "_wait", 0.0)
    deck.stop()
    yield settings
    deck.stop()


def settle(*parts) -> None:
    """What the timer does until nothing is left to do."""
    bpy.context.view_layer.update()
    deck.follow(*map(deck.tree_of, parts))
    end = time.monotonic() + 60
    while (pause := deck.tick()) is not None:
        assert time.monotonic() < end
        time.sleep(min(pause, 0.05))


def part_with_deck():
    obj = add_block()
    starter.add_setup(obj, 1.0)
    tree = obj.modifiers[0].node_group
    deck.add(tree)
    return obj, tree


def texts(tree) -> dict[str, str]:
    return {step: tree.nodes[f"Deck {step}"].text.as_string() for step in starter.BLOCKS}


def test_deck_stands_next_to_the_blocks(decks, tmp_path):
    obj, tree = part_with_deck()
    settle(obj)
    whole, shown = tree[deck.MARK].as_string(), texts(tree)
    assert "PropFixed_support_7" in shown["Supports"] and "0.0;0.0;-1000.0" in shown["Loads"]
    assert ">PropYoungs<" in shown["Material"] and "number_of_elements_per_dimension" in shown["Grid"]
    assert "surface_mesh" in shown["Geometry"]
    for step in starter.BLOCKS:
        frame = tree.nodes[f"Deck {step}"]
        assert frame.location.y == tree.nodes[step].location.y and frame.location.x > starter.WIDTH
        assert "OUT OF DATE" not in frame.label
    # It is the input that a run would get.
    setup_of(obj).write(tmp_path)
    assert worker.main([str(tmp_path), "--deck"]) == 0
    assert whole == (tmp_path / "case/part.xml").read_text(encoding="utf-8")


def test_every_line_of_the_deck_is_somewhere(tmp_path):
    def build(group):
        group("Support", group("Pick Side", Side="-X"))
        group("Support", group("Pick Side", Side="-Z"), Hold_X=False, Hold_Y=False)
        group("Force", group("Pick Side", Side="+X"))
        group("Pressure", group("Pick Side", Side="+Z"), Pressure=2.0)
        group("Material")

    obj = add_block()
    add_nodes(obj, build)
    setup_of(obj).write(tmp_path)
    assert worker.main([str(tmp_path), "--deck"]) == 0
    lines = (tmp_path / "case/part.xml").read_text(encoding="utf-8").splitlines()
    found, others = deck.split("\n".join(lines))
    shown = [line.strip() for step in found.values() for line in step if line.strip().startswith("<")]
    assert len(shown) + others == len(lines) and set(shown) <= {line.strip() for line in lines}
    supports, loads = "\n".join(found["Supports"]), "\n".join(found["Loads"])
    assert "support_7" in supports and "support_4" in supports and "load_" not in supports
    assert "load_1" in loads and "load_2" in loads and "support_" not in loads


def test_deck_follows_the_part(decks):
    obj, tree = part_with_deck()
    settle(obj)
    loads = tree.nodes["Loads"]
    loads.inputs["Force"].default_value = (0.0, 250.0, 0.0)
    obj.update_tag()
    settle(obj)
    assert "0.0;250.0;0.0" in texts(tree)["Loads"]

    loads.inputs["Force"].default_value = (0.0, 0.0, 0.0)
    obj.update_tag()
    settle(obj)
    assert f"OUT OF DATE, {obj.name}: Load 1 is zero" in tree.nodes["Deck Loads"].label
    loads.inputs["Force"].default_value = (0.0, 250.0, 0.0)
    obj.update_tag()
    settle(obj)
    assert "OUT OF DATE" not in tree.nodes["Deck Loads"].label


def test_deck_is_written_only_after_a_change(decks, monkeypatch):
    obj, _ = part_with_deck()
    settle(obj)
    monkeypatch.setattr(deck.run.Run, "start", lambda *_: pytest.fail("The part is the same"))
    settle(obj)


def test_deck_says_that_python_is_missing(decks):
    decks.python = "/nothing/python"
    obj, tree = part_with_deck()
    settle(obj)
    assert f"OUT OF DATE, {obj.name}: Cannot start" in tree.nodes["Deck Grid"].label


def test_changes_are_noticed(decks, scene):
    obj, tree = part_with_deck()
    other = add_block()
    bpy.app.handlers.depsgraph_update_post.append(deck.note_changes)
    deck.stop()
    try:
        for changed in (obj, other):
            changed.update_tag()
        bpy.context.view_layer.update()
        assert list(deck._CHANGED) == [tree.name]
    finally:
        bpy.app.handlers.depsgraph_update_post.remove(deck.note_changes)


def test_deck_after_opening_a_file(decks, tmp_path):
    obj, tree = part_with_deck()
    settle(obj)
    before, name, part = texts(tree), tree.name, obj.name
    bpy.ops.wm.save_as_mainfile(filepath=str(tmp_path / "part.blend"))
    bpy.ops.wm.open_mainfile(filepath=str(tmp_path / "part.blend"))
    deck.restart()
    assert list(deck._CHANGED) == [name]
    obj, tree = bpy.data.objects[part], bpy.data.node_groups[name]
    assert texts(tree) == before
    tree.nodes["Grid"].inputs["Cell Size"].default_value = 5.0
    obj.update_tag()
    settle(obj)
    cells = f">{', '.join(map(str, setup_of(obj).elements))}<"
    assert cells in texts(tree)["Grid"] and cells not in before["Grid"]


def test_a_copy_gets_texts_of_its_own(decks):
    obj, tree = part_with_deck()
    settle(obj)
    before = texts(tree)
    twin = obj.copy()
    twin.data = obj.data.copy()
    bpy.context.collection.objects.link(twin)
    copy = twin.modifiers[0].node_group = tree.copy()
    copy.nodes["Loads"].inputs["Force"].default_value = (77.0, 0.0, 0.0)
    settle(twin)
    assert "77.0;0.0;0.0" in texts(copy)["Loads"]
    assert texts(tree) == before


@pytest.fixture
def handlers(decks):
    """What the add-on does when Blender reports a change."""
    bpy.app.handlers.depsgraph_update_post.append(deck.note_changes)
    yield
    bpy.app.handlers.depsgraph_update_post.remove(deck.note_changes)


def go_to(obj) -> None:
    """What a click on a part does."""
    for other in bpy.context.selected_objects:
        other.select_set(False)
    obj.select_set(True)
    bpy.context.view_layer.objects.active = obj


def copy_of(obj):
    """Like Shift D: the copy has the same tree."""
    go_to(obj)
    bpy.ops.object.duplicate()
    twin = bpy.context.object
    assert twin != obj and twin.modifiers[0].node_group == obj.modifiers[0].node_group
    return twin


def stretch(obj) -> None:
    """Make the shape itself longer, which is allowed, unlike a scale of the object."""
    for vertex in obj.data.vertices:
        vertex.co.x *= 2
    obj.data.update()


def titles(tree) -> str:
    return " ".join(tree.nodes[f"Deck {step}"].label for step in starter.BLOCKS)


def test_a_copy_that_cannot_run_does_not_speak_for_the_part(handlers):
    obj, tree = part_with_deck()
    settle(obj)
    twin = copy_of(obj)
    twin.scale = (2.0, 1.0, 1.0)
    settle()
    assert f"OUT OF DATE, {twin.name}: is stretched or mirrored" in titles(tree)
    go_to(obj)
    settle()
    assert "OUT OF DATE" not in titles(tree) and f"Input deck, loads: {obj.name}" in titles(tree)

    go_to(twin)
    settle()
    assert "OUT OF DATE" in titles(tree)
    bpy.ops.object.delete()
    settle()
    assert "OUT OF DATE" not in titles(tree) and f"Input deck, loads: {obj.name}" in titles(tree)


def test_the_deck_is_that_of_the_active_copy(handlers):
    obj, tree = part_with_deck()
    settle(obj)
    before = texts(tree)
    twin = copy_of(obj)
    stretch(twin)
    settle()
    longer = texts(tree)
    assert longer["Grid"] != before["Grid"] and f"grid: {twin.name}" in titles(tree)
    # A change of the other one, or nothing active, does not take the texts away from it.
    obj.location.y = 50.0
    settle()
    bpy.context.view_layer.objects.active = None
    settle(twin)
    assert texts(tree) == longer and f"grid: {twin.name}" in titles(tree)
    go_to(obj)
    settle()
    assert texts(tree) == before and f"grid: {obj.name}" in titles(tree)


def test_a_part_deleted_while_its_deck_is_written(handlers):
    obj, tree = part_with_deck()
    settle(obj)
    twin = copy_of(obj)
    stretch(twin)
    bpy.context.view_layer.update()
    end = time.monotonic() + 10
    while deck._CURRENT is None:
        assert deck.tick() is not None and time.monotonic() < end
    result_of_it = bpy.data.objects.new("Result", None)
    result_of_it[result.PART] = twin  # keeps the deleted part in the file
    name = twin.name
    bpy.ops.object.delete()
    assert name in bpy.data.objects
    settle()
    assert f"grid: {name}" not in titles(tree) and f"grid: {obj.name}" in titles(tree)


def test_hiding_the_deck_leaves_nothing(decks):
    obj, tree = part_with_deck()
    settle(obj)
    deck.remove(tree)
    assert not bpy.data.texts and not [node for node in tree.nodes if node.type == "FRAME"]
    assert deck.tree_of(obj) is None and deck.tree_of(obj, shown=False) == tree
    assert setup_of(obj).problems() == []


def remove_block(tree, name: str) -> None:
    node = outcome.blocks_of(tree)[name]
    source, targets = node.inputs["Geometry"].links[0].from_socket, [link.to_socket for link in node.outputs["Geometry"].links]
    tree.nodes.remove(node)
    for target in targets:
        tree.links.new(source, target)


@pytest.mark.parametrize("removed", (("Load",), ("Load", "Colors"), ("Movement",), ("Load", "Movement")))
def test_a_new_run_keeps_the_nodes_of_the_user(animated, tmp_path, removed):
    part, modifier = animated[result.PART], animated.modifiers[0]
    assert bpy.ops.moris_test.animate_remove() == {"FINISHED"}
    tree = modifier.node_group
    for name in removed:
        remove_block(tree, name)
    tree.nodes.new("GeometryNodeTransform").name = "Mine"
    assert add_result(tmp_path, part) == animated
    assert modifier.node_group == tree and "Mine" in tree.nodes
    assert not set(removed) & set(outcome.blocks_of(tree))
    assert bpy.ops.moris_test.animate() == {"FINISHED"}  # which needs the block Load, so it brings all of them back
    assert animate.package_of(animated) == "LOAD"
    assert ("Mine" in modifier.node_group.nodes) == ("Load" not in removed)


def follow(seconds: float = 40.0) -> None:
    """What the timer does in a window."""
    end = time.monotonic() + seconds
    while animate._follow() is not None:
        assert time.monotonic() < end
        time.sleep(0.05)


@pytest.fixture
def saving(animated, tmp_path, scene, monkeypatch):
    """A clip of 12 frames that has just been started, where an earlier one is already."""
    monkeypatch.setattr(ops, "run_folder", lambda part: tmp_path)
    scene.frame_end = 12
    (tmp_path / f"{bpy.path.clean_name(animated.name)}_load.mp4").write_bytes(b"earlier")
    names = ("scenes", "objects", "cameras", "lights", "worlds", "meshes", "node_groups")
    before = {name: len(getattr(bpy.data, name)) for name in names}
    assert bpy.ops.moris_test.save_clip() == {"FINISHED"}
    assert {name: len(getattr(bpy.data, name)) for name in names} == before  # nothing in the file of the user changes
    yield animate.CLIP
    if animate.is_saving():
        animate.CLIP.stop()
        follow()
    if bpy.app.timers.is_registered(animate._follow):
        bpy.app.timers.unregister(animate._follow)


def test_another_blender_saves_the_clip(saving, tmp_path, scene):
    folder = saving.folder
    assert animate.is_saving()
    with pytest.raises(RuntimeError, match="Another clip"):
        bpy.ops.moris_test.save_clip()
    # Opening another file does not end it.
    bpy.ops.wm.read_homefile(use_empty=True)
    assert bpy.app.timers.is_registered(animate._follow)
    follow()
    assert saving.error == "" and saving.done == {"frames": 12} and not folder.exists()
    film = bpy.data.movieclips.load(str(saving.path))
    assert (film.frame_duration, tuple(film.size)) == (12, (1080, 1080))


def test_a_stopped_clip_leaves_the_earlier_one(saving):
    folder = saving.folder
    assert bpy.ops.moris_test.stop_clip() == {"FINISHED"}
    follow()
    assert saving.error == "Stopped." and saving.path.read_bytes() == b"earlier" and not folder.exists()


def test_a_crash_of_the_other_blender_is_only_a_message(saving):
    saving._process.kill()
    follow()
    assert saving.error.startswith("It ended without a result.") and saving.path.read_bytes() == b"earlier"
