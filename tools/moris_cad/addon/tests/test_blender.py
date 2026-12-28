"""The nodes in Blender."""

import math

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")
import bmesh  # noqa: E402
from mathutils import Matrix  # noqa: E402

from moris_cad.addon.moris_blender import legend, nodes, ops, read, result, starter  # noqa: E402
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
    for name in nodes.GROUPS:
        tree = nodes.ensure(name)
        assert tree.links and all(link.is_valid for link in tree.links), name
        assert nodes.ensure(name) is tree


def test_example_bracket():
    setup = setup_of(starter.add_bracket(bpy.context, 1.0))
    report = check_mesh(setup.vertices, setup.triangles)
    assert report.ok, report.messages()
    # Two plates, the fillet between them, less three holes.
    exact = 80 * 40 * 10 + 50 * 40 * 10 + (1 - math.pi / 4) * 8**2 * 40 - 3 * math.pi * 2.75**2 * 10
    assert report.volume == pytest.approx(exact, rel=1e-3)
    assert setup.problems() == []
    assert setup.area(setup.support == 7) == pytest.approx(2 * 2 * math.pi * 2.75 * 10, rel=2e-3)
    assert setup.area(setup.load == 1) == pytest.approx(2 * math.pi * 2.75 * 10, rel=2e-3)
    assert setup.area(setup.keep > 0) == pytest.approx(3 * 2 * math.pi * 2.75 * 10, rel=2e-3)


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
        group("Keep", group("Pick Hole", Radius=3.0))

    found = problems_of(missed)
    assert "Keep 1, in the order" in found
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


def arrows_of(obj):
    """Where the arrows of the node Preview end, and where they point."""
    bpy.context.view_layer.update()
    arrow = 12 * 2 + 16 + 1  # a cylinder and a cone
    return [(tuple(item.matrix_world.translation), item.matrix_world.to_3x3().col[2].normalized())
            for item in bpy.context.evaluated_depsgraph_get().object_instances
            if item.is_instance and item.parent.original == obj and len(item.object.data.vertices) == arrow]


def test_arrow_of_a_force_stands_on_its_hole():
    (tip, direction), = arrows_of(starter.add_bracket(bpy.context, 1.0))
    # In the middle of the hole in the foot, on its upper side.
    assert tip == pytest.approx((80 - 4 * 2.75, 20, 10), abs=1e-3)
    assert tuple(direction) == pytest.approx((0, 0, -1), abs=1e-5)


def test_every_patch_of_a_force_has_an_arrow():
    def build(group):
        group("Force", group("Pick Side", Side="-X"), Force=(0, 0, -200.0))
        group("Force", group("Pick Side", Side="+X"), Force=(5.0, 0, 0))
        group("Preview")

    obj = add_block()
    add_nodes(obj, build)
    left, right = sorted(tip for tip, _ in arrows_of(obj))
    assert left == pytest.approx((-20, 0, 5)) and right == pytest.approx((20, 0, 0))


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


def add_result(folder, part):
    """A result as the worker writes it: one square that moves up by 0.5 mm on one side."""
    np.savez(folder / "result.npz", points=np.array([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]], np.float32),
             loops=np.arange(4, dtype=np.int32), sizes=np.array([4], np.int32),
             displacement=np.array([[0, 0, 0], [0, 0, 0.5], [0, 0, 0.5], [0, 0, 0]], np.float32), stress=np.array([80.0], np.float32))
    report = {"result": "result.npz", "name": part.name, "compliance_J": 0.5, "volume_mm3": 4000.0, "largest_stress_MPa": 80.0,
              "largest_displacement_mm": 0.5, "cell_size_mm": 2.0, "seconds": 12.0,
              "regions": [{"id": "load_1", "kind": "force", "value": [0, 0, -1000.0]}]}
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


def test_outline_follows_sharp_edges_only():
    obj = add_block()
    bpy.context.view_layer.objects.active = obj
    modifier = obj.modifiers.new("Moris Result", "NODES")
    modifier.node_group = nodes.ensure("Result")
    for name in ("Color Bar", "Cell Edges"):
        result.set_input(modifier, name, False)

    def points():
        obj.update_tag()
        bpy.context.view_layer.update()
        geometry = obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).evaluated_geometry()
        return len(geometry.mesh.vertices)

    # Each of the twelve edges of the block is a tube with a triangle at both ends. The diagonals of its sides are flat.
    assert points() == 8 + 12 * 6
    result.set_input(modifier, "Outline", False)
    assert points() == 8


def test_title_says_what_the_result_is(tmp_path):
    shown = add_result(tmp_path, add_block())
    text = result.title(result.report_of(shown[result.PART]))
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
    force = next(node for node in part.modifiers[0].node_group.nodes if node.type == "GROUP" and node.node_tree.name == "Moris Force")
    force.inputs["Force"].default_value = (0, 0, -500)
    ops._CHANGED.add(part.name)  # Blender calls the handler only while the add-on is on
    assert outdated()
    force.inputs["Force"].default_value = (0, 0, -1000)
    ops._CHANGED.add(part.name)
    assert not outdated()


def test_an_optimization_from_the_nodes():
    def build(group):
        group("Support", group("Pick Side", Side="-X"))
        group("Force", group("Pick Side", Side="+X"))
        group("Keep", group("Pick Side", Side="-X"), Depth=3.0)
        group("Material")
        group("Optimize", Material_to_Keep=0.4, Most_Designs=50)

    obj = add_block()
    add_nodes(obj, build)
    design = setup_of(obj).design()
    assert design["optimize"] == {"volume_fraction": pytest.approx(0.4), "max_iterations": 50, "perimeter_penalty": 0.5}
    (kept,) = design["keep"]
    assert kept["value"] == 3.0 and len(kept["selector"]["ids"]) == 2
    assert read.has_node(obj, "Optimize") and not read.has_node(add_block(), "Optimize")


def add_designs(folder, part, count):
    points = np.array([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]], np.float32)
    for number in range(1, count + 1):
        np.savez(folder / "design.npz", points=points * number, loops=np.arange(4, dtype=np.int32), sizes=np.array([4], np.int32),
                 displacement=np.ones((4, 3), np.float32), stress=np.zeros(1, np.float32))
        design = {"number": number, "file": "design.npz", "compliance_J": 1.0 / number, "share": 0.5}
        shown = result.add_design(part, read.placement(part), folder, design, 10.0, 1.0)
    return shown


def width_of(obj):
    bpy.context.view_layer.update()
    geometry = obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).evaluated_geometry()  # its mesh lives as long as this does
    return max(vertex.co.x for vertex in geometry.mesh.vertices)


def test_designs_of_an_optimization(tmp_path):
    part = add_block()
    add_result(tmp_path, part)
    shown = add_designs(tmp_path, part, 12)
    result.set_input(shown.modifiers["Moris Result"], "Cell Edges", False)
    chosen = shown.modifiers["Moris Designs"]
    assert width_of(shown) == 120  # the last one
    result.set_input(chosen, "Design", 3)
    shown.update_tag()
    assert width_of(shown) == 30
    words = legend.legend_of(shown, bpy.context.evaluated_depsgraph_get())
    assert words.quantity == "Movement, mm" and words.notes == ("Design 3, compliance 0.333 J, 50% of the material",)
    result.set_input(chosen, "Play", True)
    bpy.context.scene.frame_set(10)
    assert width_of(shown) == 100
    # The designs themselves are not in the scene, and a new run replaces them.
    assert not [obj for obj in bpy.context.scene.objects if " design " in obj.name]
    assert add_designs(tmp_path, shown[result.PART], 2) is shown
    assert len(shown["moris_designs"].objects) == 2


def test_optimized_shape_next_to_the_part(tmp_path):
    part = add_block()
    add_result(tmp_path, part)
    report = result.report_of(part)
    shape = {**report, "compliance_J": 0.9, "volume_mm3": 2400.0, "designs": 40, "seconds_optimization": 300.0, "unfinished": [], "files": {}}
    shown = result.show(part, read.placement(part), tmp_path, report | {"optimized": shape}, 1.0)
    assert shown == result.find(part, result.OPTIMIZED) and result.find(part, result.RESULT) is not None
    text = result.optimized_title(result.report_of(part))
    for expected in ("0.9 J, whole part 0.5 J", "2,400 mm³, whole part 4,000 mm³", "40 designs", "300 s"):
        assert expected in text
    assert "Unfinished" not in text
