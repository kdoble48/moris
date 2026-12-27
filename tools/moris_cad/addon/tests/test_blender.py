"""The nodes in Blender."""

import math

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")
import bmesh  # noqa: E402
from mathutils import Matrix  # noqa: E402

from moris_cad.addon.moris_blender import nodes, read, starter  # noqa: E402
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
