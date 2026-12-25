"""Scenes and pictures, in a Blender without a window (the ``bpy`` package)."""

import json

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")

from moris_cad.results import colormap, package, scene_bpy, tools  # noqa: E402

from . import exodus_files  # noqa: E402
from .test_reader import BEAM, MAT1, SANDWICH, write_iterations  # noqa: E402


@pytest.fixture(autouse=True)
def empty_blender():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def pixels(file):
    """Linear RGB, rows from bottom to top."""
    image = bpy.data.images.load(str(file))
    data = np.array(image.pixels[:]).reshape(image.size[1], image.size[0], 4)[:, :, :3]
    srgb = data
    return np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)


def objects(root, kind="block"):
    return sorted((o for o in root.all_objects if o.get("moris_kind") == kind), key=lambda o: o["moris_step"])


def legend_text(root):
    return [o.data.body for o in root.all_objects if "moris_legend" in o and o.type == "FONT"]


def test_mat1_colors_range_and_picture(tmp_path):
    header, arrays = package.build(MAT1)
    root = scene_bpy.build(header, arrays)
    mesh = objects(root)[0].data
    assert len(mesh.polygons) == 11148 and not mesh.validate()
    values = np.array([v.value for v in mesh.attributes["T[K]"].data])
    color = np.array([v.color[:3] for v in mesh.color_attributes[scene_bpy.COLOR].data])
    assert values.min() == np.float32(767.9002685546875) and values.max() == np.float32(3114.41943359375)
    assert np.allclose(color[values.argmin()], colormap.linear("440154"), atol=1e-6)
    assert np.allclose(color[values.argmax()], colormap.linear("fde725"), atol=1e-6)
    assert {"767.9", "3114", "T[K]"} <= set(legend_text(root))

    picture = pixels(scene_bpy.render(root, str(tmp_path / "mat1.png"), width=640, samples=4))
    assert picture.shape == (400, 640, 3)
    # The hot tip is on the left and the cold end on the right of the model. The median ignores blended edge pixels.
    model = picture[:, :460]
    colored = np.abs(model - colormap.linear("f7f7f7")).max(axis=2) > 0.1
    columns = np.flatnonzero(colored.any(axis=0))
    cold = model[:, columns[-3]][colored[:, columns[-3]]]
    assert np.allclose(np.median(cold, axis=0), colormap.linear("440154"), atol=0.04)


def test_rendered_color_matches_the_value(tmp_path):
    """The middle of a linear 0..1 field must have the middle color, also between far-apart nodes."""
    exodus_files.write(tmp_path / "a.exo", [(0, 0), (1, 0), (1, 1), (0, 1)], [("b", "QUAD4", [[0, 1, 2, 3]])], times=[0],
                       nodal={"T": [[0, 1, 1, 0]]})
    root = scene_bpy.build(*package.build(tmp_path / "a.exo"))
    camera = next(o for o in root.all_objects if o.type == "CAMERA")
    x = int(640 * (0.5 + (0.5 - camera.location.x) / camera.data.ortho_scale))
    picture = pixels(scene_bpy.render(root, str(tmp_path / "a.png"), width=640, samples=4))
    assert np.allclose(picture[200, x], colormap.linear("21918c"), atol=0.02)


def test_missing_values_are_gray(tmp_path):
    exodus_files.write(tmp_path / "a.exo", [(0, 0), (1, 0), (1, 1), (0, 1)], [("b", "QUAD4", [[0, 1, 2, 3]])], times=[0],
                       nodal={"T": [[0, 1, np.nan, np.nan]]})
    root = scene_bpy.build(*package.build(tmp_path / "a.exo"))
    camera = next(o for o in root.all_objects if o.type == "CAMERA")
    x = int(640 * (0.5 + (0.5 - camera.location.x) / camera.data.ortho_scale))
    picture = pixels(scene_bpy.render(root, str(tmp_path / "a.png"), width=640, samples=4))
    assert np.allclose(picture[200, x], colormap.linear(colormap.MISSING_COLOR), atol=0.02)


def test_time_steps_deform_and_play(tmp_path):
    exodus_files.cantilever(tmp_path / "beam.exo")
    header, arrays = package.build(tmp_path / "beam.exo")
    assert header["displacement"] == ["UX", "UY", "UZ"] and header["default_field"] == "UX"
    root = scene_bpy.build(header, arrays, field="UZ", displacement_scale=20, frames_per_step=5)
    scene = bpy.context.scene
    steps = objects(root)
    assert len(steps) == 4
    for frame in range(1, 21):
        scene.frame_set(frame)
        assert [not o.hide_render for o in steps] == [(frame - 1) // 5 == i for i in range(4)], frame
        assert [o.hide_render for o in steps] == [o.hide_viewport for o in steps]

    scene.frame_set(16)
    deformed = steps[3].evaluated_get(bpy.context.evaluated_depsgraph_get()).to_mesh()
    lowest = min(v.co.z for v in deformed.vertices)
    assert lowest == pytest.approx(20 * -0.05, abs=1e-5)  # the tip moves down by 0.05
    assert steps[3].data.shape_keys.key_blocks[scene_bpy.SHAPE_KEY].slider_max == 10

    pictures = [pixels(scene_bpy.render(root, str(tmp_path / f"{i}.png"), step=i, width=320, samples=2)) for i in (0, 3)]
    assert np.abs(pictures[0] - pictures[1]).max() > 0.3


def test_mesh_may_change_between_iterations(tmp_path):
    write_iterations(tmp_path)
    root = scene_bpy.build(*package.build(tmp_path / "run.exo"))
    assert [len(o.data.polygons) for o in objects(root)] == [6, 10, 14, 46]
    labels = [o.data.body for o in root.all_objects if o.name.startswith("Step label")]
    assert "iteration 10, time 1000" in labels


def test_switching_field_and_side_sets(tmp_path):
    header, arrays = package.build(MAT1)
    root = scene_bpy.build(header, arrays)
    scene_bpy.set_field(root, "matNum", (0, 4), "coolwarm")
    assert {"0", "4", "matNum"} <= set(legend_text(root)) and "T[K]" not in legend_text(root)
    with pytest.raises(ValueError, match="no field"):
        scene_bpy.set_field(root, "nope")

    root = scene_bpy.build(*package.build(SANDWICH))
    blocks, sides = (bpy.data.collections[f"sandwich {kind}"] for kind in ("blocks", "side sets"))
    assert (blocks.hide_render, sides.hide_render) == (False, True)
    assert set(legend_text(root)) == {"meat", "bottom_bread", "top_bread"}
    scene_bpy.set_show(root, "side_sets")
    assert (blocks.hide_render, sides.hide_render) == (True, False)
    assert set(legend_text(root)) == {"pos_y_side", "pos_z_side", "meat_top_side"}


def test_side_sets_of_a_2d_mesh_are_visible_in_a_picture(tmp_path):
    root = scene_bpy.build(*package.build(BEAM), show="side_sets")

    def pixels_of(color):
        picture = pixels(scene_bpy.render(root, str(tmp_path / "a.png"), width=640, samples=4))
        return (np.abs(picture[:, :460] - colormap.linear(color)).max(axis=2) < 0.05).sum()

    assert pixels_of("fde725") > 200  # the field is 1 along the top edge
    assert pixels_of("440154") > 200  # and 0 along the bottom edge
    scene_bpy.set_field(root, None)
    assert pixels_of("fde725") == 0


def test_element_field_and_reserved_name(tmp_path):
    coords, conn = exodus_files.hex_grid(2, 1, 1)
    exodus_files.write(tmp_path / "a.exo", coords, [("b", "HEX8", conn)], times=[0], nodal={"position": [np.arange(12.0)]},
                       elemental={"E": [[[1.0, 2.0]]]})
    root = scene_bpy.build(*package.build(tmp_path / "a.exo"), field="E")
    mesh = objects(root)[0].data
    assert mesh.attributes["E"].domain == "FACE"
    assert mesh.color_attributes.active_color.name == scene_bpy.COLOR
    assert np.allclose([tuple(v.co) for v in mesh.vertices], coords[np.unique(conn)])  # not overwritten by the field
    scene_bpy.set_field(root, "position")


def test_rendering_restores_the_scene(tmp_path):
    scene = bpy.context.scene
    before = (scene.render.engine, scene.render.resolution_x, scene.view_settings.view_transform, scene.world)
    root = scene_bpy.build(*package.build(BEAM))
    scene_bpy.render(root, str(tmp_path / "a.png"), width=160, samples=1)
    assert (scene.render.engine, scene.render.resolution_x, scene.view_settings.view_transform, scene.world) == before


def test_tool_renders_in_a_separate_blender(tmp_path):
    result = tools.results_render(str(MAT1), str(tmp_path), field="T[K]")
    json.dumps(result)
    assert result["range"] == [767.9002685546875, 3114.41943359375]
    assert (tmp_path / "mat1.png").stat().st_size > 10_000
    bpy.ops.wm.open_mainfile(filepath=result["blend"])
    assert "zone00000" in bpy.data.objects


def test_code_for_an_open_blender_leaves_the_scene_alone(tmp_path):
    before = set(bpy.context.scene.objects)
    names = {}
    exec(tools.results_blender_code(str(SANDWICH), str(tmp_path))["code"], names)
    assert names["result"]["objects"] == 6
    assert set(bpy.data.scenes["Scene"].objects) == before
    assert "Moris sandwich" in bpy.data.scenes
