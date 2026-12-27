"""STEP import and export, tested on files generated here with exactly known dimensions."""

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("OCP")

from moris_cad.step.errors import StepError
from moris_cad.step.export import export_step, write_document, write_shapes
from moris_cad.step.importer import import_step, inspect_step, load_faces, select_faces
from moris_cad.step.tessellate import count_bad_edges
from moris_cad.step.tools import TOOLS
from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy, BRepBuilderAPI_NurbsConvert
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.Interface import Interface_Static
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.XCAFDoc import XCAFDoc_DocumentTool

TILT = [0.0, math.sin(0.3), math.cos(0.3)]


def axis_at(point, direction=(0, 0, 1)):
    return gp_Ax2(gp_Pnt(*map(float, point)), gp_Dir(*map(float, direction)))


def cylinder(point, direction, radius, height):
    return BRepPrimAPI_MakeCylinder(axis_at(point, direction), radius, height).Solid()


def cut(shape, *tools):
    for tool in tools:
        shape = BRepAlgoAPI_Cut(shape, tool).Shape()
    return shape


def bracket():
    """An L bracket (mm) with a tilted through hole in the base and a blind hole in the wall."""
    base = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 100.0, 60.0, 10.0).Solid()
    wall = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 60.0, 60.0).Solid()
    body = BRepAlgoAPI_Fuse(base, wall).Shape()
    through = cylinder(np.array([60, 30, 5]) - 25 * np.array(TILT), TILT, 6.0, 50.0)
    blind = cylinder([10, 30, 40], [-1, 0, 0], 4.0, 5.0)
    # A slanted cut through a slab removes area / cos(angle) times thickness.
    volume = 60e3 + 36e3 - 6e3 - math.pi * 36 * 10 / math.cos(0.3) - math.pi * 16 * 5
    return cut(body, through, blind), volume


def write(path, *named):
    write_shapes(path, named)
    return path


def read_obj(path):
    """Read an OBJ the way Moris does: dimension from the spaces, single-precision numbers."""
    vertices, triangles = [], []
    for line in path.read_text().splitlines():
        assert line.count(" ") == 3 and "/" not in line
        kind, *values = line.split(" ")
        if kind == "v":
            vertices.append([np.float32(v) for v in values])
        else:
            assert kind == "f"
            triangles.append([int(v) - 1 for v in values])
    return np.array(vertices, float), np.array(triangles)


def mesh_volume(vertices, triangles):
    a, b, c = (vertices[triangles[:, i]] for i in range(3))
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6


def distance_to_axis(points, point, axis):
    offset = np.asarray(points) - point
    return np.linalg.norm(offset - np.outer(offset @ axis, axis), axis=1)


def test_bracket_is_watertight_and_keeps_its_holes(tmp_path):
    shape, volume = bracket()
    step = write(tmp_path / "bracket.step", ("bracket", shape))
    report = import_step(step, tmp_path / "out", grid_size=0.003)
    body = report["bodies"][0]

    vertices, triangles = read_obj(tmp_path / "out" / "bracket.obj")
    assert count_bad_edges(triangles) == 0
    assert body["exact_volume"] == pytest.approx(volume * 1e-9, rel=1e-6)
    assert mesh_volume(vertices, triangles) == pytest.approx(volume * 1e-9, rel=1e-3)
    assert vertices.min(0) == pytest.approx([0, 0, 0], abs=1e-9)
    assert vertices.max(0) == pytest.approx([0.1, 0.06, 0.06], rel=1e-6)

    holes = {h["kind"]: h for h in body["holes"]}
    assert len(body["holes"]) == 2
    assert holes["through"]["radius"] == pytest.approx(0.006)
    assert holes["through"]["axis"] == pytest.approx(TILT)
    offset = distance_to_axis([holes["through"]["center"]], [0.06, 0.03, 0.005], np.array(TILT))
    assert offset[0] == pytest.approx(0, abs=1e-9)
    assert holes["blind"]["radius"] == pytest.approx(0.004)
    assert np.abs(holes["blind"]["axis"]) == pytest.approx([1, 0, 0])
    assert holes["blind"]["depth"] == pytest.approx(0.005)


def test_every_triangle_lies_on_the_face_it_names(tmp_path):
    shape, _ = bracket()
    step = write(tmp_path / "bracket.step", ("bracket", shape))
    report = import_step(step, tmp_path / "out", grid_size=0.003)
    vertices, triangles = read_obj(tmp_path / "out" / "bracket.obj")
    faces = load_faces(tmp_path / "out" / "bracket.faces.json")
    owner = np.array(faces["triangle_face"])
    assert len(owner) == len(triangles)
    assert set(owner) == set(range(len(faces["faces"])))

    for face in faces["faces"]:
        own = vertices[triangles[owner == face["id"]]]
        normals = np.cross(own[:, 1] - own[:, 0], own[:, 2] - own[:, 0])
        centers = own.mean(axis=1)
        assert len(own) == face["triangle_count"]
        if face["surface"] == "plane":
            assert (own.reshape(-1, 3) - face["point"]) @ face["normal"] == pytest.approx(0, abs=1e-8)
            assert np.all(normals @ face["normal"] > 0)
        else:
            axis = np.array(face["axis"])
            corners = distance_to_axis(own.reshape(-1, 3), face["center"], axis)
            assert corners == pytest.approx(face["radius"], abs=1e-8)
            sag = face["radius"] - distance_to_axis(centers, face["center"], axis)
            assert sag.max() <= report["tolerance"] * 1.01
            # Outward normals of a hole point at its axis.
            to_axis = np.array(face["center"]) - centers
            assert np.all(np.einsum("ij,ij->i", normals, to_axis - np.outer(to_axis @ axis, axis)) > 0)


def test_smaller_grid_gives_a_closer_mesh_with_the_same_faces(tmp_path):
    shape, _ = bracket()
    step = write(tmp_path / "bracket.step", ("bracket", shape))
    coarse, fine = (
        import_step(step, tmp_path / name, grid_size=h) for name, h in (("coarse", 0.02), ("fine", 0.0005))
    )
    assert abs(fine["bodies"][0]["relative_volume_error"]) < abs(coarse["bodies"][0]["relative_volume_error"])
    a, b = (load_faces(tmp_path / n / "bracket.faces.json")["faces"] for n in ("coarse", "fine"))
    for x, y in zip(a, b, strict=True):
        x.pop("triangle_count"), y.pop("triangle_count")
        assert x == y


PRIMITIVES = [
    ("box", lambda: BRepPrimAPI_MakeBox(gp_Pnt(1, 2, 3), 4.0, 5.0, 6.0).Solid(),
     {"center": [3, 4.5, 6], "size": [4, 5, 6]}),
    ("sphere", lambda: BRepPrimAPI_MakeSphere(gp_Pnt(1, 2, 3), 4.0).Solid(),
     {"center": [1, 2, 3], "radius": 4}),
    ("cylinder", lambda: cylinder([1, 2, 3], [1, 0, 0], 2.0, 8.0),
     {"center": [5, 2, 3], "axis": [1, 0, 0], "radius": 2, "height": 8}),
    ("cone", lambda: BRepPrimAPI_MakeCone(axis_at([0, 0, 9], [0, 0, -1]), 3.0, 0.0, 6.0).Solid(),
     {"center": [0, 0, 6], "axis": [0, 0, -1], "radius": 3, "height": 6}),
    ("cone", lambda: BRepPrimAPI_MakeCone(axis_at([0, 0, 9], [0, 0, -1]), 0.0, 3.0, 6.0).Solid(),
     {"center": [0, 0, 6], "axis": [0, 0, 1], "radius": 3, "height": 6}),
    ("torus", lambda: BRepPrimAPI_MakeTorus(axis_at([1, 0, 0], [0, 1, 0]), 5.0, 1.0).Solid(),
     {"center": [1, 0, 0], "axis": [0, 1, 0], "major_radius": 5, "minor_radius": 1}),
]  # fmt: skip


@pytest.mark.parametrize("kind, make, params", PRIMITIVES)
def test_primitives_are_recognized_and_watertight(tmp_path, kind, make, params):
    step = write(tmp_path / "part.step", ("part", make()))
    report = import_step(step, tmp_path / "out", grid_size=1.0, units="mm", analytic=True)
    solid = json.loads((tmp_path / "out" / "design.json").read_text())["solids"][0]
    assert solid["kind"] == kind
    assert set(solid["params"]) == set(params)
    for key, value in params.items():
        assert solid["params"][key] == pytest.approx(value, abs=1e-9)
    vertices, triangles = read_obj(tmp_path / "out" / "part.obj")
    assert count_bad_edges(triangles) == 0
    assert mesh_volume(vertices, triangles) == pytest.approx(report["bodies"][0]["exact_volume"], rel=0.02)


def not_primitives():
    box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Solid()
    rotation = gp_Trsf()
    rotation.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.4)
    return {
        "box with a pocket": cut(box, BRepPrimAPI_MakeBox(gp_Pnt(3, 3, 5), 4.0, 4.0, 9.0).Solid()),
        "rotated box": box.Moved(TopLoc_Location(rotation)),
        "tube": cut(cylinder([0, 0, 0], [0, 0, 1], 5.0, 9.0), cylinder([0, 0, -1], [0, 0, 1], 3.0, 20.0)),
        "truncated cone": BRepPrimAPI_MakeCone(3.0, 1.0, 4.0).Solid(),
        "half cylinder": cut(
            cylinder([0, 0, 0], [0, 0, 1], 5.0, 9.0),
            BRepPrimAPI_MakeBox(gp_Pnt(0, -9, -1), 9.0, 18.0, 20.0).Solid(),
        ),
        "hollow ball": cut(BRepPrimAPI_MakeSphere(5.0).Solid(), BRepPrimAPI_MakeSphere(3.0).Solid()),
    }


@pytest.mark.parametrize("name", not_primitives())
def test_other_bodies_stay_meshes(tmp_path, name):
    step = write(tmp_path / "part.step", ("part", not_primitives()[name]))
    report = import_step(step, tmp_path / "out", grid_size=1.0, units="mm", analytic=True)
    body = report["bodies"][0]
    assert body["primitive"] is None
    assert json.loads((tmp_path / "out" / "design.json").read_text())["solids"][0]["kind"] == "mesh"
    vertices, triangles = read_obj(tmp_path / "out" / "part.obj")
    assert count_bad_edges(triangles) == 0
    assert mesh_volume(vertices, triangles) == pytest.approx(body["exact_volume"], rel=0.02)


def test_hole_kinds(tmp_path):
    """Drill points and round bottoms are blind; a bore through two lugs is two holes; fillets are none."""
    block = BRepPrimAPI_MakeBox(100.0, 40.0, 40.0).Solid()
    drill = cylinder([10, 20, 40], [0, 0, -1], 3.0, 20.0)
    point = BRepPrimAPI_MakeCone(axis_at([10, 20, 20], [0, 0, -1]), 3.0, 0.0, 2.0).Solid()
    ball_end = cylinder([30, 20, 40], [0, 0, -1], 4.0, 20.0)
    ball = BRepPrimAPI_MakeSphere(gp_Pnt(30, 20, 20), 4.0).Solid()
    gap = BRepPrimAPI_MakeBox(gp_Pnt(60, 10, -1), 50.0, 20.0, 50.0).Solid()
    cross = cylinder([80, -5, 20], [0, 1, 0], 5.0, 60.0)
    shape = cut(block, drill, point, ball_end, ball, gap, cross)
    fillet = BRepFilletAPI_MakeFillet(shape)
    edges = TopExp_Explorer(shape, TopAbs_EDGE)
    fillet.Add(1.0, TopoDS.Edge(edges.Current()))
    step = write(tmp_path / "part.step", ("part", fillet.Shape()))
    holes = inspect_step(step, units="mm")["bodies"][0]["holes"]
    found = sorted((h["kind"], round(h["radius"], 6), round(h["depth"], 6)) for h in holes)
    assert found == [("blind", 3, 20), ("blind", 4, 20), ("through", 5, 10), ("through", 5, 10)]


def as_splines(shape):
    """The same shape with every surface stored as a spline, as several CAD systems write it."""
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def test_spline_surfaces_are_recognized(tmp_path):
    shape, volume = bracket()
    step = write(
        tmp_path / "b.step",
        ("bracket", as_splines(shape)),
        ("rod", as_splines(cylinder([1, 2, 3], TILT, 5.0, 40.0))),
    )
    assert "B_SPLINE_SURFACE" in step.read_text() and "CYLINDRICAL_SURFACE" not in step.read_text()
    part, rod = inspect_step(step, units="mm")["bodies"]
    assert part["volume"] == pytest.approx(volume, rel=1e-6)
    assert sorted((h["kind"], round(h["radius"], 5)) for h in part["holes"]) == [("blind", 4), ("through", 6)]
    assert rod["primitive"]["kind"] == "cylinder"
    assert rod["primitive"]["params"]["center"] == pytest.approx(np.array([1, 2, 3]) + 20 * np.array(TILT))
    assert rod["primitive"]["params"]["height"] == pytest.approx(40)


def make_assembly(path):
    """Two placed instances of one bolt inside a sub-assembly, next to a plate."""
    document = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    tool = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())

    def named(label, name):
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name, True))
        return label

    def placed(x):
        move = gp_Trsf()
        move.SetTranslation(gp_Vec(x, 0, 0))
        return TopLoc_Location(move)

    bolt = named(tool.AddShape(cylinder([0, 0, 0], [0, 0, 1], 2.0, 10.0), False), "bolt M4")
    plate = named(
        tool.AddShape(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, -5), 50.0, 20.0, 5.0).Solid(), False), "Grundplatte ü"
    )
    bolts, top = named(tool.NewShape(), "bolts"), named(tool.NewShape(), "machine")
    named(tool.AddComponent(bolts, bolt, placed(10)), "bolt left")
    named(tool.AddComponent(bolts, bolt, placed(30)), "bolt right")
    named(tool.AddComponent(top, bolts, placed(5)), "bolts")
    named(tool.AddComponent(top, plate, placed(0)), "plate")
    tool.UpdateAssemblies()
    write_document(path, document)
    return path


def test_assembly_keeps_names_and_placements(tmp_path):
    report = import_step(make_assembly(tmp_path / "a.step"), tmp_path / "out", grid_size=1.0, units="mm")
    bodies = {b["id"]: b for b in report["bodies"]}
    assert set(bodies) == {"bolt_left", "bolt_right", "plate"}
    assert bodies["bolt_left"]["path"] == ["machine", "bolts", "bolt left"]
    assert bodies["bolt_left"]["primitive"]["params"]["center"] == pytest.approx([15, 0, 5])
    assert bodies["bolt_right"]["primitive"]["params"]["center"] == pytest.approx([35, 0, 5])
    vertices, _ = read_obj(tmp_path / "out" / "bolt_right.obj")
    assert (vertices.min(0) + vertices.max(0)) / 2 == pytest.approx([35, 0, 5], abs=1e-5)
    design = json.loads((tmp_path / "out" / "design.json").read_text())
    assert design["csg"]["op"] == "union" and set(design["csg"]["args"]) == set(bodies)


def test_equal_names_get_different_files(tmp_path):
    parts = [("Part", BRepPrimAPI_MakeBox(gp_Pnt(i * 5, 0, 0), 1.0, 1.0, 1.0).Solid()) for i in range(2)]
    step = write(tmp_path / "p.step", *parts, ("part", BRepPrimAPI_MakeSphere(1.0).Solid()))
    ids = [b["id"] for b in inspect_step(step)["bodies"]]
    assert len({i.lower() for i in ids}) == 3


def test_file_units_are_converted(tmp_path):
    shape = BRepPrimAPI_MakeBox(25.4, 50.8, 25.4).Solid()
    write(tmp_path / "mm.step", ("part", shape))
    assert Interface_Static.SetCVal_s("write.step.unit", "INCH")
    try:
        write(tmp_path / "inch.step", ("part", shape))
    finally:
        Interface_Static.SetCVal_s("write.step.unit", "MM")
    assert "INCH" in (tmp_path / "inch.step").read_text()
    results = [inspect_step(tmp_path / f, units="in") for f in ("mm.step", "inch.step")]
    assert results[1]["file_units"] == ["inch"]
    for result in results:
        assert result["bodies"][0]["primitive"]["params"]["size"] == pytest.approx([1, 2, 1])
        assert result["bodies"][0]["volume"] == pytest.approx(2)


def loose_faces(shape, skip=0):
    """The faces of a shape without shared edges, as some surface modelers write them."""
    builder, compound = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(compound)
    explorer, index = TopExp_Explorer(shape, TopAbs_FACE), 0
    while explorer.More():
        if index >= skip:
            builder.Add(compound, BRepBuilderAPI_Copy(explorer.Current()).Shape())
        explorer.Next()
        index += 1
    return compound


def test_loose_surfaces_are_sewn_and_open_ones_refused(tmp_path):
    shape, volume = bracket()
    closed = write(tmp_path / "closed.step", ("skin", loose_faces(shape)))
    report = import_step(closed, tmp_path / "out", grid_size=0.003)
    assert sum(b["exact_volume"] for b in report["bodies"]) == pytest.approx(volume * 1e-9, rel=1e-6)
    assert any("sewn" in w for w in report["warnings"])
    with pytest.raises(StepError, match="open surface"):
        import_step(write(tmp_path / "open.step", ("skin", loose_faces(shape, skip=1))), tmp_path / "out2")
    assert not (tmp_path / "out2" / "design.json").exists()


def test_select_faces_makes_a_region_selector(tmp_path):
    shape, _ = bracket()
    import_step(write(tmp_path / "b.step", ("bracket", shape)), tmp_path / "out", grid_size=0.003)
    path = tmp_path / "out" / "bracket.faces.json"
    vertices, triangles = read_obj(tmp_path / "out" / "bracket.obj")

    bore = select_faces(path, surface="cylinder", radius=0.006)
    assert bore["selector"]["type"] == "face_ids" and len(bore["faces"]) == 1
    points = vertices[triangles[bore["selector"]["ids"]]].reshape(-1, 3)
    assert distance_to_axis(points, [0.06, 0.03, 0.005], np.array(TILT)) == pytest.approx(0.006, abs=1e-8)

    back = select_faces(path, normal=[-2, 0, 0])
    assert vertices[triangles[back["selector"]["ids"]]][..., 0] == pytest.approx(0)
    assert select_faces(path, face_ids=back["faces"]) == back
    with pytest.raises(StepError, match="unknown face ids"):
        select_faces(path, face_ids=[99])
    with pytest.raises(StepError, match="at least one filter"):
        select_faces(path)


def test_select_the_face_nearest_to_a_point(tmp_path):
    shape = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 80, 40, 10).Shape()
    step = BRepAlgoAPI_Fuse(shape, BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 10), 10, 40, 30).Shape()).Shape()
    import_step(write(tmp_path / "l.step", ("l", step)), tmp_path / "out", units="mm")
    path = tmp_path / "out" / "l.faces.json"
    vertices, triangles = read_obj(tmp_path / "out" / "l.obj")
    # Two faces look along +x: the end of the plate at x = 80 and the front of the upright at x = 10.
    assert len(select_faces(path, normal=[1, 0, 0])["faces"]) == 2
    for x, point in ((80, [79, 20, 5]), (10, [12, 20, 30])):
        picked = select_faces(path, normal=[1, 0, 0], near=point)
        assert len(picked["faces"]) == 1
        assert vertices[triangles[picked["selector"]["ids"]]][..., 0] == pytest.approx(x)
    assert select_faces(path, near=[40, 20, 10.1])["faces"] == select_faces(path, normal=[0, 0, 1], near=[40, 20, 10])["faces"]
    with pytest.raises(StepError, match="equally near"):
        select_faces(path, near=[80, 20, 10])
    with pytest.raises(StepError, match="three numbers"):
        select_faces(path, near=[80, 20])


def test_face_map_of_a_changed_mesh_is_refused(tmp_path):
    import_step(write(tmp_path / "b.step", ("b", bracket()[0])), tmp_path / "out")
    with open(tmp_path / "out" / "b.obj", "a") as file:
        file.write("f 1 2 3\n")
    with pytest.raises(StepError, match="import the STEP file again"):
        load_faces(tmp_path / "out" / "b.faces.json")


def test_existing_design_is_not_replaced_by_accident(tmp_path):
    step = write(tmp_path / "b.step", ("b", bracket()[0]))
    import_step(step, tmp_path / "out")
    with pytest.raises(StepError, match="already exists"):
        import_step(step, tmp_path / "out")
    import_step(step, tmp_path / "out", overwrite=True)


@pytest.mark.parametrize("options", [{"grid_size": 0}, {"grid_size": float("nan")}, {"tolerance": -1}, {"units": "px"}, {"angle_deg": 0}])  # fmt: skip
def test_bad_options_are_refused(tmp_path, options):
    step = write(tmp_path / "b.step", ("b", bracket()[0]))
    with pytest.raises(StepError):
        import_step(step, tmp_path / "out", **options)


def test_unreadable_files_are_refused(tmp_path):
    with pytest.raises(StepError, match="not found"):
        inspect_step(tmp_path / "missing.step")
    (tmp_path / "text.step").write_text("not a STEP file")
    with pytest.raises(StepError):
        inspect_step(tmp_path / "text.step")


def design_file(tmp_path, solids, csg=None):
    design = {
        "schema": "moris-cad/1", "name": "part", "units": "m", "dimension": 3,
        "parameters": {"r": {"value": 0.2}}, "solids": solids,
    }  # fmt: skip
    if csg:
        design["csg"] = csg
    path = tmp_path / "design.json"
    path.write_text(json.dumps(design))
    return path


def test_export_and_import_agree(tmp_path):
    path = design_file(
        tmp_path,
        [
            {"id": "body", "kind": "box", "params": {"size": [2, 2, 1]}},
            {
                "id": "hole",
                "kind": "cylinder",
                "params": {"center": [0.5, 0, 0], "radius": {"$param": "r"}, "height": 3},
            },
        ],
        {"op": "difference", "args": ["body", "hole"]},
    )
    volume = 4 - math.pi * 0.04
    assert export_step(path, tmp_path / "part.step")["volume"] == pytest.approx(volume)
    body = inspect_step(tmp_path / "part.step")["bodies"][0]
    assert body["volume"] == pytest.approx(volume)
    assert body["holes"][0]["radius"] == pytest.approx(0.2)
    assert body["holes"][0]["center"] == pytest.approx([0.5, 0, 0], abs=1e-9)


def test_capsule_height_includes_round_ends(tmp_path):
    params = {"center": [1, 2, 3], "axis": [0, 1, 0], "radius": 0.5, "height": 3}
    path = design_file(tmp_path, [{"id": "c", "kind": "capsule", "params": params}])
    result = export_step(path, tmp_path / "c.step")
    assert result["volume"] == pytest.approx(math.pi * 0.25 * 2 + 4 / 3 * math.pi * 0.125)
    primitive = inspect_step(tmp_path / "c.step")["bodies"][0]["primitive"]
    assert primitive["kind"] == "capsule"
    for key, value in params.items():
        assert primitive["params"][key] == pytest.approx(value)


def test_export_refuses_what_it_cannot_write(tmp_path):
    mesh = {"id": "m", "kind": "mesh", "file": "m.obj"}
    with pytest.raises(StepError, match="'m' is a mesh"):
        export_step(design_file(tmp_path, [mesh]), tmp_path / "x.step")
    apart = [
        {"id": n, "kind": "sphere", "params": {"center": [x, 0, 0], "radius": 1}}
        for n, x in (("a", 0), ("b", 5))
    ]
    with pytest.raises(StepError):
        export_step(
            design_file(tmp_path, apart, {"op": "intersection", "args": ["a", "b"]}), tmp_path / "x.step"
        )
    assert not (tmp_path / "x.step").exists()


def test_tools_return_json(tmp_path):
    step = str(write(tmp_path / "b.step", ("b", bracket()[0])))
    out = str(tmp_path / "out")
    json.dumps(TOOLS["step_inspect"](step))
    report = TOOLS["step_import"](step, out, grid_size=0.005)
    json.dumps(TOOLS["step_select_faces"](report["bodies"][0]["faces"], surface="cylinder"))


def test_command_line_prints_only_json(tmp_path):
    step = write(tmp_path / "b.step", ("b", bracket()[0]))
    command = [sys.executable, "-m", "moris_cad.step"]
    environment = os.environ | {"PYTHONPATH": str(Path(__file__).parents[3])}
    done = subprocess.run(
        [*command, "import", step, tmp_path / "out"], capture_output=True, text=True, env=environment
    )
    assert done.returncode == 0, done.stderr
    assert json.loads(done.stdout)["bodies"][0]["id"] == "b"
    failed = subprocess.run(
        [*command, "inspect", tmp_path / "none.step"], capture_output=True, text=True, env=environment
    )
    assert failed.returncode == 1 and failed.stderr.startswith("error: ")
