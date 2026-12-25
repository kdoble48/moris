import json

import numpy as np
import pytest

from moris_cad.regions import emulate, fit, geometry, helpers, phases, plan, selectors
from moris_cad.regions.obj import read_obj, write_obj
from moris_cad.regions.tests import shapes


def test_obj_round_trip(tmp_path):
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 2)
    write_obj(tmp_path / "b.obj", v, f)
    text = (tmp_path / "b.obj").read_text()
    assert "/" not in text and all(len(line.split()) == 4 for line in text.splitlines())
    v2, f2 = read_obj(tmp_path / "b.obj")
    assert np.array_equal(v, v2) and np.array_equal(f, f2)


def test_winding_and_distance():
    v, f = shapes.box([0, 0, 0], [2, 2, 2], 1)
    assert geometry.is_watertight(f)
    assert geometry.signed_volume(v, f) == pytest.approx(8.0)
    p = np.array([[0, 0, 0], [0.99, 0.99, 0.99], [1.01, 0, 0], [5, 5, 5]])
    assert geometry.inside(p, v, f).tolist() == [True, True, False, False]
    d, _ = geometry.point_triangle_distance(np.array([[2.0, 0, 0], [2.0, 2.0, 2.0], [0, 0, 0.5]]), v[f])
    assert d == pytest.approx([1.0, np.sqrt(3.0), 0.5])


def test_selectors_and_fit_selector():
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 3)
    left = selectors.select_faces(v, f, {"type": "plane", "point": [-1, 0, 0], "normal": [-1, 0, 0], "tol": 1e-9})
    assert len(left) == 18
    back = selectors.fit_selector(v, f, left)
    assert back["type"] == "plane" and np.array_equal(selectors.select_faces(v, f, back), left)
    part = left[:5]
    assert np.array_equal(selectors.select_faces(v, f, selectors.fit_selector(v, f, part)), part)
    ball = selectors.select_faces(v, f, {"type": "sphere", "center": [-1, 0, 0], "radius": 0.5})
    assert 0 < len(ball) < len(left) and set(ball) <= set(left)
    with pytest.raises(ValueError):
        selectors.select_faces(v, f, {"type": "face_ids", "ids": [10**6]})


def test_fit_recognizes_plane_cylinder_sphere():
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 2)
    ids = selectors.select_faces(v, f, {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0]})
    assert fit.classify_patch(v, f, ids)["type"] == "plane"
    v, f, wall = shapes.plate_with_hole(radius=0.3, segments=32)
    c = fit.classify_patch(v, f, wall)
    assert c["type"] == "cylinder" and c["radius"] == pytest.approx(0.3, rel=1e-6)
    assert abs(c["axis"][2]) == pytest.approx(1.0) and c["convex"] is False
    v, f = shapes.sphere(1.5, 3)
    cap = np.flatnonzero(v[f][:, :, 2].min(axis=1) > 0.9)
    s = fit.classify_patch(v, f, cap)
    assert s["type"] == "sphere" and s["radius"] == pytest.approx(1.5, rel=1e-6) and s["convex"] is True


def test_phase_table_bit_order_matches_moris():
    # geometry 0 is the most significant bit, bit = 1 on the positive side
    assert phases.entry_index([1, 0, 0]) == 4 and phases.entry_index([0, 0, 1]) == 1
    assert phases.entry_bits(6, 3) == [1, 1, 0]
    base = phases.default_base(["body"])
    assert base["table"] == [0, 1]
    table, new = phases.augment_phase_table(base["table"], [1, 1])
    # entries: body in -> 0 for all helper signs; body out -> helper 0 in: 2, helper 1 in: 3, else 1
    assert new == [2, 3] and table == [0, 0, 0, 0, 2, 2, 3, 1]
    assert phases.phase_table_string(table) == "0,0,0,0,2,2,3,1"
    assert phases.phase_map_string([0, 1]) == "0,0;1,1"
    # the pressure vessel example uses the identity table with 5 geometries:
    # vessel = 15 = 0b01111, and flipping geometry 2 gives 11, as in its side-set names
    assert phases.entry_index([0, 1, 1, 1, 1]) == 15 and phases.entry_index([0, 1, 0, 1, 1]) == 11


def test_side_set_names():
    assert phases.interface_side_set(0, 2) == "iside_b0_0_b1_2"
    assert phases.double_side_set(2, 0) == "dbl_iside_p0_0_p1_2"
    assert phases.domain_side_sets(4, 0) == ["SideSet_4_n_p0", "SideSet_4_c_p0"]
    assert phases.nonconformal_side_set("iside_b0_1_b1_0", "iside_b0_2_b1_0") == "ncss|iside_b0_1_b1_0|iside_b0_2_b1_0"


def test_offset_volume_is_closed_and_bisects_sharp_edges():
    v, f = shapes.box([0, 0, 0], [2, 2, 2], 4)
    ids = selectors.select_faces(v, f, {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0]})
    hv, hf = helpers.offset_volume(v, f, ids, 0.2, 0.2)
    assert geometry.is_watertight(hf)
    assert geometry.signed_volume(hv, hf) > 0
    # top stays 0.2 off the face; the rim follows the bisector, so it widens to 2.4
    assert hv[:, 0].max() == pytest.approx(1.2) and hv[:, 0].min() == pytest.approx(0.8)
    assert hv[:, 1].max() == pytest.approx(1.2) and hv[:, 1].min() == pytest.approx(-1.2)
    manifold3d = pytest.importorskip("manifold3d")
    m = manifold3d.Manifold(manifold3d.Mesh(hv.astype(np.float32), hf.astype(np.uint32)))
    assert m.status() == manifold3d.Error.NoError
    assert m.volume() == pytest.approx(geometry.signed_volume(hv, hf), rel=1e-5)


def _design(tmp_path, v, f, regions, domain=True):
    write_obj(tmp_path / "body.obj", v, f)
    design = {
        "schema": "moris-cad/1", "name": "t", "units": "m", "dimension": 3, "custom_key": {"keep": 1},
        "solids": [{"id": "body", "kind": "mesh", "file": "body.obj", "material": "steel"}],
        "regions": regions,
    }
    if domain:
        design["domain"] = {"origin": [-1.5, -1.5, -1.5], "size": [3, 3, 3], "elements": [30, 30, 30],
                            "initial_refinement": 0, "interface_refinement": 0}
    (tmp_path / "design.json").write_text(json.dumps(design))
    return design


def test_bracket_plan_names_and_samples(tmp_path):
    v, f, wall = shapes.plate_with_hole(size=(2.0, 1.0, 0.6), radius=0.3, segments=48)
    regions = [
        {"id": "clamp", "kind": "fixed", "solid": "body",
         "selector": {"type": "plane", "point": [-1, 0, 0], "normal": [-1, 0, 0], "tol": 1e-6}},
        {"id": "push", "kind": "traction", "solid": "body", "value": [0, 0, -1000.0],
         "selector": {"type": "sphere", "center": [1, 0, 0.3], "radius": 0.45}},
        {"id": "bore", "kind": "heat_flux", "solid": "body", "value": 50.0,
         "selector": {"type": "face_ids", "ids": wall.tolist()}},
    ]
    design = _design(tmp_path, v, f, regions)
    p, ctx = plan.plan_regions(design, tmp_path, tmp_path)
    by = {e["id"]: e for e in p["regions"]}
    assert [g["id"] for g in p["geometries"]] == ["body", "region_clamp_helper", "region_push_helper", "region_bore_helper"]
    assert len(p["phase_table"]) == 16 and p["phase_table"][:8] == [0] * 8
    assert by["clamp"]["side_sets"] == ["iside_b0_0_b1_2"]
    assert by["push"]["side_sets"] == ["iside_b0_0_b1_3"]
    assert by["bore"]["side_sets"] == ["iside_b0_0_b1_4"] and by["bore"]["double_side_set"] == "dbl_iside_p0_0_p1_4"
    assert by["bore"]["fit"]["type"] == "cylinder" and by["clamp"]["fit"]["type"] == "plane"
    # the hole is concave from outside, so the outward offset is capped below its radius (0.24), and the
    # wall beside the hole is only 0.2 thick, so the self-check halves the helper once and says so
    assert by["bore"]["helper"]["d_out"] == pytest.approx(0.12) and by["bore"]["helper"]["d_in"] == pytest.approx(0.125)
    assert any("'bore'" in w and "halved 1 time" in w for w in p["warnings"])
    assert any("'bore'" in w and "below two background elements" in w for w in p["warnings"])
    for e in p["regions"]:
        assert e["helper"]["watertight"] and (tmp_path / e["helper"]["file"]).exists()
    assert "<PhaseMap>" in p["moris"]["meshgen_geometries_xml"]
    assert p["surface_sets"] == {"body": ["iside_b0_0_b1_1", "iside_b0_0_b1_2", "iside_b0_0_b1_3", "iside_b0_0_b1_4"]}
    assert p["bulk_sets"] == {"body": ["HMR_dummy_n_p0", "HMR_dummy_c_p0"]}
    json.dumps(p)

    report = emulate.sampled_test(p, ctx, samples=6000, seed=1)
    assert report["accuracy"] == 1.0, report
    for rid in ("clamp", "push", "bore"):
        assert report["regions"][rid]["painted_hit"] > 50

    vox = emulate.voxel_test(p, ctx)
    h = 0.1
    for rid, r in vox["regions"].items():
        assert r["helper_faces"] > 0
        assert r["helper_max_distance_to_patch"] <= np.sqrt(3) * h
    assert vox["regions"]["clamp"]["helper_area"] == pytest.approx(by["clamp"]["area"], rel=0.05)
    assert vox["regions"]["clamp"]["position_area"] == pytest.approx(by["clamp"]["area"], rel=0.05)

    out = plan.apply_plan_to_design(design, p)
    assert out["custom_key"] == {"keep": 1} and out["regions"] == design["regions"]
    # helpers never join the part: "solids" is untouched, they are listed under their own key
    assert out["solids"] == design["solids"] and "csg" not in out
    assert [h["id"] for h in out["region_helpers"]] == [g["id"] for g in p["geometries"][1:]]
    assert all(h["helper_for"] and (tmp_path / h["file"]).exists() for h in out["region_helpers"])
    again, _ = plan.plan_regions(out, tmp_path, None)
    assert again["phase_table"] == p["phase_table"]


def test_domain_faces(tmp_path):
    # the body fills the domain in x: its end faces are domain side sets 4 and 2
    v, f = shapes.box([0, 0, 0], [3, 1, 1], 6)
    regions = [
        {"id": "wall", "kind": "fixed", "solid": "body",
         "selector": {"type": "plane", "point": [-1.5, 0, 0], "normal": [-1, 0, 0], "tol": 1e-6}},
        {"id": "pad", "kind": "traction", "solid": "body", "value": [0, 0, -1.0],
         "selector": {"type": "box", "min": [1.4, -0.6, -0.01], "max": [1.6, 0.6, 0.6]}},
    ]
    design = _design(tmp_path, v, f, regions)
    p, ctx = plan.plan_regions(design, tmp_path, tmp_path)
    by = {e["id"]: e for e in p["regions"]}
    assert by["wall"]["mapping"] == "domain_side_set" and by["wall"]["helper"] is None
    assert by["wall"]["side_sets"] == ["SideSet_4_n_p0", "SideSet_4_c_p0"]
    assert by["pad"]["mapping"] == "domain_helper"
    assert by["pad"]["side_sets"] == ["SideSet_2_n_p2", "SideSet_2_c_p2"]
    assert by["pad"]["continuity_double_side_set"] == "dbl_iside_p0_0_p1_2"
    assert p["material_phases"] == {"body": [0, 2]}
    assert p["phase_table"] == [2, 0, 1, 1]
    report = emulate.sampled_test(p, ctx, samples=4000, seed=2)
    assert report["accuracy"] == 1.0 and report["regions"]["pad"]["painted_hit"] > 20, report


def test_half_space_helper_has_a_band(tmp_path):
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 4)
    regions = [{"id": "end", "kind": "fixed", "solid": "body",
                "selector": {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0], "tol": 1e-6}}]
    design = _design(tmp_path, v, f, regions)
    p, ctx = plan.plan_regions(design, tmp_path, None, strategy="half_space")
    e = p["regions"][0]
    assert e["helper"]["type"] == "half_space" and e["side_sets"] == ["iside_b0_0_b1_2"]
    assert 'geom="plane"' in p["moris"]["meshgen_geometries_xml"]
    assert emulate.sampled_test(p, ctx, samples=4000)["accuracy"] == 1.0
    # scored without the band, the strip on the neighboring faces shows up as error
    strict = emulate.sampled_test(p, ctx, samples=4000, band=0.01)
    assert strict["regions"]["end"]["unpainted_claimed"] > 0
    p2, ctx2 = plan.plan_regions(design, tmp_path, None)
    assert emulate.sampled_test(p2, ctx2, samples=4000, band=0.01)["accuracy"] == 1.0


def test_thin_plate_position_selection_needs_normals(tmp_path):
    # a plate thinner than a grid cell: distance alone also picks the far side
    v, f = shapes.box([0, 0, 0], [2, 2, 0.12], 4)
    ids = selectors.select_faces(v, f, {"type": "plane", "point": [0, 0, 0.06], "normal": [0, 0, 1], "tol": 1e-9})
    rng = np.random.default_rng(0)
    top, _ = geometry.sample_surface(v, f[ids], 200, rng)
    centers = np.vstack([top, top * [1, 1, -1]])
    normals = np.vstack([np.tile([0, 0, 1.0], (200, 1)), np.tile([0, 0, -1.0], (200, 1))])
    by_distance = emulate.select_by_position(centers, v, f, ids, tol=0.15)
    with_normals = emulate.select_by_position(centers, v, f, ids, tol=0.15, normals=normals)
    assert by_distance.sum() == 400 and with_normals.sum() == 200


def test_errors(tmp_path):
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 2)
    bad = [{"id": "x", "kind": "fixed", "solid": "body", "selector": {"type": "sphere", "center": [9, 9, 9], "radius": 0.1}}]
    with pytest.raises(ValueError, match="picks no faces"):
        plan.plan_regions(_design(tmp_path, v, f, bad), tmp_path)
    bad[0]["kind"] = "glued"
    with pytest.raises(ValueError, match="unknown kind"):
        plan.plan_regions(_design(tmp_path, v, f, bad), tmp_path)


def test_contact_pair_between_two_solids(tmp_path):
    lower = shapes.box([0, 0, -0.55], [1, 1, 1], 3)
    upper = shapes.box([0, 0, 0.55], [1, 1, 1], 3)
    write_obj(tmp_path / "lower.obj", *lower)
    write_obj(tmp_path / "upper.obj", *upper)
    design = {
        "schema": "moris-cad/1", "name": "stack", "units": "m", "dimension": 3,
        "solids": [{"id": "lower", "kind": "mesh", "file": "lower.obj"}, {"id": "upper", "kind": "mesh", "file": "upper.obj"}],
        "regions": [
            {"id": "seat", "kind": "contact", "solid": "lower", "pair": "foot",
             "selector": {"type": "plane", "point": [0, 0, -0.05], "normal": [0, 0, 1], "tol": 1e-6}},
            {"id": "foot", "kind": "contact", "solid": "upper", "pair": "seat",
             "selector": {"type": "plane", "point": [0, 0, 0.05], "normal": [0, 0, -1], "tol": 1e-6}},
        ],
    }
    p, ctx = plan.plan_regions(design, tmp_path, None, thickness=0.04)
    by = {e["id"]: e for e in p["regions"]}
    # phases: lower 0, upper 1, void 2, void at seat 3, void at foot 4
    assert p["phase_names"] == ["lower", "upper", "void", "void_at_seat", "void_at_foot"]
    assert by["seat"]["side_sets"] == ["iside_b0_0_b1_3"] and by["foot"]["side_sets"] == ["iside_b0_1_b1_4"]
    assert by["seat"]["contact_set"] == "ncss|iside_b0_0_b1_3|iside_b0_1_b1_4"
    assert by["foot"]["contact_set"] == "ncss|iside_b0_1_b1_4|iside_b0_0_b1_3"
    assert len(p["phase_table"]) == 16
    assert emulate.sampled_test(p, ctx, samples=3000)["accuracy"] == 1.0
    # helpers thicker than the gap reach the other body; the self-check halves them until they do not
    p2, ctx2 = plan.plan_regions(design, tmp_path, None, thickness=0.3)
    assert any("halved" in w for w in p2["warnings"])
    assert emulate.sampled_test(p2, ctx2, samples=3000)["accuracy"] == 1.0


def test_helpers_do_not_change_the_part(tmp_path):
    """Review finding on PR 109: a unit cube with one painted load grew from 1.0 to 1.198."""
    v, f = shapes.box([0, 0, 0], [1, 1, 1], 2)
    regions = [{"id": "load", "kind": "traction", "solid": "body", "value": [0, 0, -1.0],
                "selector": {"type": "plane", "point": [0, 0, 0.5], "normal": [0, 0, 1], "tol": 1e-6}}]
    design = _design(tmp_path, v, f, regions, domain=False)
    p, _ = plan.plan_regions(design, tmp_path, tmp_path)
    out = plan.apply_plan_to_design(design, p)
    # what any other tool sees without a csg tree: the union of everything in "solids"
    volume = sum(geometry.signed_volume(*read_obj(tmp_path / s["file"])) for s in out["solids"])
    assert volume == pytest.approx(1.0)
    assert [s["id"] for s in out["solids"]] == ["body"]
    # a design written by the first version, with the helper inside "solids", is cleaned up
    old = dict(design, solids=design["solids"] + [{"id": "region_load_helper", "kind": "mesh",
                                                  "file": "region_load_helper.obj", "helper_for": "load"}])
    assert [s["id"] for s in plan.apply_plan_to_design(old, p)["solids"]] == ["body"]


def test_csg_without_base_model_warns(tmp_path):
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 2)
    regions = [{"id": "end", "kind": "fixed", "solid": "body",
                "selector": {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0], "tol": 1e-6}}]
    design = _design(tmp_path, v, f, regions)
    assert not any("csg" in w for w in plan.plan_regions(design, tmp_path)[0]["warnings"])
    design["csg"] = {"op": "difference", "args": ["body", "hole"]}
    assert any("csg tree" in w and "cut-outs are ignored" in w for w in plan.plan_regions(design, tmp_path)[0]["warnings"])
