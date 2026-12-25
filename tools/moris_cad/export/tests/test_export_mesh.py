"""Checks, repair, primitives and design merging. No Blender needed."""

import json
import re

import numpy as np
import pytest
from moris_cad.export import ExportError
from moris_cad.export.checks import check_mesh, overlapping_boxes
from moris_cad.export.design import merge_design, write_design
from moris_cad.export.obj import format_obj, read_obj
from moris_cad.export.primitives import distance, fit
from moris_cad.export.repair import flip_slivers, repair_mesh


def cube(size=1.0, center=(0, 0, 0)):
    v = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], dtype=float) - 0.5
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    t = [tri for a, b, c, d in quads for tri in ((a, b, c), (a, c, d))]
    return v * size + center, np.array(t)


def join(*meshes):
    offsets = np.cumsum([0] + [len(v) for v, _ in meshes])
    return np.vstack([v for v, _ in meshes]), np.vstack([t + o for (_, t), o in zip(meshes, offsets)])


def defects(v, t):
    return {k for k, n in check_mesh(v, t).counts.items() if n}


def test_sound_cube():
    report = check_mesh(*cube(2, (1, 2, 3)))
    assert report.ok and report.shells == 1
    assert report.volume == pytest.approx(8)
    assert report.bounds == [[0, 1, 2], [2, 3, 4]]


def test_missing_face():
    v, t = cube()
    report = check_mesh(v, t[2:])
    assert report.counts["open_edges"] == 4
    assert "open edge" in report.messages()[0]
    assert defects(v, t[2:]) == {"open_edges"}


def test_flipped_triangles():
    v, t = cube()
    one = t.copy()
    one[3] = one[3, ::-1]
    assert check_mesh(v, one).counts["flipped_triangles"] == 1
    assert check_mesh(v, t[:, ::-1]).counts["flipped_triangles"] == 12


def test_cavity_must_point_inwards():
    outer, (v, t) = cube(3), cube(1)
    good = check_mesh(*join(outer, (v, t[:, ::-1])))
    assert good.ok and good.shells == 2 and good.volume == pytest.approx(26)
    assert check_mesh(*join(outer, (v, t))).counts["flipped_triangles"] == 12


def test_one_sided_surface_ends():
    n, v, t = 12, [], []
    for i in range(n):
        a = 2 * np.pi * i / n
        for w in (-0.3, 0.3):
            r = 1 + w * np.cos(a / 2)
            v.append([r * np.cos(a), r * np.sin(a), w * np.sin(a / 2)])
    for i in range(n):
        a, b = 2 * i, 2 * i + 1
        c, d = (2 * i + 2, 2 * i + 3) if i < n - 1 else (1, 0)
        t += [(a, c, b), (b, c, d)]
    assert "flipped_triangles" in defects(np.array(v), np.array(t))


@pytest.mark.parametrize("offset", [(0.5, 0.5, 0.5), (0.3, 0.2, 0.1), (0.5, 0, 0)])
def test_crossing_shells(offset):
    assert "self_intersections" in defects(*join(cube(), cube(1, offset)))


def test_separate_shells_are_fine():
    assert defects(*join(cube(), cube(1, (3, 0, 0)))) == set()


def test_same_shell_twice():
    assert "duplicate_triangles" in defects(*join(cube(), cube()))


def test_detail_lost_in_single_precision():
    v, t = cube(1e-3, (1e6, 0, 0))
    assert "zero_area_triangles" in defects(v, t)


def test_box_tree_matches_brute_force():
    rng = np.random.default_rng(1)
    for n in (2, 3, 100):
        low = rng.random((n, 3))
        high = low + rng.random((n, 3)) * 0.4
        i, j = np.triu_indices(n, 1)
        hit = ((low[i] <= high[j]) & (low[j] <= high[i])).all(axis=1)
        found = overlapping_boxes(low, high)
        assert len(found) == hit.sum()
        assert set(map(tuple, found.tolist())) == set(zip(i[hit].tolist(), j[hit].tolist()))


def test_repair_fills_hole_and_orients():
    v, t = cube(2)
    t = t[2:, ::-1].copy()
    t[0] = t[0, ::-1]
    v, t, notes = repair_mesh(v, t)
    assert check_mesh(v, t).ok and check_mesh(v, t).volume == pytest.approx(8)
    assert any("filled a hole with 4 edges" in n for n in notes)


def test_repair_fills_concave_hole():
    # An L-shaped prism without its lid.
    outline = np.array([[0, 0], [2, 0], [2, 1], [1, 1], [1, 2], [0, 2]], dtype=float)
    n = len(outline)
    v = np.vstack([np.column_stack([outline, np.full(n, z)]) for z in (0.0, 1.0)])
    t = [(0, 2, 1), (0, 3, 2), (0, 4, 3), (0, 5, 4)]
    for i in range(n):
        j = (i + 1) % n
        t += [(i, j, j + n), (i, j + n, i + n)]
    v, t, _ = repair_mesh(v, np.array(t))
    assert check_mesh(v, t).ok and check_mesh(v, t).volume == pytest.approx(3)


def test_repair_welds_separate_faces():
    v, t = cube()
    v, t, notes = repair_mesh(v[t].reshape(-1, 3), np.arange(36).reshape(-1, 3))
    assert len(v) == 8 and check_mesh(v, t).ok
    assert "merged 28 duplicate vertices" in notes


def test_repair_does_not_guess_about_crossings():
    v, t, _ = repair_mesh(*join(cube(), cube(1, (0.3, 0.2, 0.1))))
    assert "self_intersections" in defects(v, t)


def test_flat_triangle_is_recut():
    v, t = cube()
    a, b, c = t[0]
    v = np.vstack([v, (v[a] + v[b]) / 2])
    # The neighbour across a-b keeps the whole side, so a flat triangle fills the gap.
    t = np.vstack([t[1:], [(a, 8, c), (8, b, c), (a, b, 8)]])
    assert defects(v, t) == {"zero_area_triangles"}
    fixed, count = flip_slivers(v, t)
    assert count == 1 and check_mesh(v, fixed).ok
    assert check_mesh(v, fixed).volume == pytest.approx(1)


def test_obj_dialect(tmp_path):
    v, t = cube(1e-7, (1.23456789012, -5, 0))
    text = format_obj(v, t)
    number = r"-?\d+(\.\d+)?(e[+-]\d+)?"
    for line in text.splitlines():
        assert re.fullmatch(rf"v {number} {number} {number}|f \d+ \d+ \d+", line)
    (tmp_path / "a.obj").write_text(text)
    v2, t2 = read_obj(tmp_path / "a.obj")
    assert (t2 == t).all() and np.allclose(v2, v, atol=1e-11)
    (tmp_path / "b.obj").write_text("v 0 0 0\nf 1/1 1/1 1/1\n")
    with pytest.raises(ValueError, match="line 2"):
        read_obj(tmp_path / "b.obj")


def test_primitive_distance_signs():
    p = np.array([[0, 0, 0], [0, 0, 2.0], [3, 0, 0]])
    axis = {"center": [0, 0, 0], "axis": [0, 0, 1]}
    cases = {
        "cylinder": axis | {"radius": 1, "height": 2},
        "capsule": axis | {"radius": 0.5, "height": 2},
        "sphere": {"center": [0, 0, 0], "radius": 1},
        "box": {"center": [0, 0, 0], "size": [2, 2, 2]},
    }
    for kind, params in cases.items():
        d = distance(kind, params, p)
        assert d[0] < 0 and d[1] == pytest.approx(1)
    cone = axis | {"radius": 1, "height": 2}
    assert distance("cone", cone, [[0, 0, 1], [1, 0, -1], [0, 0, -2]]) == pytest.approx([0, 0, 1])
    assert distance("cone", cone, [[0, 0, 0]])[0] == pytest.approx(-1 / np.sqrt(5))


def test_box_turned_by_a_quarter_and_by_less():
    v, _ = cube()
    quarter = np.eye(4)
    quarter[:3, :3] = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) * [2, 3, 4]
    assert fit("b", "box", v, quarter)["size"] == [3, 2, 4]
    c = np.sqrt(0.5)
    quarter[:3, :3] = [[c, -c, 0], [c, c, 0], [0, 0, 1]]
    with pytest.raises(ExportError, match="rotated box"):
        fit("b", "box", v, quarter)


def solid(name, **more):
    return {"id": name, "kind": "mesh", "file": f"{name}.obj"} | more


def test_merge_keeps_what_others_wrote():
    old = {
        "schema": "moris-cad/1", "name": "part", "units": "mm", "dimension": 3, "extra": 1,
        "parameters": {"r": {"value": 0.2}, "h": {"value": 9}},
        "solids": [
            solid("body", material="steel", checks=[1]),
            {"id": "hole", "kind": "cylinder", "params": {"radius": {"$param": "r"}, "height": {"$param": "h"}}},
        ],
        "csg": {"op": "difference", "args": ["body", "hole"]},
    }
    hole = {"id": "hole", "kind": "cylinder", "params": {"radius": 0.2, "height": 3.0}}
    new, notes = merge_design(old, "ignored", "mm", [solid("body"), hole, solid("rib")])
    assert new["name"] == "part" and new["extra"] == 1 and new["csg"] == old["csg"]
    assert new["solids"][0] == old["solids"][0]
    assert new["solids"][1]["params"] == {"radius": {"$param": "r"}, "height": 3.0}
    assert any("'h'" in n for n in notes) and any("rib" in n for n in notes)
    only_rib, notes = merge_design(old, "ignored", "mm", [solid("rib")])
    assert len(only_rib["solids"]) == 3 and any("body, hole" in n for n in notes)


def test_union_grows_with_new_solids():
    first, _ = merge_design({}, "p", "m", [solid("a")])
    assert first["csg"] == "a"
    second, _ = merge_design(first, "p", "m", [solid("a"), solid("b")])
    assert second["csg"] == {"op": "union", "args": ["a", "b"]}


def test_face_numbers_warn_when_mesh_changes(tmp_path):
    design, _ = merge_design({}, "p", "m", [solid("a")])
    design["regions"] = [{"id": "r", "kind": "fixed", "solid": "a", "selector": {"type": "face_ids", "ids": [1]}}]
    v, t = cube()
    write_design(tmp_path, design, {"a": (v, t)})
    assert write_design(tmp_path, design, {"a": (v, t)}) == []
    assert "changed" in write_design(tmp_path, design, {"a": (v, t[::-1])})[0]
    assert json.loads((tmp_path / "design.json").read_text()) == design
