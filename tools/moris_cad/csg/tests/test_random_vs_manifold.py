"""Randomized trees of up to 6 solids against manifold3d, for both strategies."""

import numpy as np
import pytest

pytest.importorskip("manifold3d")

from moris_cad.csg import CsgError, Design  # noqa: E402
from moris_cad.csg.primitives import tessellate, write_obj  # noqa: E402
from moris_cad.csg.validate import manifold_materials, validate_design  # noqa: E402

MATERIALS = ["steel", "alu", "rubber"]


KINDS = ["box", "sphere", "ellipsoid", "cylinder", "capsule", "cone", "torus", "plane", "mesh"]


def random_solid(rng, i, tmp_path, kinds=KINDS):
    kind = rng.choice(kinds)
    c = rng.uniform(-0.6, 0.6, 3).round(3).tolist()
    axis = rng.normal(size=3).round(3).tolist()
    r = float(rng.uniform(0.35, 0.8))
    params = {
        "box": {"center": c, "size": rng.uniform(0.6, 1.6, 3).tolist()},
        "sphere": {"center": c, "radius": r},
        "ellipsoid": {"center": c, "size": rng.uniform(0.6, 1.8, 3).tolist()},
        "cylinder": {"center": c, "axis": axis, "radius": r, "height": float(rng.uniform(0.5, 2.0))},
        "capsule": {"center": c, "axis": axis, "radius": r * 0.6, "height": float(rng.uniform(1.2, 2.2))},
        "cone": {"center": c, "axis": axis, "radius": r, "height": float(rng.uniform(0.8, 2.0)),
                 "top_radius": float(rng.choice([0.0, 0.2]))},
        "torus": {"center": c, "axis": axis, "major_radius": 0.8, "minor_radius": float(rng.uniform(0.15, 0.35))},
        "plane": {"point": (np.array(c) * 0.3).tolist(), "normal": axis},
    }
    solid = {"id": f"s{i}", "material": str(rng.choice(MATERIALS))}
    if kind == "mesh":  # an OBJ file on disk, here a tilted cylinder
        v, f = tessellate({"kind": "cylinder", "params": params["cylinder"]}, 64)
        write_obj(tmp_path / f"s{i}.obj", v, f)
        return {**solid, "kind": "mesh", "file": f"s{i}.obj"}
    return {**solid, "kind": str(kind), "params": params[kind]}


def random_tree(rng, ids, depth=0):
    if len(ids) == 1 or (depth > 0 and rng.random() < 0.25):
        return str(rng.choice(ids))  # may reuse a solid that also appears elsewhere: shared operand
    op = str(rng.choice(["union", "intersection", "difference"], p=[0.45, 0.2, 0.35]))
    n = int(rng.integers(2, min(4, len(ids)) + 1))
    return {"op": op, "args": [random_tree(rng, list(rng.permutation(ids)[: max(1, len(ids) - 1)]), depth + 1) for _ in range(n)]}


@pytest.mark.parametrize("seed", range(24))
def test_random_tree_agrees_with_manifold(seed, tmp_path):
    rng = np.random.default_rng(1000 + seed)
    n = int(rng.integers(1, 7))
    solids = [random_solid(rng, i, tmp_path) for i in range(n)]
    tree = random_tree(rng, [s["id"] for s in solids])
    d = Design({"schema": "moris-cad/1", "dimension": 3, "solids": solids, "csg": tree}, tmp_path)
    try:
        res = validate_design(d, samples=6000, seed=seed, segments=96)
    except CsgError as e:  # trees such as 'a - a': the compiler refuses, manifold3d must agree it is empty
        assert "empty" in str(e)
        assert all(m.volume() < 1e-9 for m in manifold_materials(d, 48).values())
        return
    assert res["points_tested"] > 2000
    assert res["mismatches"] == {"field_tree": 0, "phase_table": 0}, (tree, res)
    for name, vol in res["volumes"].items():
        for key in ("sampled_field_tree", "sampled_phase_table"):
            assert abs(vol[key] - vol["manifold3d"]) < vol["tolerance"], (name, vol)
