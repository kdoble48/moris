"""Joint loads from small results with known answers. These tests need no Moris and no Blender."""

import json
from math import factorial

import numpy as np
import pytest

from moris_cad.jointloads import document, elements, field, loads, regions, tools
from moris_cad.jointloads.__main__ import main
from moris_cad.results import exodus
from moris_cad.results.tests import exodus_files

YOUNG, POISSON, STRAIN = 1000.0, 0.3, 0.01  # model units
EXAMPLE = document.SCHEMAS.parent / "examples" / "lug_bracket.joints.json"


def tension(coords, strain=STRAIN, poisson=POISSON):
    """Displacement of a bar pulled along x: one stress, strain * YOUNG, everywhere."""
    return np.column_stack([strain * coords[:, 0], -poisson * strain * coords[:, 1], -poisson * strain * coords[:, 2]])


def write_result(path, coords, blocks, moved, globals_=None):
    nodal = {name: moved[None, :, axis] for axis, name in enumerate(["UX", "UY", "UZ"][: coords.shape[1]])}
    exodus_files.write(path, coords, blocks, times=[1.0], nodal=nodal, globals_=globals_)
    return exodus.read_step(exodus.find_steps(path)[-1])


def bar(path, cells=(8, 2, 2), size=(4.0, 1.0, 1.0), moved=tension):
    coords, conn = exodus_files.hex_grid(*cells, size=size)
    return write_result(path, coords, [("bar", "HEX8", conn)], moved(coords))


def end_joints(height=1.0, depth=1.0, length=4.0):
    return [
        {"name": "left", "position": [0, height / 2, depth / 2], "axis": [1, 0, 0],
         "region": {"type": "box", "min": [None, None, None], "max": [1.0, None, None], "fade": 1.0}},
        {"name": "right", "position": [length, height / 2, depth / 2], "axis": [1, 0, 0],
         "region": {"type": "box", "min": [length - 1.0, None, None], "max": [None, None, None], "fade": 1.0}},
    ]  # fmt: skip


def joint_loads(mesh, joints, **options):
    fld = field.build(mesh, young=YOUNG, poisson=POISSON, **options)
    weights = loads.site_weights(joints, fld)
    found, totals = loads.integrate(joints, fld, weights)
    return fld, weights, found, totals


def split_cells(coords, conn, cut):
    """Replace the hexahedra listed in ``cut`` by 24 tetrahedra each, as a cut cell is written.

    Returns coordinates, the hexahedra kept, the tetrahedra, and for each new node the cell it lies in.
    """
    faces = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    points, tets, owners = list(coords), [], []
    for cell in cut:
        corners = conn[cell]
        middle = len(points)
        points.append(coords[corners].mean(axis=0))
        owners.append(cell)
        for face in faces:
            center = len(points)
            points.append(coords[corners[list(face)]].mean(axis=0))
            owners.append(cell)
            for a, b in zip(face, face[1:] + face[:1]):
                tets.append([corners[a], corners[b], center, middle])
    kept = np.delete(conn, cut, axis=0)
    return np.array(points), kept, np.array(tets), np.array(owners)


def trilinear(coords, conn, values, points, owners):
    """Value at each new point of the field that is linear along each axis in the cell of that point."""
    low, size = coords[conn[owners]].min(axis=1), np.ptp(coords[conn[owners]], axis=1)
    local = (points - low) / size
    # corners of a hex_grid cell in the bit order of box_values: x fastest, then y, then z
    order = np.array([0, 1, 3, 2, 4, 5, 7, 6])
    shape = np.stack([elements.box_values(local[i : i + 1])[0] for i in range(len(points))])
    return np.einsum("pk,pkc->pc", shape, values[conn[owners][:, order]])


def test_exact_rule_integrates_degree_five():
    for dim in (2, 3):
        rule, _ = elements.rule_for("TET4" if dim == 3 else "TRI3", dim + 1, exact=True)
        assert rule.weights.sum() == pytest.approx(1.0 / factorial(dim))
        x = rule.values[:, 1:]  # the reference coordinates
        powers = (2, 3) if dim == 2 else (2, 1, 2)
        exact = np.prod([factorial(p) for p in powers]) / factorial(sum(powers) + dim)
        assert (rule.weights * np.prod(x ** np.array(powers), axis=1)).sum() == pytest.approx(exact, rel=1e-12)


def test_box_functions_reproduce_a_linear_field():
    local, size = np.array([[0.3, 0.6, 0.2], [0.9, 0.1, 0.5]]), np.array([1.0, 2.0, 4.0])
    corners = elements.box_corners(3) * size
    values = 2.0 + corners @ np.array([1.0, -3.0, 0.5])
    assert elements.box_values(local).sum(axis=1) == pytest.approx(1.0)
    assert np.einsum("k,pkx->px", values, elements.box_gradients(local, size)) == pytest.approx(
        np.tile([1.0, -3.0, 0.5], (2, 1))
    )


def test_region_weights():
    points = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [3.0, 0.0, 0.0], [1.25, 1.5, 9.0]])
    sphere = {"type": "sphere", "center": [0, 0, 0], "radius": 1.0, "fade": 1.0}
    assert regions.weight(sphere, points) == pytest.approx([1.0, 0.5, 0.0, 0.0])
    assert regions.weight({**sphere, "margin": 0.5}, points)[1] == pytest.approx(1.0)
    half = {"type": "half_space", "point": [1, 0, 0], "normal": [2, 0, 0], "fade": 1.0}
    assert regions.weight(half, points) == pytest.approx([1.0, 0.5, 0.0, 0.75])
    cylinder = {"type": "cylinder", "point": [0, 0, 0], "axis": [0, 0, 1], "radius": 1.0, "fade": 1.0}
    assert regions.weight(cylinder, points)[1] == pytest.approx(0.5)
    assert regions.weight({**cylinder, "extent": [-1, 1]}, points)[3] == 0.0
    # a box fades along each axis on its own, and a null side is open
    box = {"type": "box", "min": [None, 0, None], "max": [1, 1, None], "fade": [0.5, 1.0]}
    assert regions.weight(box, points) == pytest.approx([1.0, 0.0, 0.0, 0.25])
    assert regions.smallest_fade(box) == 0.5
    assert regions.smallest_fade({"type": "box", "min": [None] * 3, "max": [1, None, None], "fade": [2.0, 0.1, 0.1]}) == 2.0
    with pytest.raises(ValueError, match="not known"):
        regions.weight({"type": "cone", "fade": 1.0}, points)
    with pytest.raises(ValueError, match="fade"):
        regions.weight({**sphere, "fade": 0.0}, points)


def test_tension_bar_gives_the_pull_at_both_ends(tmp_path):
    mesh = bar(tmp_path / "bar.exo")
    fld, _, found, totals = joint_loads(mesh, end_joints())
    pull = YOUNG * STRAIN * 1.0  # stress times the 1 x 1 section
    assert found[0].force == pytest.approx([-pull, 0, 0], abs=1e-9)
    assert found[1].force == pytest.approx([pull, 0, 0], abs=1e-9)
    assert found[0].moment == pytest.approx([0, 0, 0], abs=1e-9)
    assert totals.volume == pytest.approx(4.0)
    assert totals.strain_energy == pytest.approx(0.5 * YOUNG * STRAIN**2 * 4.0)
    assert totals.first_moment / totals.volume == pytest.approx([2.0, 0.5, 0.5])
    result = loads.balance(found, 1e-9)
    assert result["balanced"] and result["force_scale"] == pytest.approx(pull)


def test_moment_is_about_the_joint_position(tmp_path):
    mesh = bar(tmp_path / "bar.exo")
    joints = end_joints()
    joints[1]["position"] = [4.0, 0.0, 0.5]  # the lower edge: the pull now has a lever arm of 0.5
    _, _, found, _ = joint_loads(mesh, joints)
    assert found[1].moment == pytest.approx([0, 0, -0.5 * YOUNG * STRAIN], abs=1e-9)
    assert loads.balance(found, 1e-9)["balanced"]  # the balance does not depend on the positions


def test_bending_bar_gives_the_moment(tmp_path):
    curvature, cells = 0.01, (64, 4, 1)

    def bending(coords):  # pure bending about z with Poisson's ratio 0; the neutral line is y = 0.5
        x, y = coords[:, 0], coords[:, 1] - 0.5
        return np.column_stack([-curvature * x * y, 0.5 * curvature * x**2, 0.0 * x])

    coords, conn = exodus_files.hex_grid(*cells, size=(4.0, 1.0, 1.0))
    mesh = write_result(tmp_path / "bend.exo", coords, [("bar", "HEX8", conn)], bending(coords))
    fld = field.build(mesh, young=YOUNG, poisson=0.0)
    joints = end_joints()
    found, _ = loads.integrate(joints, fld, loads.site_weights(joints, fld))
    moment = YOUNG * curvature / 12.0  # E I kappa with I = 1/12
    # the nodes sample a curved shape, which costs (cell length / depth)^2 / 2 = 0.2 % here
    assert found[1].moment == pytest.approx([0, 0, moment], rel=0.003, abs=1e-6)
    assert found[0].moment == pytest.approx([0, 0, -moment], rel=0.003, abs=1e-6)
    assert np.abs(found[1].force).max() < 1e-3 * moment


def test_cut_cells_are_rebuilt_exactly(tmp_path):
    coords, conn = exodus_files.hex_grid(4, 2, 2, size=(4.0, 2.0, 2.0))
    rng = np.random.default_rng(3)
    moved = tension(coords) + 1e-3 * rng.standard_normal(coords.shape)  # no longer linear inside a cell
    whole = write_result(tmp_path / "whole.exo", coords, [("n", "HEX8", conn)], moved)
    points, kept, tets, owners = split_cells(coords, conn, cut=[1, 2, 6, 9, 13])
    extra = trilinear(coords, conn, moved, points[len(coords) :], owners)
    cut = write_result(
        tmp_path / "cut.exo", points, [("n", "HEX8", kept), ("c", "TET4", tets)], np.vstack([moved, extra])
    )
    joints = end_joints(2.0, 2.0)
    _, _, expected, reference = joint_loads(whole, joints)
    fld, _, found, totals = joint_loads(cut, joints)
    assert fld.grid.source == "blocks" and fld.grid.size == pytest.approx([1.0, 1.0, 1.0])
    assert (fld.cells_rebuilt, fld.cells_not_rebuilt) == (5, 0)
    assert fld.elements_by_mode("cell") == 5 * 24
    assert totals.volume == pytest.approx(reference.volume, rel=1e-12)
    assert totals.strain_energy == pytest.approx(reference.strain_energy, rel=1e-10)
    for mine, theirs in zip(found, expected):
        assert mine.force == pytest.approx(theirs.force, rel=1e-10, abs=1e-10)
        assert mine.moment == pytest.approx(theirs.moment, rel=1e-10, abs=1e-10)
    # read element by element, the same file gives another energy: that is why cells are rebuilt
    _, _, _, rough = joint_loads(cut, joints, rebuild_cells=False)
    assert abs(rough.strain_energy / reference.strain_energy - 1.0) > 1e-4


def test_a_cell_that_does_not_fit_is_read_by_element(tmp_path):
    coords, conn = exodus_files.hex_grid(4, 2, 2, size=(4.0, 2.0, 2.0))
    moved = tension(coords)
    points, kept, tets, owners = split_cells(coords, conn, cut=[1, 6])
    extra = trilinear(coords, conn, moved, points[len(coords) :], owners)
    extra[0] += [0.0, 1e-3, 0.0]  # the middle node of cell 1 is off: no single cell field fits
    mesh = write_result(tmp_path / "cut.exo", points, [("n", "HEX8", kept), ("c", "TET4", tets)], np.vstack([moved, extra]))
    fld, _, _, totals = joint_loads(mesh, end_joints(2.0, 2.0))
    assert (fld.cells_rebuilt, fld.cells_not_rebuilt) == (1, 1)
    assert fld.elements_by_mode("element") == len(kept) + 24
    assert totals.volume == pytest.approx(16.0)


def test_grid_from_the_file_when_there_are_no_whole_cells(tmp_path):
    coords, conn = exodus_files.hex_grid(2, 1, 1, size=(2.0, 1.0, 1.0))
    rng = np.random.default_rng(5)
    moved = tension(coords) + 1e-3 * rng.standard_normal(coords.shape)
    points, _, tets, owners = split_cells(coords, conn, cut=[0, 1])
    extra = trilinear(coords, conn, moved, points[len(coords) :], owners)
    mesh = write_result(tmp_path / "cut.exo", points, [("c", "TET4", tets)], np.vstack([moved, extra]))
    without = field.build(mesh, young=YOUNG, poisson=POISSON)
    assert without.grid is None and without.elements_by_mode("cell") == 0
    given = field.build(mesh, young=YOUNG, poisson=POISSON, grid={"origin": [0, 0, 0], "cell_size": 1.0})
    assert given.cells_rebuilt == 2 and given.elements_by_mode("element") == 0
    assert given.integrate().strain_energy != pytest.approx(without.integrate().strain_energy, rel=1e-6)


def test_plane_stress_plate(tmp_path):
    x, y = np.meshgrid(np.linspace(0, 4, 9), np.linspace(0, 1, 3))
    coords = np.column_stack([x.ravel(), y.ravel()])
    conn = np.array([[i + 9 * j, i + 1 + 9 * j, i + 10 + 9 * j, i + 9 + 9 * j] for j in range(2) for i in range(8)])
    moved = np.column_stack([STRAIN * coords[:, 0], -POISSON * STRAIN * coords[:, 1]])
    mesh = write_result(tmp_path / "plate.exo", coords, [("plate", "QUAD4", conn)], moved)
    joints = end_joints()
    fld = field.build(mesh, young=YOUNG, poisson=POISSON, thickness=0.2, plane="stress")
    found, totals = loads.integrate(joints, fld, loads.site_weights(joints, fld))
    assert found[1].force == pytest.approx([YOUNG * STRAIN * 1.0 * 0.2, 0, 0], abs=1e-9)
    assert totals.volume == pytest.approx(4.0 * 0.2)


def test_symmetry_adds_halves_and_mirrors(tmp_path):
    # half of a 4 x 1 x 1 bar: the model is z from 0 to 0.5, and z = 0.5 is the symmetry plane
    mesh = bar(tmp_path / "half.exo", cells=(8, 2, 2), size=(4.0, 1.0, 0.5))
    joints = end_joints()  # positions at z = 0.5, on the plane: one joint cut in two
    joints[0]["position"] = [0, 0.5, 0.25]  # off the plane: a joint of its own, with a mirror image
    planes = [{"point": [0, 0, 0.5], "normal": [0, 0, 1], "mirror_suffix": "_far"}]
    fld, weights, found, _ = joint_loads(mesh, joints)
    half = YOUNG * STRAIN * 0.5
    assert found[1].force == pytest.approx([half, 0, 0], abs=1e-9)
    whole = loads.unfold(found, joints, planes, size=4.0)
    assert [load.name for load in whole] == ["left", "left_far", "right"]
    left, image, right = whole
    assert right.force == pytest.approx([2 * half, 0, 0], abs=1e-9) and right.copies == 2
    assert image.mirror_of == "left" and image.position == pytest.approx([0, 0.5, 0.75])
    assert image.force == pytest.approx(left.force, abs=1e-9)
    assert loads.balance(whole, 1e-9)["balanced"]
    # a region that reaches the plane mixes the joint's force with what the plane carries: a fault
    errors, warnings = loads.region_problems(joints, weights, fld, planes)
    assert any("left" in error and "symmetry plane" in error for error in errors)
    assert not any("right" in text for text in errors + warnings)  # the right joint lies on the plane
    joints[0]["allow_symmetry_contact"] = True  # unless the joints file accepts it for that joint
    errors, warnings = loads.region_problems(joints, weights, fld, planes)
    assert not errors and any("left" in warning and "accepts" in warning for warning in warnings)


def test_two_symmetry_planes_keep_the_count_of_halves(tmp_path):
    # a quarter of a 4 x 1 x 1 bar: y = 0.5 and z = 0.5 are symmetry planes
    mesh = bar(tmp_path / "quarter.exo", cells=(8, 2, 2), size=(4.0, 0.5, 0.5))
    joints = end_joints()
    joints[0]["position"] = [0, 0.25, 0.5]  # on the z plane only
    planes = [{"point": [0, 0, 0.5], "normal": [0, 0, 1]}, {"point": [0, 0.5, 0], "normal": [0, 1, 0], "mirror_suffix": "_y"}]
    _, _, found, _ = joint_loads(mesh, joints)
    whole = loads.unfold(found, joints, planes, size=4.0)
    assert [(load.name, load.copies) for load in whole] == [("left", 2), ("left_y", 2), ("right", 4)]
    pull = YOUNG * STRAIN
    assert whole[2].force == pytest.approx([pull, 0, 0], abs=1e-9)
    assert whole[0].force + whole[1].force == pytest.approx([-pull, 0, 0], abs=1e-9)
    assert loads.balance(whole, 1e-9)["balanced"]


def test_mirror_of_force_and_moment():
    normal = np.array([0.0, 0.0, 1.0])
    load = loads.JointLoad("a", "bolt", np.array([0, 0, 0.2]), np.array([1.0, 0, 0]), np.array([1.0, 2.0, 3.0]), np.array([4.0, 5.0, 6.0]))
    spec = [{"name": "a", "position": [0, 0, 0.2]}]
    first, image = loads.unfold([load], spec, [{"point": [0, 0, 0.5], "normal": normal}], size=1.0)
    assert image.force == pytest.approx([1.0, 2.0, -3.0])  # a vector: the part across the plane flips
    assert image.moment == pytest.approx([-4.0, -5.0, 6.0])  # a moment: the parts in the plane flip
    assert image.position == pytest.approx([0, 0, 0.8])


def test_region_faults_are_found(tmp_path):
    mesh = bar(tmp_path / "bar.exo")
    joints = end_joints()
    joints[0]["region"] = {"type": "sphere", "center": [-5, 0, 0], "radius": 1.0, "fade": 1.0}
    joints[1]["region"]["fade"] = 0.1
    fld, weights, _, _ = joint_loads(mesh, joints)
    errors, warnings = loads.region_problems(joints, weights, fld)
    assert any("left" in error and "no node" in error for error in errors)
    assert any("right" in warning and "under one cell" in warning for warning in warnings)
    joints = end_joints()
    joints[0]["region"]["fade"] = 3.5  # reaches into the core of the right joint
    fld, weights, _, _ = joint_loads(mesh, joints)
    errors, _ = loads.region_problems(joints, weights, fld)
    assert any("left" in error and "reaches into" in error for error in errors)


def joints_file(path, pull_N, **changes):
    content = {
        "schema": "moris-joints/1",
        "name": "bar",
        "load_case": "pull",
        "model_units": {"length_m": 0.1, "force_N": 2.0},
        # YOUNG in model units is force_N / length_m^2 = 200 Pa per unit
        "material": {"youngs_modulus_Pa": YOUNG * 200.0, "poisson_ratio": POISSON, "density_kg_m3": 2700.0},
        "joints": [{**joint, "kind": "bolt"} for joint in end_joints()],
    }
    content["joints"][1]["applied_force_N"] = [pull_N, 0, 0]
    content.update(changes)
    path.write_text(json.dumps(content))
    return path


def test_export_writes_si_units_and_a_fingerprint(tmp_path):
    result = tmp_path / "bar.exo"
    bar(result)
    pull_N = YOUNG * STRAIN * 2.0  # 10 model force units of 2 N
    (tmp_path / "log").write_text("  GIT branch   : develop\n  GIT revision : 8c1d9c099e\nElapsedWallTime = 3.5\nElapsedWallTime = 42.38 \n")
    (tmp_path / "run.json").write_text(json.dumps({"status": "ok", "exit_code": 0}))
    output = tmp_path / "loads.json"
    loads_document = tools.export_joint_loads(
        str(joints_file(tmp_path / "joints.json", pull_N)), str(result), str(output),
        run_json=str(tmp_path / "run.json"), moris_log=str(tmp_path / "log"), moris_input=str(tmp_path / "log"),
    )  # fmt: skip
    assert loads_document == json.loads(output.read_text())
    assert loads_document["status"] == "ok" and all(check["passed"] for check in loads_document["checks"])
    left, right = loads_document["joints"]
    assert right["force_N"] == pytest.approx([pull_N, 0, 0], abs=1e-9)
    assert right["position_m"] == pytest.approx([0.4, 0.05, 0.05])
    # the axis points into the bar at the left end and out of it at the right end
    assert left["tension_N"] == pytest.approx(pull_N) and right["tension_N"] == pytest.approx(-pull_N)
    assert left["shear_N"] == pytest.approx(0.0, abs=1e-9)
    part = loads_document["part"]
    assert part["volume_m3"] == pytest.approx(4.0e-3) and part["mass_kg"] == pytest.approx(10.8)
    assert part["strain_energy_J"] == pytest.approx(0.5 * YOUNG * STRAIN**2 * 4.0 * 0.2)
    assert loads_document["applied_loads"][0]["within_tolerance"]
    mark = loads_document["fingerprint"]
    assert mark["moris_version"] == "8c1d9c099e (develop)" and mark["run"] == {"status": "ok", "exit_code": 0, "seconds": 42.38}
    assert len(mark["result_files"][0]["sha256"]) == 64 and mark["result_files"][0]["file"] == "bar.exo"
    assert mark["grid"]["elements"] == 32 and mark["grid"]["cell_size_m"] == pytest.approx([0.05, 0.05, 0.05])
    assert tools.check_joint_loads(str(output))["passed"]
    assert "right" in tools.joint_loads_table(str(output))


def test_a_wrong_applied_load_fails_the_file(tmp_path, capsys):
    result = tmp_path / "bar.exo"
    bar(result)
    joints = joints_file(tmp_path / "joints.json", 1.05 * YOUNG * STRAIN * 2.0)  # the load meant is 5 % higher
    output = tmp_path / "loads.json"
    assert main(["export", str(joints), "--result", str(result), "-o", str(output)]) == 1
    written = json.loads(output.read_text())
    assert written["status"] == "failed"
    assert [check["name"] for check in written["checks"] if not check["passed"]] == ["applied_load:right"]
    assert main(["check", str(output)]) == 1
    assert "status is failed" in capsys.readouterr().out


def test_a_failed_run_fails_the_file(tmp_path):
    result = tmp_path / "bar.exo"
    bar(result)
    (tmp_path / "run.json").write_text(json.dumps({"status": "failed", "exit_code": 1}))
    written = document.export(joints_file(tmp_path / "joints.json", 20.0), result, run_json=tmp_path / "run.json")
    assert written["status"] == "failed" and not written["checks"][-1]["passed"]


def test_check_finds_a_changed_force(tmp_path):
    result = tmp_path / "bar.exo"
    bar(result)
    written = document.export(joints_file(tmp_path / "joints.json", 20.0), result)
    assert document.check(written)["passed"]
    written["joints"][0]["force_N"][0] *= 0.9
    found = document.check(written)
    assert not found["passed"] and any("fail to balance" in problem for problem in found["problems"])
    del written["fingerprint"]
    assert "fingerprint" in document.check(written)["problems"][0]


def test_command_line_errors(tmp_path, capsys):
    result = tmp_path / "bar.exo"
    bar(result)
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"schema": "moris-joints/1", "name": "x"}))
    assert main(["export", str(bad), "--result", str(result)]) == 2
    assert "not valid" in capsys.readouterr().err
    twice = joints_file(tmp_path / "twice.json", 20.0)
    content = json.loads(twice.read_text())
    content["joints"][1]["name"] = "left"
    twice.write_text(json.dumps(content))
    assert main(["export", str(twice), "--result", str(result)]) == 2
    assert "used twice" in capsys.readouterr().err
    good = joints_file(tmp_path / "joints.json", 20.0, blocks=["nothing*"])
    assert main(["export", str(good), "--result", str(result)]) == 2
    assert "no block matches" in capsys.readouterr().err
    assert main(["export", str(joints_file(tmp_path / "j.json", 20.0)), "--result", str(tmp_path / "none.exo")]) == 2
    assert main(["export", str(joints_file(tmp_path / "j.json", 20.0)), "--result", str(result)]) == 0
    assert "status: ok" in capsys.readouterr().out


def test_lug_bracket_example_is_a_valid_joints_file():
    joints = document.load_joints(EXAMPLE)
    assert [joint["name"] for joint in joints["joints"]] == ["bolt_lower", "bolt_upper", "pin"]
    # 69 GPa in the model's units of N per (100 mm)^2
    units = joints["model_units"]
    assert joints["material"]["youngs_modulus_Pa"] * units["length_m"] ** 2 / units["force_N"] == pytest.approx(6.9e8)


def test_lug_bracket_joint_loads_file_passes_its_check():
    written = json.loads((EXAMPLE.parent / "lug_bracket.joint_loads.json").read_text())
    found = document.check(written)
    assert found["passed"], found["problems"]
    assert [joint["name"] for joint in written["joints"]] == [
        "bolt_lower", "bolt_lower_mirror", "bolt_upper", "bolt_upper_mirror", "pin",
    ]  # fmt: skip
    upper = written["joints"][2]
    # statics with the bolts as pins gives 12.86 kN; the rigidly held pads take the rest as moments
    assert 12000.0 < upper["tension_N"] < 12860.0
    assert written["fingerprint"]["joints_file"]["sha256"] == document._digest(EXAMPLE)["sha256"]


def test_tools_are_listed_with_descriptions():
    assert set(tools.TOOLS) == {"export_joint_loads", "check_joint_loads", "joint_loads_table"}
    assert all(function.__doc__ for function in tools.TOOLS.values())


def half_bar(tmp_path, **left):
    """Half of the bar with z = 0.5 as its symmetry plane, and the left joint off that plane."""
    result = tmp_path / "half.exo"
    bar(result, cells=(8, 2, 2), size=(4.0, 1.0, 0.5))
    joints = joints_file(tmp_path / "joints.json", 2.0 * YOUNG * STRAIN, symmetry=[{"point": [0, 0, 0.5], "normal": [0, 0, 1]}])
    content = json.loads(joints.read_text())
    content["joints"][0].update(position=[0, 0.5, 0.25], **left)
    joints.write_text(json.dumps(content))
    return joints, result


def test_a_region_on_a_symmetry_plane_fails_the_file(tmp_path):
    joints, result = half_bar(tmp_path)
    written = document.export(joints, result)
    assert written["status"] == "failed"
    failed = [check for check in written["checks"] if not check["passed"]]
    assert [check["name"] for check in failed] == ["regions"] and "symmetry plane" in failed[0]["detail"]
    assert not document.check(written)["passed"]


def test_an_accepted_region_on_a_symmetry_plane_is_a_warning_that_check_repeats(tmp_path):
    joints, result = half_bar(tmp_path, allow_symmetry_contact=True)
    written = document.export(joints, result)
    assert written["status"] == "ok" and "symmetry plane" in written["warnings"][0]
    found = document.check(written)
    assert found["passed"] and found["warnings"] == written["warnings"]


def test_a_mirror_name_that_is_taken_is_an_error(tmp_path, capsys):
    joints, result = half_bar(tmp_path, allow_symmetry_contact=True)
    content = json.loads(joints.read_text())
    content["joints"][1]["name"] = "left_mirror"
    joints.write_text(json.dumps(content))
    assert main(["export", str(joints), "--result", str(result)]) == 2
    assert "left_mirror" in capsys.readouterr().err


def test_a_result_with_no_load_fails(tmp_path):
    result = tmp_path / "still.exo"
    bar(result, moved=lambda coords: 0.0 * coords)
    joints = joints_file(tmp_path / "joints.json", 20.0)
    content = json.loads(joints.read_text())
    del content["joints"][1]["applied_force_N"]
    joints.write_text(json.dumps(content))
    written = document.export(joints, result)
    assert written["status"] == "failed" and not written["balance"]["balanced"]
    balance = [check for check in written["checks"] if check["name"] == "balance"][0]
    assert not balance["passed"] and "no load" in balance["detail"]
    written["status"], written["checks"] = "ok", []  # even a file that claims to be fine
    found = document.check(written)
    assert not found["passed"] and any("no load" in problem for problem in found["problems"])


def test_check_compares_tension_and_shear_with_the_force(tmp_path):
    result = tmp_path / "bar.exo"
    bar(result)
    written = document.export(joints_file(tmp_path / "joints.json", 20.0), result)
    for key in ("tension_N", "shear_N", "torsion_Nm", "bending_Nm"):
        changed = json.loads(json.dumps(written))
        changed["joints"][0][key] = 1.0
        found = document.check(changed)
        assert not found["passed"] and key in found["problems"][0]
    del written["joints"][0]["tension_N"]
    assert "no tension_N" in document.check(written)["problems"][0]


def test_check_takes_the_limit_of_the_reader(tmp_path, capsys):
    result = tmp_path / "bar.exo"
    bar(result)
    written = document.export(joints_file(tmp_path / "joints.json", 20.0), result, tolerance=1.0)
    written["joints"][0]["force_N"][0] *= 0.6  # 40 % off, inside the limit that the file names
    written["joints"][0]["tension_N"] *= 0.6
    lenient = document.check(written)
    assert lenient["passed"] and lenient["tolerance"] == 1.0 and lenient["tolerance_from"] == "file"
    strict = document.check(written, tolerance=0.001)
    assert not strict["passed"] and strict["tolerance_from"] == "reader" and "limit is 0.1 %" in strict["problems"][0]
    path = tmp_path / "loads.json"
    path.write_text(json.dumps(written))
    assert main(["check", str(path)]) == 0
    assert main(["check", str(path), "--tolerance", "0.001"]) == 1
    assert '"tolerance_from": "reader"' in capsys.readouterr().out


def test_check_finds_an_applied_load_that_is_off_or_compared_with_another_force(tmp_path):
    result = tmp_path / "bar.exo"
    bar(result)
    written = document.export(joints_file(tmp_path / "joints.json", 20.0), result)
    changed = json.loads(json.dumps(written))
    changed["applied_loads"][0]["applied_force_N"] = [30.0, 0.0, 0.0]
    assert "differs from the load meant" in document.check(changed)["problems"][0]
    changed = json.loads(json.dumps(written))
    changed["applied_loads"][0]["joint_force_N"] = [19.0, 0.0, 0.0]
    assert "not that joint's" in document.check(changed)["problems"][0]
    changed = json.loads(json.dumps(written))
    changed["joints"][1]["name"] = "left"
    assert any("used twice" in problem for problem in document.check(changed)["problems"])
