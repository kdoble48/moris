import pytest

bpy = pytest.importorskip("bpy")

import numpy as np
from moris_cad.domain import Design, Grid, count_cells
from moris_cad.domain.preview_bpy import COLLECTION, add_preview, save_preview

DESIGN = {"solids": [{"id": "ball", "kind": "sphere", "params": {"radius": 1.0}}]}


def test_preview_shows_every_cut_cell_and_only_replaces_itself(tmp_path):
    design = Design(DESIGN)
    grid = Grid((-1.3, -1.25, -1.2), (2.5, 2.5, 2.5), (6, 6, 6), 0, 1)
    result = save_preview(design, grid, tmp_path / "p.blend", refining=["ball"])
    counts = count_cells(grid, design.solids, ["ball"])
    assert sum(result["cut_cells_by_level"].values()) == counts.cut_cells
    assert (tmp_path / "p.blend").stat().st_size > 0

    item = bpy.data.objects["cut cells level 1"].data
    volume = 0.0  # the shown faces enclose exactly the cut cells
    points = np.array([v.co for v in item.vertices])
    for face in item.polygons:
        a, b, c, d = points[list(face.vertices)]
        volume += (a @ np.cross(b, c) + a @ np.cross(c, d)) / 6.0
    assert volume == pytest.approx(result["cut_cells_by_level"]["1"] * np.prod(grid.cell()), rel=1e-5)

    keep = bpy.data.objects.new("user object", None)
    bpy.context.scene.collection.objects.link(keep)
    names = {o.name for o in bpy.data.collections[COLLECTION].objects}
    add_preview(design, grid, ["ball"])
    assert {o.name for o in bpy.data.collections[COLLECTION].objects} == names
    assert "user object" in bpy.data.objects


def test_preview_renders_a_picture(tmp_path):
    save_preview(Design(DESIGN), Grid((-1.3,) * 3, (2.5,) * 3, (4,) * 3), tmp_path / "p.blend", tmp_path / "p.png")
    assert (tmp_path / "p.png").read_bytes().startswith(b"\x89PNG")
