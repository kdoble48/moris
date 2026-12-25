"""Runs only where ``bpy`` is installed."""

import pytest

pytest.importorskip("bpy")

from moris_cad.reconstruct.exodus import write_exodus
from moris_cad.reconstruct.pipeline import Options, reconstruct
from moris_cad.reconstruct.tests import shapes_for_tests as shapes
from moris_cad.reconstruct.tools import TOOLS


def test_quad_remesh_and_preview(tmp_path):
    points, whole, tets = shapes.cut_mesh(shapes.bracket_distance, (26, 16, 22), 0.1, (-0.27,) * 3)
    file = write_exodus(tmp_path / "cut.e", points, [("n", "HEX8", whole), ("c", "TET4", tets)])
    report = reconstruct(file, tmp_path, options=Options(blocks=["*"], units="m"))
    result = TOOLS["quad_remesh_part"](report["files"]["obj"], str(tmp_path / "quads.obj"), 2000)
    assert result["topology"] == {"open_edges": 0, "non_manifold_edges": 0}
    assert result["other_faces"] < 0.02 * result["quads"]
    assert abs(result["volume_change"]) < 0.02
    assert result["max_deviation"] < report["element_size"]

    from moris_cad.reconstruct.quad_bpy import preview

    image = preview([report["files"]["obj"], result["file"]], str(tmp_path / "part.png"), (300, 150))
    assert (tmp_path / "part.png").stat().st_size > 1000 and image.endswith("part.png")
