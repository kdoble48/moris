from pathlib import Path

import pytest

from moris_cad.mcp_server import exodus

EXAMPLES = Path(__file__).parents[4] / "projects"


def test_fields():
    pytest.importorskip("netCDF4")
    info = exodus.describe(EXAMPLES / "EXA/structure/thermo_elastic/MOPAR/mat1.e")
    assert (info["dimension"], info["nodes"], info["elements"], info["time_steps"]) == (3, 5828, 11148, 1)
    assert len(info["nodal_fields"]) == 3
    assert all(field["min"] <= field["max"] for field in info["nodal_fields"].values())


def test_blocks_and_side_sets():
    pytest.importorskip("netCDF4")
    info = exodus.describe(EXAMPLES / "XTK/test/test_exodus_files/sandwich.e")
    assert len(info["blocks"]) == 3
    assert len(info["side_sets"]) == 3
    assert info["nodal_fields"] == {}


def test_other_file(tmp_path):
    path = tmp_path / "a.exo"
    path.write_text("nothing")
    assert "error" in exodus.describe(path)
