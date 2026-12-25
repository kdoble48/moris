"""Mesh extruded sketches with a real Moris program and compare volumes.

Runs only when MORIS_BINARY names one:
    MORIS_BINARY=/path/to/moris PYTHONPATH=tools python -m pytest tools/moris_cad/sketch
"""

import os
import subprocess

import numpy as np
import pytest

from moris_cad.sketch import Sketch
from moris_cad.sketch.tools import TOOLS

from .helpers import EXAMPLE

MORIS = os.environ.get("MORIS_BINARY")
pytestmark = pytest.mark.skipif(not MORIS, reason="MORIS_BINARY is not set")
netCDF4 = pytest.importorskip("netCDF4")

# About 2 mm cells. The odd origin keeps grid planes off the flat faces of the bracket.
INPUT = """<?xml version="1.0" encoding="UTF-8"?>
<MeshGenerationParameterList>
  <Geometries>
    <Geometry field_type="object_file">
      <FileName>body.obj</FileName>
      <ObjectOrigin>0.0,0.0,0.0</ObjectOrigin>
      <SdfShift>0.0</SdfShift>
    </Geometry>
  </Geometries>
  <BackgroundMeshes>
    <BaseGrid>
      <Size>45,35,14</Size>
      <Dimensions>0.09135,0.07105,0.02842</Dimensions>
      <Origin>-0.00533,-0.00471,-0.00419</Origin>
    </BaseGrid>
    <MeshGrids>
      <MeshGrid ind="0">
        <InitialRefinements>0</InitialRefinements>
        <InterfaceRefinements>0</InterfaceRefinements>
      </MeshGrid>
    </MeshGrids>
    <BsplineMeshes>
      <BsplineMesh ind="0">
        <MeshGridIndex>0</MeshGridIndex>
        <PolynomialOrder>1</PolynomialOrder>
      </BsplineMesh>
    </BsplineMeshes>
  </BackgroundMeshes>
  <ForegroundMesh>
    <DecompositionGrid>0</DecompositionGrid>
    <FgPolynomialOrder>1</FgPolynomialOrder>
    <TriangulateAllFgElems>false</TriangulateAllFgElems>
    <OutputExtractionOperators>false</OutputExtractionOperators>
  </ForegroundMesh>
</MeshGenerationParameterList>
"""


def inside_volume(path) -> float:
    """Volume of phase 0, which is where the signed distance is negative."""
    data = netCDF4.Dataset(path).variables
    points = np.column_stack([data[f"coord{axis}"][:] for axis in "xyz"])
    total = 0.0
    for i, raw in enumerate(data["eb_names"][:]):
        if not raw.compressed().tobytes().split(b"\0")[0].endswith(b"_p0"):
            continue
        cells = points[data[f"connect{i + 1}"][:] - 1]
        if cells.shape[1] == 4:
            total += np.linalg.det(cells[:, 1:] - cells[:, :1]).sum() / 6
        else:  # Uncut grid cells are boxes.
            total += np.prod(cells.max(axis=1) - cells.min(axis=1), axis=1).sum()
    return float(total)


def mesh_with_moris(sketch: Sketch, folder) -> tuple[float, float]:
    sketch.save(folder / "s.json")
    design = str(folder / "design.json")
    made = TOOLS["sketch_extrude"](design, "body", str(folder / "s.json"), 0.02)
    (folder / "in.xml").write_text(INPUT)
    # Moris resolves relative paths with PWD.
    run = subprocess.run(
        [MORIS, "--meshgen", "in.xml"],
        cwd=folder,
        env={**os.environ, "PWD": str(folder)},
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert run.returncode == 0, run.stdout[-2000:] + run.stderr[-2000:]
    return made["mesh_volume"], inside_volume(folder / "foreground_mesh.exo")


def test_bracket_without_holes(tmp_path):
    sketch = Sketch.load(EXAMPLE)
    sketch.entities = {k: e for k, e in sketch.entities.items() if e.kind != "circle"}
    sketch.constraints = {k: c for k, c in sketch.constraints.items() if "hole" not in k}
    expected, meshed = mesh_with_moris(sketch, tmp_path)
    assert meshed == pytest.approx(expected, rel=0.03)


def test_bracket_with_holes(tmp_path):
    """Needs the inside/outside fix of pull request 108. Without it, Moris loses 37%."""
    expected, meshed = mesh_with_moris(Sketch.load(EXAMPLE), tmp_path)
    assert meshed == pytest.approx(expected, rel=0.03)
