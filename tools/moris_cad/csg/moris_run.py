"""Run a compiled design through a real Moris binary (mesh generation only) and check the mesh.

Needs a Moris executable and the compiler flags for input files:

* ``MORIS_BIN``: path of the ``moris`` executable.
* ``MORIS_INPUT_FLAGS``: flags for ``mpicxx`` when compiling an input file, for example
  ``-std=c++17 -O1 -fPIC -w -DMORIS_USE_ARMA ... @/path/includes.txt``. Only needed for the C++ route.

``python -m moris_cad.csg.moris_run design.json workdir [--strategy ...] [--route xml|cpp]``
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
from pathlib import Path

import numpy as np

from .check_moris_mesh import check_mesh
from .compiler import compile_design
from .design import Design
from .emit import to_cpp_file, to_meshgen_xml, write_outputs
from .validate import sample_box

_XML = """<?xml version="1.0" encoding="UTF-8"?>
<MeshGenerationParameterList>
{geometries}
    <BackgroundMeshes>
        <BaseGrid>
            <Size>{elements}</Size>
            <Dimensions>{size}</Dimensions>
            <Origin>{origin}</Origin>
        </BaseGrid>
        <MeshGrids><MeshGrid ind="0"><InitialRefinements>0</InitialRefinements><InterfaceRefinements>0</InterfaceRefinements></MeshGrid></MeshGrids>
        <BsplineMeshes><BsplineMesh ind="0"><MeshGridIndex>0</MeshGridIndex><PolynomialOrder>1</PolynomialOrder></BsplineMesh></BsplineMeshes>
    </BackgroundMeshes>
    <ForegroundMesh>
        <DecompositionGrid>0</DecompositionGrid>
        <FgPolynomialOrder>1</FgPolynomialOrder>
        <TriangulateAllFgElems>false</TriangulateAllFgElems>
        <OutputExtractionOperators>false</OutputExtractionOperators>
    </ForegroundMesh>
</MeshGenerationParameterList>
"""


def _domain(design: Design, elements: int) -> dict:
    d = design.data.get("domain")
    if d:
        return {"origin": d["origin"], "size": d["size"], "elements": d["elements"]}
    lo, hi = sample_box(design, pad=0.15)
    # irrational-looking shifts keep grid planes off flat faces of the solids
    lo, hi = lo - np.array([0.0113, 0.0171, 0.0237]), hi + np.array([0.0193, 0.0131, 0.0077])
    n = np.maximum(np.round(elements * (hi - lo) / (hi - lo).max()).astype(int), 2)
    return {"origin": lo.tolist(), "size": (hi - lo).tolist(), "elements": n.tolist()}


def run(design_path: str, workdir: str, strategy: str = "auto", route: str = "auto", elements: int = 16,
        timeout: float = 600.0, margin: float = 0.02) -> dict:
    """Compile, run ``moris --meshgen`` and compare the mesh with the tree. Returns a summary dict."""
    moris = os.environ.get("MORIS_BIN")
    if not moris:
        raise RuntimeError("set MORIS_BIN to a moris executable")
    design = Design.load(design_path)
    compiled = compile_design(design, strategy)
    work = Path(workdir)
    write_outputs(compiled, design, work)
    for sid, solid in design.solids.items():  # object files must sit next to the input
        if solid["kind"] == "mesh" and sid in design.used:
            (work / solid["file"]).write_bytes((design.base_dir / solid["file"]).read_bytes())
    dom = _domain(design, elements)
    fmt = lambda v: ",".join(repr(float(x)) if isinstance(x, float) else str(x) for x in v)
    geometries = "    <Geometries>\n    </Geometries>"
    args = ["mesh.xml"]
    if route in ("auto", "xml"):
        try:
            geometries = "\n".join("    " + line for line in to_meshgen_xml(compiled).splitlines())
            route = "xml"
        except ValueError:  # CsgError: the reader cannot express this design
            if route == "xml":
                raise
            route = "cpp"
    if route == "cpp":
        flags = os.environ.get("MORIS_INPUT_FLAGS")
        if not flags:
            raise RuntimeError("set MORIS_INPUT_FLAGS to compile the C++ input file")
        (work / "csg_input.cpp").write_text(to_cpp_file(compiled))
        cc = subprocess.run(["mpicxx", *shlex.split(flags), "-shared", "csg_input.cpp", "-o", "csg_input.so"],
                            cwd=work, capture_output=True, text=True)
        if cc.returncode:
            return {"status": "compile_failed", "log": cc.stderr[-4000:]}
        args = ["csg_input.so", "mesh.xml"]
    (work / "mesh.xml").write_text(_XML.format(geometries=geometries, elements=fmt(dom["elements"]),
                                               size=fmt(dom["size"]), origin=fmt(dom["origin"])))
    env = {**os.environ, "PWD": str(work.resolve()), "OMPI_ALLOW_RUN_AS_ROOT": "1", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1"}
    mesh = work / "foreground_mesh.exo"
    mesh.unlink(missing_ok=True)
    with open(work / "moris.log", "w") as log:
        try:
            code = subprocess.run([moris, "--meshgen", *args], cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT,
                                  timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            code = -1
    result = {"strategy": compiled.strategy, "route": route, "geometry_order": compiled.geometry_order,
              "phase_names": compiled.phase_names, "exit_code": code, "log": str(work / "moris.log")}
    if code != 0 or not mesh.exists():
        text = (work / "moris.log").read_text(errors="replace")
        lines = [l for l in text.splitlines() if "***" in l or "rror" in l]
        return {**result, "status": "failed", "errors": lines[:12]}
    return {**result, "status": "ok", "mesh": str(mesh), **check_mesh(str(mesh), design, compiled, margin)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(prog="python -m moris_cad.csg.moris_run")
    ap.add_argument("design")
    ap.add_argument("workdir")
    ap.add_argument("--strategy", default="auto")
    ap.add_argument("--route", default="auto", choices=["auto", "xml", "cpp"])
    ap.add_argument("--elements", type=int, default=16)
    a = ap.parse_args()
    out = run(a.design, a.workdir, a.strategy, a.route, a.elements)
    out.pop("blocks", None)
    print(json.dumps(out, indent=2))
