"""Write an analytic design as a STEP file."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.OCP.collections import List_TopoDS_Shape
from OCP.STEPCAFControl import STEPCAFControl_Writer
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDocStd import TDocStd_Document
from OCP.XCAFDoc import XCAFDoc_DocumentTool

from .errors import StepError
from .quiet import silence_occ
from .recognize import exact_volume
from .units import units_per_mm

ANALYTIC_KINDS = ("box", "cylinder", "capsule", "cone", "torus", "sphere")


def export_step(design_path: str | Path, step_path: str | Path) -> dict:
    """Evaluate the `csg` of a design made of primitives and write it as STEP, in millimetres."""
    design = json.loads(Path(design_path).read_text())
    units = design.get("units", "m")
    mm = 1.0 / units_per_mm(units)
    solids = {s["id"]: s for s in design["solids"]}
    parameters = design.get("parameters", {})
    csg = design.get("csg", {"op": "union", "args": list(solids)})

    shape = _evaluate(csg, solids, parameters, mm)
    if not BRepCheck_Analyzer(shape).IsValid():
        raise StepError("the Boolean result is not a valid solid, so no STEP file was written")
    volume = exact_volume(shape)
    if volume <= 0.0:
        raise StepError("the Boolean result is empty, so no STEP file was written")
    write_shapes(step_path, [(design.get("name", "design"), shape)])
    return {"step": str(step_path), "volume": volume / mm**3, "units": units}


def write_shapes(step_path: str | Path, named_shapes) -> None:
    """Write `(name, shape)` pairs, each in millimetres, as separate products."""
    document = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    tool = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())
    for name, shape in named_shapes:
        label = tool.AddShape(shape, False)
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name, True))
    write_document(step_path, document)


def write_document(step_path: str | Path, document) -> None:
    silence_occ()
    writer = STEPCAFControl_Writer()
    writer.SetNameMode(True)
    if not writer.Transfer(document) or writer.Write(str(step_path)) != IFSelect_RetDone:
        raise StepError(f"could not write {step_path}")


def _evaluate(node, solids, parameters, mm):
    if isinstance(node, str):
        if node not in solids:
            raise StepError(f"the csg tree refers to unknown solid '{node}'")
        return build_solid(solids[node], parameters, mm)
    operations = {
        "union": BRepAlgoAPI_Fuse,
        "intersection": BRepAlgoAPI_Common,
        "difference": BRepAlgoAPI_Cut,
    }
    if node.get("op") not in operations or not node.get("args"):
        raise StepError(f"a csg node needs 'args' and an 'op' of {', '.join(operations)}: {node}")
    shapes = [_evaluate(a, solids, parameters, mm) for a in node["args"]]
    result = shapes[0]
    for other in shapes[1:]:
        operation = operations[node["op"]]()
        arguments, tools = List_TopoDS_Shape(), List_TopoDS_Shape()
        arguments.Append(result)
        tools.Append(other)
        operation.SetArguments(arguments)
        operation.SetTools(tools)
        operation.Build()
        if not operation.IsDone():
            raise StepError(f"the {node['op']} of {node['args']} failed")
        if node["op"] == "union":
            operation.SimplifyResult()
        result = operation.Shape()
    return result


def build_solid(solid: dict, parameters: dict, mm: float):
    """One primitive of the design file as a CAD solid in millimetres. `center` is mid-height."""
    kind = solid["kind"]
    if kind not in ANALYTIC_KINDS:
        raise StepError(
            f"solid '{solid['id']}' is a {kind}; only {', '.join(ANALYTIC_KINDS)} can be written as STEP"
        )
    params = {k: _resolve(v, parameters) for k, v in solid["params"].items()}
    params.setdefault("center", [0.0, 0.0, 0.0])

    def length(key):
        if key not in params:
            raise StepError(f"solid '{solid['id']}' needs '{key}'")
        value = np.asarray(params[key], float) * mm
        if key != "center" and not np.all(value > 0.0):
            raise StepError(f"'{key}' of solid '{solid['id']}' must be positive")
        return value

    center = length("center")
    if kind == "box":
        size = length("size")
        return BRepPrimAPI_MakeBox(gp_Pnt(*map(float, center - size / 2)), *map(float, size)).Solid()
    if kind == "sphere":
        return BRepPrimAPI_MakeSphere(gp_Pnt(*map(float, center)), float(length("radius"))).Solid()

    axis = np.asarray(params.get("axis", [0, 0, 1]), float)
    if not np.linalg.norm(axis) > 0:
        raise StepError(f"the axis of solid '{solid['id']}' has no direction")
    axis /= np.linalg.norm(axis)

    def frame(point):
        return gp_Ax2(gp_Pnt(*map(float, point)), gp_Dir(*map(float, axis)))

    if kind == "torus":
        major, minor = float(length("major_radius")), float(length("minor_radius"))
        if minor >= major:
            raise StepError(f"torus '{solid['id']}' cuts through itself: minor_radius >= major_radius")
        return BRepPrimAPI_MakeTorus(frame(center), major, minor).Solid()
    radius, height = float(length("radius")), float(length("height"))
    if kind == "capsule":
        height -= 2 * radius  # the design file counts both round ends
        if height <= 0.0:
            raise StepError(f"capsule '{solid['id']}' must be higher than twice its radius")
    start = center - axis * height / 2
    if kind == "cone":
        return BRepPrimAPI_MakeCone(frame(start), radius, 0.0, height).Solid()
    cylinder = BRepPrimAPI_MakeCylinder(frame(start), radius, height).Solid()
    if kind == "cylinder":
        return cylinder
    result = cylinder
    for end in (start, start + axis * height):
        ball = BRepPrimAPI_MakeSphere(frame(end), radius).Solid()
        result = BRepAlgoAPI_Fuse(result, ball).Shape()
    return result


def _resolve(value, parameters):
    if isinstance(value, dict) and "$param" in value:
        name = value["$param"]
        if name not in parameters:
            raise StepError(f"unknown parameter '{name}'")
        return parameters[name]["value"]
    if isinstance(value, list):
        return [_resolve(v, parameters) for v in value]
    return value
