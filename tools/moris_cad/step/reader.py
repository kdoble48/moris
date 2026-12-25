"""Read a STEP file into a flat list of placed, named solids."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from OCP.BRep import BRep_Tool
from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing
from OCP.BRepLib import BRepLib
from OCP.IFSelect import IFSelect_RetDone
from OCP.OCP.collections import Sequence_TCollection_AsciiString, Sequence_TDF_Label
from OCP.ShapeFix import ShapeFix_Solid
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Shape
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ShapeTool

from .errors import StepError
from .quiet import silence_occ

# Gaps up to this size (mm) are closed when a file holds loose surfaces instead of a solid.
SEWING_TOLERANCE_MM = 1e-2


@dataclass
class Body:
    """One solid of the STEP file in its final position. Lengths are in millimetres."""

    id: str
    name: str
    path: list[str]
    shape: TopoDS_Shape


@dataclass
class StepModel:
    source: Path
    file_units: list[str]
    bodies: list[Body]
    warnings: list[str] = field(default_factory=list)


def read_step(path: str | Path) -> StepModel:
    """Read `path` and return every solid, with assembly placements applied."""
    path = Path(path)
    if not path.is_file():
        raise StepError(f"STEP file not found: {path}")

    silence_occ()
    reader = STEPCAFControl_Reader()
    reader.SetNameMode(True)
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        raise StepError(f"{path.name} is not a readable STEP file")
    document = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    if not reader.Transfer(document):
        raise StepError(f"{path.name} was read, but none of its shapes could be converted")

    lengths, angles, solid_angles = (Sequence_TCollection_AsciiString() for _ in range(3))
    reader.ChangeReader().FileUnits(lengths, angles, solid_angles)
    file_units = sorted({lengths.Value(i).ToCString().lower() for i in range(1, lengths.Length() + 1)})

    model = StepModel(source=path, file_units=file_units, bodies=[])
    roots = Sequence_TDF_Label()
    XCAFDoc_DocumentTool.ShapeTool_s(document.Main()).GetFreeShapes(roots)
    used_ids: set[str] = set()
    for i in range(1, roots.Length() + 1):
        _collect(roots.Value(i), TopLoc_Location(), [], path.stem, used_ids, model)
    if not model.bodies:
        raise StepError(f"{path.name} contains no solid bodies or closed surfaces")
    return model


def _collect(label, location, parents, fallback, used_ids, model) -> None:
    """Walk one label of the assembly tree, accumulating placements."""
    name = _label_name(label)
    product = label
    if XCAFDoc_ShapeTool.IsReference_s(label):
        location = location.Multiplied(XCAFDoc_ShapeTool.GetLocation_s(label))
        product = TDF_Label()
        XCAFDoc_ShapeTool.GetReferredShape_s(label, product)
        # Instances are often unnamed, or named "NAUO1" after the STEP entity type.
        if not name or re.fullmatch(r"NAUO\d*|=>.*", name):
            name = _label_name(product)
    name = name or fallback
    path = [*parents, name]

    if XCAFDoc_ShapeTool.IsAssembly_s(product):
        components = Sequence_TDF_Label()
        XCAFDoc_ShapeTool.GetComponents_s(product, components, False)
        for i in range(1, components.Length() + 1):
            _collect(components.Value(i), location, path, f"{name}_{i}", used_ids, model)
        return

    shape = XCAFDoc_ShapeTool.GetShape_s(product).Moved(location)
    for solid in _solids(shape, name, model.warnings):
        model.bodies.append(Body(id=_unique_id(name, used_ids), name=name, path=path, shape=solid))


def _solids(shape, name, warnings) -> list[TopoDS_Shape]:
    """The solids in `shape`, sewing loose surfaces together when there are none."""
    solids = _explore(shape, TopAbs_SOLID)
    if solids:
        loose = TopExp_Explorer(shape, TopAbs_FACE, TopAbs_SOLID)
        if loose.More():
            warnings.append(f"'{name}' has surfaces outside its solids; they were ignored")
        return solids
    faces = _explore(shape, TopAbs_FACE)
    if not faces:
        warnings.append(f"'{name}' has no faces (wires or points only); it was ignored")
        return []

    sewing = BRepBuilderAPI_Sewing(SEWING_TOLERANCE_MM)
    for face in faces:
        sewing.Add(face)
    sewing.Perform()
    shells = _explore(sewing.SewedShape(), TopAbs_SHELL)
    if not shells or sewing.NbFreeEdges() or not all(BRep_Tool.IsClosed_s(s) for s in shells):
        raise StepError(
            f"'{name}' is an open surface, not a solid: {sewing.NbFreeEdges()} edges have only one face "
            f"after closing gaps up to {SEWING_TOLERANCE_MM} mm. Close or thicken it in the CAD system first."
        )
    warnings.append(f"'{name}' was stored as loose surfaces; they were sewn into a closed solid")
    result = []
    for shell in shells:
        solid = ShapeFix_Solid().SolidFromShell(TopoDS.Shell(shell))
        BRepLib.OrientClosedSolid_s(solid)
        result.append(solid)
    return result


def _explore(shape, kind) -> list[TopoDS_Shape]:
    explorer, found = TopExp_Explorer(shape, kind), []
    while explorer.More():
        found.append(explorer.Current())
        explorer.Next()
    return found


def _label_name(label) -> str:
    attribute = TDataStd_Name()
    if label.FindAttribute(TDataStd_Name.GetID_s(), attribute):
        return attribute.Get().ToExtString().strip()
    return ""


def _unique_id(name: str, used: set[str]) -> str:
    """An id that is safe as a file name and unique in this design."""
    base = re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_") or "body"
    candidate, n = base, 2
    # Compare without case, because the id names a file and some file systems ignore case.
    while candidate.lower() in used:
        candidate, n = f"{base}_{n}", n + 1
    used.add(candidate.lower())
    return candidate
