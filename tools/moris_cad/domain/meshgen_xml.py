"""Write and check the XML input of ``moris --meshgen``.

Tags and rules follow ``projects/MRS/IOS/src/cl_Library_IO_Meshgen.cpp``.
"""

from __future__ import annotations

import itertools
import re
from pathlib import Path
from xml.etree import ElementTree

from .design import Design, DesignError, save_obj
from .grid import Grid
from .solids import Sphere

MAX_SOLIDS = 10  # the phase map has 2^n entries
ROOT = "MeshGenerationParameterList"


def _numbers(values) -> str:
    return ",".join(repr(float(v)) for v in values)


def phase_map(design: Design) -> str:
    """Map every combination of inside and outside to phase 1 (part) or 0 (void).

    Geometry 0 is the most significant bit, and a bit is 1 outside, as in ``cl_GEN_Phase_Table.cpp``.
    """
    names = list(design.solids)
    entries = []
    for index, outside in enumerate(itertools.product((False, True), repeat=len(names))):
        part = design.combine({name: not out for name, out in zip(names, outside)})
        entries.append(f"{index},{int(part)}")
    return ";".join(entries)


def write_xml(design: Design, grid: Grid, path) -> list[Path]:
    """Write the XML, plus one OBJ file next to it for each solid that Moris has no shape for.

    Returns every file written, the XML first. Run Moris in the folder of the XML, because it opens
    the OBJ files by their bare names.
    """
    path = Path(path)
    if len(design.solids) > MAX_SOLIDS:
        raise DesignError(
            f"{len(design.solids)} solids need a phase map of 2^{len(design.solids)} entries; "
            f"this writer stops at {MAX_SOLIDS}"
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    root = ElementTree.Element(ROOT)

    def add(parent, tag, text=None, **attributes):
        element = ElementTree.SubElement(parent, tag, attributes)
        element.text = text
        return element

    written = [path]
    geometries = add(root, "Geometries")
    for number, (name, solid) in enumerate(design.solids.items()):
        if solid.native:
            sphere = isinstance(solid, Sphere)
            entry = add(geometries, "Geometry", field_type="pre_defined", geom="sphere" if sphere else "plane")
            add(entry, "Point", _numbers(solid.center))
            if sphere:
                add(entry, "Radius", repr(solid.radius))
            else:
                add(entry, "Normal", _numbers(solid.normal))
        else:
            safe = re.sub(r"[^A-Za-z0-9_-]", "_", name)
            file = path.with_name(f"{path.stem}_{number}_{safe}.obj")
            save_obj(file, solid)
            written.append(file)
            entry = add(geometries, "Geometry", field_type="object_file")
            add(entry, "FileName", file.name)
            add(entry, "ObjectOrigin", "0.0,0.0,0.0")
            add(entry, "SdfShift", "0.0")
    add(geometries, "PhaseMap", phase_map(design))

    background = add(root, "BackgroundMeshes")
    base = add(background, "BaseGrid")
    add(base, "Size", ",".join(map(str, grid.elements)))
    add(base, "Dimensions", _numbers(grid.size))
    add(base, "Origin", _numbers(grid.origin))
    mesh_grid = add(add(background, "MeshGrids"), "MeshGrid", ind="0")
    add(mesh_grid, "InitialRefinements", str(grid.initial_refinement))
    add(mesh_grid, "InterfaceRefinements", str(grid.interface_refinement))
    bspline = add(add(background, "BsplineMeshes"), "BsplineMesh", ind="0")
    add(bspline, "MeshGridIndex", "0")
    add(bspline, "PolynomialOrder", str(grid.order))

    foreground = add(root, "ForegroundMesh")
    add(foreground, "DecompositionGrid", "0")
    add(foreground, "FgPolynomialOrder", "1")
    add(foreground, "TriangulateAllFgElems", "false")
    add(foreground, "OutputExtractionOperators", "false")

    ElementTree.indent(root, "    ")
    ElementTree.ElementTree(root).write(path, encoding="UTF-8", xml_declaration=True)
    if problems := validate_xml(path):
        raise DesignError("the written XML is not valid: " + "; ".join(problems))
    return written


def validate_xml(path) -> list[str]:
    """Problems that would stop the Moris parser; empty when there are none. 3D files only."""
    problems = []
    try:
        root = ElementTree.parse(path).getroot()
    except (OSError, ElementTree.ParseError) as error:
        return [f"cannot read {path}: {error}"]
    if root.tag != ROOT:
        return [f"the root is <{root.tag}>, not <{ROOT}>"]

    def numbers(parent, tag, kind=float):
        text = parent.findtext(tag) if parent is not None else None
        name = f"{parent.tag}.{tag}" if parent is not None else tag
        try:
            values = [kind(word) for word in (text or "").split(",")]
        except ValueError:
            problems.append(f"{name} is missing or not a list of numbers")
            return None
        if len(values) != 3:
            problems.append(f"{name} needs three numbers")
        return values

    for tag in ("Geometries", "BackgroundMeshes", "ForegroundMesh"):
        if len(root.findall(tag)) != 1:
            problems.append(f"<{tag}> must appear exactly once")
    if problems:
        return problems

    base = root.find("BackgroundMeshes/BaseGrid")
    elements = numbers(base, "Size", int)
    size = numbers(base, "Dimensions")
    numbers(base, "Origin")
    if min(elements or [1]) < 1 or min(size or [1.0]) <= 0.0:
        problems.append("the base grid must have positive sizes")

    def indexed(where):
        items = root.findall(f"BackgroundMeshes/{where}")
        found = sorted(item.get("ind", "") for item in items)
        if not items or len(items) > 6 or found != [str(k) for k in range(len(items))]:
            problems.append(f"{where} needs one to six entries with 'ind' counting from 0")
        return items

    grids = indexed("MeshGrids/MeshGrid")
    for mesh in indexed("BsplineMeshes/BsplineMesh"):
        if mesh.findtext("PolynomialOrder", "1") not in ("1", "2", "3"):
            problems.append("PolynomialOrder must be 1, 2 or 3")
        if mesh.findtext("MeshGridIndex", "0") not in [str(k) for k in range(len(grids))]:
            problems.append("MeshGridIndex refers to a grid that is not defined")
    if root.findtext("ForegroundMesh/DecompositionGrid", "0") not in [str(k) for k in range(len(grids))]:
        problems.append("DecompositionGrid refers to a grid that is not defined")
    if root.findtext("ForegroundMesh/FgPolynomialOrder", "1") not in ("1", "2"):
        problems.append("FgPolynomialOrder must be 1 or 2")

    geometries = root.findall("Geometries/Geometry")
    if not geometries:
        problems.append("there is no <Geometry>")
    for geometry in geometries:
        kind, shape = geometry.get("field_type"), geometry.get("geom")
        if kind == "object_file":
            file = geometry.findtext("FileName") or ""
            if not file.endswith(".obj"):
                problems.append("FileName must end in .obj")
            elif not (Path(path).parent / file).is_file():
                problems.append(f"{file} does not exist")
            numbers(geometry, "ObjectOrigin")
        elif kind == "pre_defined" and shape in ("sphere", "plane"):
            numbers(geometry, "Point")
            if shape == "plane":
                numbers(geometry, "Normal")
            else:
                try:
                    float(geometry.findtext("Radius") or "")
                except ValueError:
                    problems.append("a sphere needs a Radius")
        else:
            problems.append(f"geometry field_type={kind!r} geom={shape!r} is not checked by this tool")
    if phases := root.findtext("Geometries/PhaseMap"):
        try:
            rows = [[int(x) for x in row.split(",")] for row in phases.split(";")]
        except ValueError:
            rows = [[]]
        if any(len(row) != 2 or not 0 <= row[0] < 2 ** len(geometries) for row in rows):
            problems.append("PhaseMap needs pairs 'from,to' with 'from' below 2^geometries")
    return problems
