"""The four steps of the demo: model, export, mesh, show."""

from __future__ import annotations

import math
import os
import xml.etree.ElementTree as ElementTree
from importlib.resources import files
from pathlib import Path
from typing import Any

from moris_cad.core import Design, run_in_blender, run_moris, save_design

SOLID_PHASE = 0  # a geometry is negative inside, and the negative side is phase 0
HOLE_SIDES = 48  # must match model_bpy.py

# Millimetres
SIZE = {"length": 80.0, "width": 40.0, "height": 50.0, "thickness": 8.0, "hole_radius": 6.0}


def run_demo(
    workdir: str | os.PathLike,
    *,
    hole_radius: float = SIZE["hole_radius"],
    element_size: float = 4.0,
    backend: str = "bpy",
    render: bool = True,
    **moris_options: Any,
) -> dict[str, Any]:
    """Run the demo in ``workdir`` and report each step.

    ``moris_options`` go to ``run_moris``. If Moris cannot run, the report says so and the last
    step is skipped.
    """
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    size = SIZE | {"hole_radius": hole_radius}
    room = min(size["length"] - size["thickness"], size["width"], size["height"] - size["thickness"])
    if not 0 < 2 * hole_radius < room:
        raise ValueError(f"hole_radius must be between 0 and {room / 2:g} mm")
    if element_size <= 0:
        raise ValueError("element_size must be positive")

    model = run_in_blender(_source("model_bpy.py"), size, backend=backend, reset=backend == "bpy")
    if model["open_edges"]:
        raise RuntimeError(f"the Blender model is not watertight: {model['open_edges']} open edges")
    write_obj(workdir / "bracket.obj", model["vertices"], model["faces"])
    design = build_design(size, element_size)
    save_design(design, workdir / "design.json")
    write_meshgen_xml(design, workdir / "meshgen.xml")
    report = {
        "model": {"triangles": len(model["faces"]), "expected_volume": bracket_volume(**size)},
        "design": str(workdir / "design.json"),
        "moris": run_moris(workdir / "meshgen.xml", workdir, **moris_options),
        "shown": None,
    }
    if report["moris"]["status"] == "ok":
        mesh = next(o["path"] for o in report["moris"]["outputs"] if o["kind"] == "exodus")
        report["shown"] = show_mesh(workdir / mesh, size, workdir if render else None, backend)
    return report


def bracket_volume(length, width, height, thickness, hole_radius) -> float:
    """Exact volume of the model, whose holes are regular polygons."""
    profile = length * thickness + (height - thickness) * thickness
    hole = HOLE_SIDES / 2 * math.sin(2 * math.pi / HOLE_SIDES) * hole_radius**2
    return profile * width - 2 * hole * thickness


def write_obj(path: Path, vertices: list, faces: list) -> None:
    """Write the plain form that Moris reads: single spaces, triangles, no slashes."""
    with open(path, "w", encoding="ascii") as stream:
        for vertex in vertices:
            stream.write("v {:.9g} {:.9g} {:.9g}\n".format(*vertex))
        for face in faces:
            stream.write("f {} {} {}\n".format(*(i + 1 for i in face)))


def build_design(size: dict[str, float], element_size: float) -> Design:
    flat = [
        (0.0, size["thickness"], size["length"]),
        (0.0, size["width"]),
        (0.0, size["thickness"], size["height"]),
    ]
    origin, extent, elements = zip(*(grid_axis(planes, element_size) for planes in flat))
    return Design(
        {
            "schema": "moris-cad/1",
            "name": "demo-bracket",
            "units": "mm",
            "dimension": 3,
            "parameters": {key: {"value": value} for key, value in size.items()},
            "solids": [{"id": "bracket", "kind": "mesh", "file": "bracket.obj", "material": "steel"}],
            "csg": "bracket",
            "domain": {"origin": list(origin), "size": list(extent), "elements": list(elements)},
        }
    )


def grid_axis(planes: tuple[float, ...], h: float) -> tuple[float, float, int]:
    """Origin, length and element count along one axis.

    The grid leaves at least one element around the part. It is shifted to keep its planes as
    far as possible from the part's flat faces, because cuts along a grid plane are degenerate.
    """

    def clearance(origin: float) -> float:
        return min(min((p - origin) % h, -(p - origin) % h) for p in planes)

    origins = [min(planes) - h - h * step / 32 for step in range(32)]
    origin = max(origins, key=clearance)
    count = math.ceil((max(planes) + h - origin) / h)
    return origin, count * h, count


def write_meshgen_xml(design: Design, path: Path) -> None:
    domain = design.domain
    root = ElementTree.Element("MeshGenerationParameterList")

    def add(parent, tag, text=None, **attributes):
        element = ElementTree.SubElement(parent, tag, attributes)
        element.text = text
        return element

    def join(values):
        return ",".join(f"{v:.12g}" for v in values)

    geometries = add(root, "Geometries")
    for solid in design.solids:
        geometry = add(geometries, "Geometry", field_type="object_file")
        add(geometry, "FileName", solid.file)
        add(geometry, "ObjectOrigin", "0.0,0.0,0.0")

    background = add(root, "BackgroundMeshes")
    grid = add(background, "BaseGrid")
    add(grid, "Size", join(domain.elements))
    add(grid, "Dimensions", join(domain.size))
    add(grid, "Origin", join(domain.origin))
    mesh_grid = add(add(background, "MeshGrids"), "MeshGrid", ind="0")
    add(mesh_grid, "InitialRefinements", str(domain.initial_refinement))
    add(mesh_grid, "InterfaceRefinements", str(domain.interface_refinement))
    spline = add(add(background, "BsplineMeshes"), "BsplineMesh", ind="0")
    add(spline, "MeshGridIndex", "0")
    add(spline, "PolynomialOrder", "1")

    foreground = add(root, "ForegroundMesh")
    add(foreground, "DecompositionGrid", "0")
    add(foreground, "FgPolynomialOrder", "1")
    add(foreground, "TriangulateAllFgElems", "false")
    add(foreground, "OutputExtractionOperators", "false")

    ElementTree.indent(root)
    ElementTree.ElementTree(root).write(path, encoding="UTF-8", xml_declaration=True)


def show_mesh(
    exodus: Path, size: dict[str, float], render_dir: Path | None, backend: str
) -> dict[str, Any]:
    """Put the solid phase next to the model in Blender and compare the volumes."""
    from .exodus import read_phase_surface

    surface = read_phase_surface(exodus, SOLID_PHASE)
    gap = 1.6 * size["length"]
    args = {
        "vertices": surface.vertices.tolist(),
        "faces": [list(face) for face in surface.faces],
        "offset": [gap, 0, 0],
    }
    if render_dir and backend == "bpy":  # in an open window, the user looks for themselves
        args["image"] = str(render_dir / "bracket.png")
        args["blend"] = str(render_dir / "bracket.blend")
        args["target"] = [(gap + size["length"]) / 2, size["width"] / 2, size["height"] / 2]
        args["size"] = 1.05 * (gap + size["length"])
    run_in_blender(_source("show_bpy.py"), args, backend=backend)
    volume, expected = surface.volume(), bracket_volume(**size)
    return {
        "blocks": surface.blocks,
        "elements": surface.elements,
        "volume": volume,
        "volume_error": volume / expected - 1,
        "image": args.get("image"),
        "blend": args.get("blend"),
    }


def _source(name: str) -> str:
    return files(__package__).joinpath(name).read_text(encoding="utf-8")
