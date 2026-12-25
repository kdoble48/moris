#!/usr/bin/env python3
"""Showcase parts for the CAD guide (doc/cad): build the geometry, write the MORIS inputs, check the meshes.

    pip install numpy manifold3d netCDF4
    python showcase.py make  work/                  # one folder per part, with part.xml (and part.obj)
    cd work/gear && moris --meshgen part.xml        # writes foreground_mesh.exo
    python showcase.py check work/                  # volume of every mesh against the CAD volume

All dimensions are in millimetres.
"""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from manifold3d import CrossSection, Manifold

SEGMENTS = 96    # facets per full turn of every round face


def cylinder(radius, height, at=(0, 0, 0), top_radius=-1.0):
    return Manifold.cylinder(height, radius, top_radius, SEGMENTS).translate(at)


def box(size, at):
    return Manifold.cube(size).translate(at)


def on_circle(tool, radius, count, phase=0.0):
    """`count` copies of a tool on a bolt circle about z."""
    return Manifold.batch_boolean(
        [tool.translate((radius, 0, 0)).rotate((0, 0, phase + 360.0 * i / count)) for i in range(count)], _ADD)


def _add():
    from manifold3d import OpType
    return OpType.Add


_ADD = _add()


# -- imported parts ----------------------------------------------------------------------------------------------


def gear(teeth=24, module=3.0, width=14.0, pressure_angle=20.0):
    """Spur gear with involute teeth, a recessed web, six lightening holes and a bore with a keyway."""
    pitch = module * teeth / 2
    base = pitch * np.cos(np.radians(pressure_angle))
    tip, root = pitch + module, pitch - 1.25 * module

    def involute(radius):
        a = np.arccos(np.minimum(base / radius, 1.0))
        return np.tan(a) - a

    half = np.pi / (2 * teeth) + involute(pitch)    # half tooth angle at the base circle
    radii = np.linspace(max(base, root), tip, 9)
    flank = np.column_stack([radii, half - involute(radii)])
    flank = np.vstack([[root, flank[0, 1]], flank])
    outline = []
    for i in range(teeth):
        middle = 2 * np.pi * i / teeth
        for r, a in flank:
            outline.append((r * np.cos(middle - a), r * np.sin(middle - a)))
        for r, a in flank[::-1]:
            outline.append((r * np.cos(middle + a), r * np.sin(middle + a)))
    blank = Manifold.extrude(CrossSection([outline]), width)
    recess = cylinder(26.0, 4.0) - cylinder(14.0, 4.0)
    blank -= recess.translate((0, 0, -0.001)) + recess.translate((0, 0, width - 3.999))
    blank -= on_circle(cylinder(4.5, 40, (0, 0, -10)), 20.0, 6, 30.0)
    return blank - cylinder(8.0, 40, (0, 0, -10)) - box((11.0, 5.0, 40), (0, -2.5, -10))


def pump():
    """Pump housing: foot with four bolts, stepped bore, bolted top flange and a tilted outlet that breaks into it."""
    solid = box((96, 64, 10), (-48, -32, 0)) + cylinder(24, 66) + cylinder(33, 9, (0, 0, 57))
    outlet = lambda r, h, start=0.0: cylinder(r, h, (0, 0, start)).rotate((0, 75, 0)).translate((0, 0, 24))
    solid += outlet(12, 50) + outlet(18, 7, 43)
    solid -= cylinder(16, 70, (0, 0, 8)) + cylinder(20, 20, (0, 0, 56)) + outlet(7.5, 70)
    solid -= on_circle(cylinder(2.4, 30, (0, 0, 50)), 28.5, 8, 22.5)
    for x, y in product((-39, 39), (-23, 23)):
        solid -= cylinder(4.5, 30, (x, y, -5)) + cylinder(7.5, 10, (x, y, 7))
    return solid


def heat_sink():
    """Pin-fin heat sink. The faces lie on quarter-cell positions of the 1 mm grid, so grid lines graze the edges."""
    solid = box((46.5, 46.5, 4.5), (0.25, 0.25, 0.25))
    pins = [box((2.5, 2.5, 18.5), (4.25 + 6 * i, 4.25 + 6 * j, 0.25)) for i, j in product(range(7), range(7))
            if (i, j) not in ((0, 0), (0, 6), (6, 0), (6, 6))]
    solid += Manifold.batch_boolean(pins, _ADD)
    for x, y in product((5.5, 41.5), repeat=2):
        solid -= cylinder(1.8, 20, (x, y, -5))
    return solid


# -- a part made of numbers only ---------------------------------------------------------------------------------

# name, centre, height along z and radius of a cylinder, or size of a box
ROD = [
    ("big end", "cylinder", (0.0, 0.0, 0.0), 22.0, 20.0),
    ("small end", "cylinder", (78.0, 0.0, 0.0), 16.0, 12.0),
    ("shank", "box", (40.0, 0.0, 0.0), (60.0, 13.0, 9.0), None),
    ("big bore", "cylinder", (0.0, 0.0, 0.0), 40.0, 13.0),
    ("small bore", "cylinder", (78.0, 0.0, 0.0), 40.0, 6.5),
]


def rod_is_solid(inside):
    """The Boolean of the connecting rod: (big end + small end + shank) - big bore - small bore."""
    return any(inside[:3]) and not any(inside[3:])


def rod():
    parts = []
    for _, kind, (x, y, z), size, radius in ROD:
        if kind == "cylinder":
            parts.append(Manifold.cylinder(size, radius, -1.0, 720, True).translate((x, y, z)))
        else:
            parts.append(Manifold.cube(size, True).translate((x, y, z)))
    return parts[0] + parts[1] + parts[2] - parts[3] - parts[4]


def rod_geometries(crisp):
    lines = []
    for name, kind, center, size, radius in ROD:
        lines += [f"    <!-- {name} -->", f'    <Geometry field_type="pre_defined" geom="{kind}">',
                  f"      <Point>{_csv(center)}</Point>"]
        if kind == "cylinder":
            lines += [f"      <Radius>{radius}</Radius>", f"      <Height>{size}</Height>"]
        else:
            lines += [f"      <Size>{_csv(size)}</Size>"]
        lines += [f"      <CrispEdges>{str(crisp).lower()}</CrispEdges>", "    </Geometry>"]
    # MORIS numbers the phases in binary, one digit per geometry: 0 is inside, 1 is outside, first geometry first
    phases = []
    for index, outside in enumerate(product((0, 1), repeat=len(ROD))):
        phases.append(f"{index},{0 if rod_is_solid([o == 0 for o in outside]) else 1}")
    return lines + [f"    <PhaseMap>{';'.join(phases)}</PhaseMap>"]


# -- MORIS input -------------------------------------------------------------------------------------------------


def _csv(values):
    return ",".join(f"{v:g}" for v in values)


def meshgen_xml(geometries, cells, origin, cell_size):
    return "\n".join([
        '<?xml version="1.0" encoding="UTF-8"?>',
        "<MeshGenerationParameterList>",
        "  <Geometries>", *geometries, "  </Geometries>",
        "  <BackgroundMeshes>",
        "    <BaseGrid>",
        f"      <Size>{_csv(cells)}</Size>",
        f"      <Dimensions>{_csv(np.array(cells) * cell_size)}</Dimensions>",
        f"      <Origin>{_csv(origin)}</Origin>",
        "    </BaseGrid>",
        '    <MeshGrids><MeshGrid ind="0">',
        "      <InitialRefinements>0</InitialRefinements><InterfaceRefinements>0</InterfaceRefinements>",
        "    </MeshGrid></MeshGrids>",
        '    <BsplineMeshes><BsplineMesh ind="0">',
        "      <MeshGridIndex>0</MeshGridIndex><PolynomialOrder>1</PolynomialOrder>",
        "    </BsplineMesh></BsplineMeshes>",
        "  </BackgroundMeshes>",
        "  <ForegroundMesh>",
        "    <DecompositionGrid>0</DecompositionGrid>",
        "    <FgPolynomialOrder>1</FgPolynomialOrder>",
        "    <TriangulateAllFgElems>false</TriangulateAllFgElems>",
        "    <OutputExtractionOperators>false</OutputExtractionOperators>",
        "  </ForegroundMesh>",
        "</MeshGenerationParameterList>", ""])


def imported(crisp):
    return ['    <Geometry field_type="object_file">', "      <FileName>part.obj</FileName>",
            "      <ObjectOrigin>0.0,0.0,0.0</ObjectOrigin>",
            f"      <CrispEdges>{str(crisp).lower()}</CrispEdges>", "    </Geometry>"]


# part: solid, cell size, grid shift in cells (keeps grid planes off the flat faces; the heat sink wants them close)
PARTS = {
    "gear": (gear, 1.25, (0.37, 0.41, 0.33)),
    "pump": (pump, 1.6, (0.37, 0.41, 0.33)),
    "heat_sink": (heat_sink, 1.0, (0.25, 0.25, 0.25)),
    "rod": (rod, 1.5, (0.37, 0.41, 0.33)),
}


def make(work, crisp=True):
    for name, (build, cell, shift) in PARTS.items():
        solid = build()
        if solid.status().name != "NoError" or solid.is_empty():
            raise RuntimeError(f"{name}: the Boolean failed ({solid.status().name})")
        folder = Path(work) / name
        folder.mkdir(parents=True, exist_ok=True)
        low, high = (np.array(v) for v in (solid.bounding_box()[:3], solid.bounding_box()[3:]))
        origin = low - (1 + np.array(shift)) * cell
        cells = np.ceil((high - origin) / cell + 1).astype(int)
        if name == "rod":
            geometries = rod_geometries(crisp)
        else:
            geometries = imported(crisp)
            mesh = solid.to_mesh()
            with open(folder / "part.obj", "w") as obj:
                obj.writelines(f"v {x:.7g} {y:.7g} {z:.7g}\n" for x, y, z in mesh.vert_properties[:, :3])
                obj.writelines(f"f {a} {b} {c}\n" for a, b, c in mesh.tri_verts + 1)
        (folder / "part.xml").write_text(meshgen_xml(geometries, cells, origin, cell))
        (folder / "exact.json").write_text(json.dumps(
            {"volume": solid.volume(), "genus": solid.genus(), "cells": cells.tolist(), "cell_size": cell}))
        print(f"{name:10s} volume {solid.volume():10.1f} mm3, {solid.genus():2d} holes, grid {_csv(cells)}")


# -- check -------------------------------------------------------------------------------------------------------


def mesh_volume(exodus, phase=0):
    """Volume of the elements of one phase (blocks named *_p<phase>)."""
    import netCDF4

    data = netCDF4.Dataset(exodus)
    points = np.column_stack([np.asarray(data[f"coord{a}"][:]) for a in "xyz"])
    total = 0.0
    for i, name in enumerate(netCDF4.chartostring(data["eb_names"][:]), 1):
        if not str(name).endswith(f"_p{phase}") or f"connect{i}" not in data.variables:
            continue
        nodes = points[np.asarray(data[f"connect{i}"][:], dtype=int) - 1]
        if nodes.shape[1] == 4:
            a, b, c = (nodes[:, k] - nodes[:, 0] for k in (1, 2, 3))
            total += abs(np.einsum("ij,ij->i", a, np.cross(b, c))).sum() / 6
        else:    # uncut cells are axis-aligned boxes
            total += np.ptp(nodes, axis=1).prod(axis=1).sum()
    return total


def check(work, limit=None):
    failed = False
    for name in PARTS:
        folder = Path(work) / name
        exact = json.loads((folder / "exact.json").read_text())["volume"]
        if not (folder / "foreground_mesh.exo").exists():
            print(f"{name:10s} no mesh")
            failed = True
            continue
        volume = mesh_volume(folder / "foreground_mesh.exo")
        error = 100 * (volume / exact - 1)
        failed |= limit is not None and abs(error) > limit
        print(f"{name:10s} CAD {exact:10.1f} mm3, mesh {volume:10.1f} mm3, error {error:+.3f} %")
    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("make", "check"))
    parser.add_argument("work")
    parser.add_argument("--no-crisp", action="store_true", help="write the inputs without <CrispEdges>")
    parser.add_argument("--limit", type=float, help="check: fail if a volume is off by more than this percentage")
    options = parser.parse_args()
    if options.command == "make":
        make(options.work, crisp=not options.no_crisp)
    else:
        raise SystemExit(check(options.work, options.limit))
