"""Write STL, OBJ and 3MF.

STL has no unit field, so its numbers are millimetres, as slicers expect. 3MF
states its unit. OBJ stays in the design's own units and in the dialect that
the current Moris loader reads: ``v x y z`` and ``f i j k``, nothing else.
"""

from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np

from .exodus import ReconstructError
from .surface import Surface

MILLIMETRES = {"m": 1000.0, "cm": 10.0, "mm": 1.0, "um": 0.001, "in": 25.4, "ft": 304.8}


def unit_scale(units: str) -> float:
    if units not in MILLIMETRES:
        raise ReconstructError(f"unknown unit '{units}' (use one of: {', '.join(MILLIMETRES)})")
    return MILLIMETRES[units]


def write_stl(path: Path, surface: Surface, units: str) -> None:
    record = np.zeros(len(surface.faces), dtype=[("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("extra", "<u2")])
    record["normal"] = surface.normals()
    record["corners"] = surface.corners * unit_scale(units)
    with open(path, "wb") as file:
        file.write(b"moris_cad reconstruct, units: mm".ljust(80, b"\0"))
        file.write(np.uint32(len(record)).astype("<u4").tobytes())
        file.write(record.tobytes())


def write_obj(path: Path, surface: Surface) -> None:
    with open(path, "w", encoding="ascii", newline="\n") as file:
        file.writelines(f"v {x:.17g} {y:.17g} {z:.17g}\n" for x, y, z in surface.vertices.tolist())
        file.writelines(f"f {a} {b} {c}\n" for a, b, c in (surface.faces + 1).tolist())


def read_obj(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read vertices and triangles; slashes are ignored and polygons are fanned."""
    points, faces = [], []
    for line in Path(path).read_text().splitlines():
        words = line.split()
        if words[:1] == ["v"]:
            points.append([float(w) for w in words[1:4]])
        elif words[:1] == ["f"]:
            ring = [int(w.split("/")[0]) for w in words[1:]]
            ring = [i - 1 if i > 0 else len(points) + i for i in ring]
            faces += [(ring[0], b, c) for b, c in zip(ring[1:], ring[2:])]
    return np.array(points, dtype=float).reshape(-1, 3), np.array(faces, dtype=np.int64).reshape(-1, 3)


def write_3mf(path: Path, surface: Surface, units: str) -> None:
    points = (surface.vertices * unit_scale(units)).tolist()
    body = "".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>\n<model unit="millimeter" xml:lang="en-US" '
            'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">\n'
            '<resources><object id="1" type="model"><mesh><vertices>\n',
            *(f'<vertex x="{x:.9g}" y="{y:.9g}" z="{z:.9g}"/>\n' for x, y, z in points),
            "</vertices><triangles>\n",
            *(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>\n' for a, b, c in surface.faces.tolist()),
            '</triangles></mesh></object></resources><build><item objectid="1"/></build></model>\n',
        ]
    )
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>',
        )
        archive.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Target="/3D/3dmodel.model" Id="rel0" '
            'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>',
        )
        archive.writestr("3D/3dmodel.model", body)
