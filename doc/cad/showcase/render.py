#!/usr/bin/env python3
"""Pictures of the showcase meshes for doc/cad/img. frame.py adds the title and the run time.

    pip install pyvista netCDF4 pillow
    python render.py work/ sources/ [--plain work_without_crisp/]
    python frame.py sources/ ../img/
"""

import argparse
from pathlib import Path

import netCDF4
import numpy as np
import pyvista as pv
from PIL import Image, ImageChops

METAL, WHOLE, CUT, VOID, INK = "#8fa9bf", "#7fa3c7", "#f2a541", "#eef1f4", "#22313f"

# part: view direction, up, cutting plane normal and origin (the side the normal points to is removed), close-up
VIEWS = {
    "gear": dict(view=(0.45, -0.75, 1.0), up=(0, 0, 1), normal=(0.35, -1, 0), origin=(0, 0, 0),
                 close=dict(focal=(33, -12, 14), view=(0.5, -0.8, 0.9), scale=13)),
    "pump": dict(view=(0.55, -1.0, 0.62), up=(0, 0, 1), normal=(0, -1, 0), origin=(0, 0.13, 0),
                 close=dict(focal=(-4, -27, 64), view=(-0.1, -1.0, 0.9), scale=15)),
    "heat_sink": dict(view=(0.6, -1.0, 0.75), up=(0, 0, 1), normal=(0, -1, 0), origin=(0, 17.4, 0),
                      close=dict(focal=(29, 0, 14), view=(0.6, -1.0, 0.8), scale=9)),
    "rod": dict(view=(0.5, -1.0, 0.9), up=(0, 0, 1), normal=(0, -1, 0), origin=(0, 0.13, 0),
                close=dict(focal=(73, -8, 6), view=(0.1, -1.0, 1.0), scale=13)),
}


def load(exodus):
    """The mesh, with cell arrays `phase`, `solid` (phase 0) and `cut` (cells made by cutting a background cell)."""
    data = netCDF4.Dataset(exodus)
    points = np.column_stack([np.asarray(data[f"coord{a}"][:]) for a in "xyz"])
    cells, types, phase, cut = [], [], [], []
    for i, name in enumerate(netCDF4.chartostring(data["eb_names"][:]), 1):
        if f"connect{i}" not in data.variables:
            continue
        nodes = np.asarray(data[f"connect{i}"][:], dtype=int) - 1
        tets = nodes.shape[1] == 4
        cells.append(np.insert(nodes, 0, nodes.shape[1], axis=1).ravel())
        types.append(np.full(len(nodes), pv.CellType.TETRA if tets else pv.CellType.HEXAHEDRON))
        phase.append(np.full(len(nodes), int(str(name).rsplit("_p", 1)[1])))
        cut.append(np.full(len(nodes), tets))
    grid = pv.UnstructuredGrid(np.concatenate(cells), np.concatenate(types), points)
    grid.cell_data["phase"] = np.concatenate(phase)
    grid.cell_data["solid"] = grid.cell_data["phase"] == 0
    grid.cell_data["cut"] = np.concatenate(cut)
    return grid


def plotter(size):
    p = pv.Plotter(off_screen=True, window_size=size, lighting="none")
    p.set_background("white")
    for position, intensity in (((1, -2, 3), 0.75), ((-3, -1, 1), 0.35), ((2, 3, 1), 0.25)):
        p.add_light(pv.Light(position=position, intensity=intensity, light_type="scene light"))
    p.add_light(pv.Light(light_type="headlight", intensity=0.25))
    p.enable_anti_aliasing("ssaa")
    return p


def surface(grid):
    solid = grid.extract_cells(np.flatnonzero(grid.cell_data["solid"]))
    return solid.extract_surface(algorithm="dataset_surface").triangulate().clean()


def body(p, skin, mesh_lines=False):
    p.add_mesh(skin, color=METAL, ambient=0.18, diffuse=0.85, specular=0.25, specular_power=20,
               show_edges=mesh_lines, edge_color="#5b7389", line_width=1)


def cutaway(grid, spec, target):
    """Half of the part, with the integration mesh and the background grid on the cutting plane."""
    normal, origin = np.array(spec["normal"], float), spec["origin"]
    p = plotter((2000, 1500))
    body(p, surface(grid).clip(normal=normal, origin=origin))
    plane = grid.slice(normal=normal, origin=origin, generate_triangles=False)
    solid, cut = plane.cell_data["solid"].astype(bool), plane.cell_data["cut"].astype(bool)
    for cells, color, line, opacity in ((~solid, VOID, "#aeb9c3", 0.3), (solid & ~cut, WHOLE, INK, 1), (solid & cut, CUT, INK, 1)):
        if cells.any():
            p.add_mesh(plane.extract_cells(np.flatnonzero(cells)), color=color, show_edges=True, edge_color=line,
                       line_width=1.2, lighting=False, opacity=opacity)
    p.view_vector(spec["view"], spec["up"])
    p.enable_parallel_projection()
    p.reset_camera(bounds=surface(grid).bounds)
    p.camera.zoom(1.2)
    save(p, target)


def whole(grid, spec, target):
    p = plotter((2000, 1500))
    body(p, surface(grid))
    p.view_vector(spec["view"], spec["up"])
    p.enable_parallel_projection()
    p.reset_camera()
    p.camera.zoom(1.2)
    save(p, target)


def close_up(grid, spec, target):
    p = plotter((1000, 900))
    body(p, surface(grid), mesh_lines=True)
    view = np.array(spec["view"], float)
    p.camera_position = [tuple(spec["focal"] + 300 * view / np.linalg.norm(view)), spec["focal"], (0, 0, 1)]
    p.enable_parallel_projection()
    p.camera.parallel_scale = spec["scale"]
    save(p, target, crop=False)


def save(p, target, crop=True):
    image = Image.fromarray(p.screenshot(return_img=True))
    p.close()
    if crop:
        box = ImageChops.difference(image, Image.new("RGB", image.size, "white")).getbbox()
        image = image.crop((max(box[0] - 20, 0), max(box[1] - 20, 0), min(box[2] + 20, image.width), min(box[3] + 20, image.height)))
    image.save(target, quality=86, method=4)
    print(target, target.stat().st_size // 1024, "KB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--plain", type=Path, help="the same parts meshed without <CrispEdges>")
    parser.add_argument("--part", choices=VIEWS, help="only this part")
    options = parser.parse_args()
    options.out.mkdir(parents=True, exist_ok=True)
    for name in [options.part] if options.part else VIEWS:
        spec = VIEWS[name]
        mesh = load(options.work / name / "foreground_mesh.exo")
        whole(mesh, spec, options.out / f"{name}.webp")
        cutaway(mesh, spec, options.out / f"{name}_mesh.webp")
        close_up(mesh, spec["close"], options.out / f"{name}_crisp.webp")
        if options.plain:
            plain = load(options.plain / name / "foreground_mesh.exo")
            close_up(plain, spec["close"], options.out / f"{name}_plain.webp")
