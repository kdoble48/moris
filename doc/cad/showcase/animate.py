#!/usr/bin/env python3
"""Animation of an optimization for doc/cad/img: one frame per design. frame.py adds the title and the run time.

    pip install pyvista netCDF4 pillow
    python animate.py part3d.webp coarse/:29 fine/:17

Each argument after the output is a folder with Exodus files `*.e-s.NNNN` and `history.json`, and the number of designs
to show. The part is the half model of the page "A finished part", mirrored about z = 0.25.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont

from render import METAL, load, plotter, surface

FULL_VOLUME = 0.5 - 0.25 * np.pi * 0.1313**2    # half of the design space, without the pipe hole
SOLID = 6.03    # compliance in J with the whole design space filled, on the finer grid


def full_part(exodus):
    grid = load(exodus)
    grid.cell_data["solid"] = grid.cell_data["phase"] == 1
    skin = surface(grid)
    # drop the symmetry plane, then mirror
    corners = skin.points[skin.regular_faces]
    keep = ~np.all(np.abs(corners[:, :, 2] - 0.25) < 1e-6, axis=1)
    half = pv.PolyData.from_regular_faces(skin.points, skin.regular_faces[keep])
    other = half.copy()
    other.points[:, 2] = 0.5 - other.points[:, 2]
    return half, other.flip_faces()


def frame(exodus):
    p = plotter((1000, 700))
    for half in full_part(exodus):
        p.add_mesh(half, color=METAL, ambient=0.2, diffuse=0.85, specular=0.2, specular_power=15)
    p.view_vector((1.3, 0.9, 1.9), (0, 1, 0))
    p.enable_parallel_projection()
    p.camera.focal_point = (1.0, 0.47, 0.25)
    p.camera.position = (1.0 + 6.5, 0.47 + 4.5, 0.25 + 9.5)
    p.camera.parallel_scale = 0.78
    image = Image.fromarray(p.screenshot(return_img=True))
    p.close()
    return image


def main(target, runs):
    font = ImageFont.truetype("DejaVuSans.ttf", 25)
    frames, step = [], 0
    for run in runs:
        folder, count = run.rsplit(":", 1)
        history = json.loads((Path(folder) / "history.json").read_text())
        files = sorted(Path(folder).glob("*.e-s.*"))
        for file, values in list(zip(files, history))[:int(count)]:
            step += 1
            image = frame(file)
            # whole part: twice the half model; compliance is twice the strain energy
            text = (f"design {step}   compliance {4 * values['strain_energy']:.1f} J (solid: {SOLID:.1f} J)   "
                    f"material {100 * values['volume'] / FULL_VOLUME:.0f} %")
            ImageDraw.Draw(image).text((24, 650), text, fill="#1b2733", font=font)
            frames.append(image)
    frames[0].save(target, save_all=True, append_images=frames[1:], duration=[180] * (len(frames) - 1) + [2500], loop=0,
                   quality=62, method=4)
    frames[-1].save(Path(target).with_name(Path(target).stem + "_final.webp"), quality=86)
    print(target, len(frames), "frames", Path(target).stat().st_size // 1024, "KB")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
