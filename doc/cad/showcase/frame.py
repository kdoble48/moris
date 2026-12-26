#!/usr/bin/env python3
"""Title and run time for the pictures in doc/cad/img, so that each one can be read on its own, also on a phone.

    pip install pillow
    python frame.py SOURCES ../img          # frames the pictures that render.py and animate.py wrote to SOURCES
"""

import argparse
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont, ImageSequence

WIDTH = 1100
INK, SOFT, BAND, RULE, WHOLE, CUT = "#191919", "#4d4d4d", "#e9f1fb", "#257de0", "#7fa3c7", "#f2a541"
MESH_KEY = [(WHOLE, "whole grid cells"), (CUT, "cells cut to fit the surface")]

# picture: title, what is shown, run time in seconds of the MORIS mesh run on one core, color key
PICTURES = {
    "gear": ("Spur gear, meshed by MORIS", "78 mm across, 24 teeth, 1.25 mm grid", 82, None),
    "gear_mesh": ("Spur gear, cut open", "78 mm across, 1.25 mm grid", 82, MESH_KEY),
    "gear_plain": ("Crisp edges off", "Gear teeth on a 1.25 mm grid. Volume error of the gear: −0.86 % of 38,500 mm³", 26, None),
    "gear_crisp": ("Crisp edges on", "Gear teeth on a 1.25 mm grid. Volume error of the gear: +0.004 % of 38,500 mm³", 82, None),
    "pump": ("Pump housing, meshed by MORIS", "One OBJ file on a grid of 66 × 44 × 44 cells", 75, None),
    "pump_mesh": ("Pump housing, cut open", "66 × 44 × 44 cells", 75, MESH_KEY),
    "pump_crisp": ("Pump housing, top flange", "Integration mesh with crisp edges around the bolt holes", 75, None),
    "heat_sink": ("Heat sink, meshed by MORIS", "45 pins of 2.5 × 2.5 mm, 1 mm grid", 58, None),
    "heat_sink_mesh": ("Heat sink, cut open", "Pins of 2.5 × 2.5 mm, 1 mm grid", 58, MESH_KEY),
    "heat_sink_crisp": ("Heat sink, pins", "Integration mesh with crisp edges, 1 mm grid", 58, None),
    "rod": ("Connecting rod, meshed by MORIS", "Four cylinders and a box, 76 × 30 × 17 cells", 20, None),
    "rod_mesh": ("Connecting rod, cut open", "76 × 30 × 17 cells", 20, MESH_KEY),
    "rod_crisp": ("Connecting rod, small end", "Integration mesh with crisp edges", 20, None),
}


def font(size, bold=False):
    for name in (["Inter-Bold.otf", "DejaVuSans-Bold.ttf"] if bold else ["Inter-Regular.otf", "DejaVuSans.ttf"]):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size)


def wrap(text, face, width):
    lines = []
    for paragraph in text.split("\n"):
        lines.append("")
        for word in paragraph.split(" "):
            trial = f"{lines[-1]} {word}".strip()
            if face.getlength(trial) > width and lines[-1]:
                lines.append(word)
            else:
                lines[-1] = trial
    return lines


def flat(image):
    """RGB on white, at the common width."""
    image = image.convert("RGBA")
    image = Image.alpha_composite(Image.new("RGBA", image.size, "white"), image).convert("RGB")
    return image.resize((WIDTH, round(image.height * WIDTH / image.width)), Image.LANCZOS)


def framed(image, title, detail, run_time=None, key=None):
    """The picture between a title above and a color key and the run time below."""
    pad, bold, plain = 30, font(48, True), font(36)
    top = [(line, bold, 60, INK) for line in wrap(title, bold, WIDTH - 2 * pad)]
    top += [(line, plain, 47, SOFT) for line in wrap(detail, plain, WIDTH - 2 * pad)]
    bottom = wrap(f"Run time: {run_time}", plain, WIDTH - 2 * pad) if run_time else []
    head = sum(step for _, _, step, _ in top) + pad + 14
    keys = 62 if key else 0
    foot = 47 * len(bottom) + 36 if bottom else 0
    out = Image.new("RGB", (WIDTH, head + image.height + keys + foot), "white")
    out.paste(image, (0, head))
    draw, y = ImageDraw.Draw(out), pad - 6
    for line, face, step, color in top:
        draw.text((pad, y), line, font=face, fill=color)
        y += step
    y, x = head + image.height, pad
    for color, label in key or []:
        draw.rectangle([x, y + 12, x + 36, y + 48], fill=color, outline=INK)
        draw.text((x + 50, y + 9), label, font=plain, fill=INK)
        x += 50 + plain.getlength(label) + 50
    if bottom:
        y += keys
        draw.rectangle([0, y, WIDTH, y + foot], fill=BAND)
        draw.rectangle([0, y, WIDTH, y + 5], fill=RULE)
        for i, line in enumerate(bottom):
            draw.text((pad, y + 20 + 47 * i), line, font=plain, fill=INK)
    return out


def finished_part(source, target, history):
    """The animation of the pipe bracket and its last frame, with the compliance of each design."""
    image, frames, times = Image.open(source), [], []
    for i, (frame, (compliance, material)) in enumerate(zip(ImageSequence.Iterator(image), history), 1):
        times.append(frame.info.get("duration", 180))
        view = frame.convert("RGB")
        view = view.crop((0, 0, view.width, round(view.height * 0.92)))    # animate.py writes small text below
        frames.append(framed(flat(view), "Pipe bracket, shaped by MORIS",
                             f"Clamped at the left, 72 kN down at the right end\nDesign {i} of {len(history)}, {material:.0f} % material\n"
                             f"Compliance {compliance:.1f} J (solid block: 6.0 J)",
                             "35 min for all designs, one core"))
    frames[0].save(target, save_all=True, append_images=frames[1:], duration=times, loop=0, quality=62, method=4)
    frames[-1].save(target.with_name(f"{target.stem}_final.webp"), quality=86, method=6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sources", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--history", type=Path, help="JSON list of [compliance in J, material in %%] for part3d.webp")
    options = parser.parse_args()
    for name, (title, detail, seconds, key) in PICTURES.items():
        if (options.sources / f"{name}.webp").exists():
            picture = framed(flat(Image.open(options.sources / f"{name}.webp")), title, detail, f"{seconds} s, one core", key)
            picture.save(options.out / f"{name}.webp", quality=86, method=6)
    if options.history:
        finished_part(options.sources / "part3d.webp", options.out / "part3d.webp", json.loads(options.history.read_text()))
