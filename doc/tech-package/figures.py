#!/usr/bin/env python3
"""Figures of the technical package: adds the run time to every picture and draws the run time charts.

    pip install matplotlib pillow
    python figures.py SOURCES          # SOURCES holds the pictures without the run time strip
    python figures.py --charts         # only the two charts and the table, from run_times.json

Every time comes from run_times.json, so a corrected time reaches the pictures, the charts and the table together.
"""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont, ImageSequence

HERE = Path(__file__).resolve().parent
CAD = HERE.parent / "cad" / "img"
DATA = json.loads((HERE / "run_times.json").read_text())
RUNS = DATA["runs"]
MACHINE = DATA["machine"]
MARKS = {"rerun": " ¹", "sum": " ²", "messages": " ³"}    # footnotes of the table; a plain time is from the clock in the MORIS log
INK, SOFT, BAND, RULE = "#191919", "#555555", "#e9f1fb", "#257de0"
AREAS = {"cad": ("CAD meshes", "#257de0"), "opt": ("Optimization", "#f47230"), "gear": ("Gears and contact", "#008a17"),
         "ccx": ("Regular FEA, for comparison", "#6a4ce2")}
plt.rcParams["font.family"] = ["Inter", "DejaVu Sans"]


def clock(seconds):
    """Seconds as text with a unit that suits the size."""
    if seconds < 100:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.0f} min" if seconds >= 600 else f"{seconds / 60:.1f} min"
    hours, minutes = divmod(round(seconds / 60), 60)
    return f"{hours} h {minutes} min"


def t(run):
    return clock(RUNS[run]["seconds"])


def span(runs):
    """'55 to 78 min', the shortest and longest of several runs."""
    seconds = sorted(RUNS[run]["seconds"] for run in runs)
    low, high = clock(seconds[0]), clock(seconds[-1])
    if low == high:
        return low
    return f"{low.rsplit(' ', 1)[0]} to {high}" if low.split()[1:] == high.split()[1:] else f"{low} to {high}"


def cells(run):
    return f"{RUNS[run]['unknowns']:,} unknowns"


def font(size, bold=False):
    name = font_manager.FontProperties(family=["Inter", "DejaVu Sans"], weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(name), size)


def wrap(draw, text, face, width):
    lines = [""]
    for word in text.split():
        trial = f"{lines[-1]} {word}".strip()
        if draw.textlength(trial, font=face) > width and lines[-1]:
            lines.append(word)
        else:
            lines[-1] = trial
    return lines


def with_strip(image, head, detail):
    """The picture with a band below it: the run time in bold, then the size of the run and the machine."""
    size = max(20, round(image.width / 36))
    pad, bold, plain = round(size * 0.8), font(size, True), font(round(size * 0.86))
    draw = ImageDraw.Draw(image)
    rows = [(line, bold) for line in wrap(draw, head, bold, image.width - 2 * pad)]
    rows += [(line, plain) for line in wrap(draw, detail, plain, image.width - 2 * pad) if line]
    step = round(size * 1.36)
    out = Image.new("RGB", (image.width, image.height + step * len(rows) + 2 * pad), BAND)
    out.paste(image, (0, 0))
    draw = ImageDraw.Draw(out)
    draw.rectangle([0, image.height, image.width, image.height + max(3, size // 8)], fill=RULE)
    for i, (line, face) in enumerate(rows):
        draw.text((pad, image.height + pad + i * step), line, font=face, fill=INK if face is bold else SOFT)
    return out


def flat(image):
    """RGB on white."""
    image = image.convert("RGBA")
    return Image.alpha_composite(Image.new("RGBA", image.size, "white"), image).convert("RGB")


def stamp(source, target, head, detail):
    image = Image.open(source)
    if getattr(image, "n_frames", 1) > 1:
        frames, times = [], []
        for frame in ImageSequence.Iterator(image):
            frames.append(with_strip(flat(frame), head, detail))
            times.append(frame.info.get("duration", 100))
        frames[0].save(target, save_all=True, append_images=frames[1:], duration=times, loop=0, quality=75, method=4)
        return
    out = with_strip(flat(image), head, detail)
    out.save(target, quality=86, method=6)


def pictures():
    """source name: (target, bold line, second line)"""
    front, letters = ["NA", "NB", "NC", "ND", "NE", "NF", "NG"], "ABCDEFG"
    each = ", ".join(f"{a} {RUNS[r]['seconds'] / 60:.0f}" for a, r in zip(letters, front)) + " min"
    top = max(RUNS[r]["unknowns"] for r in front)
    joint = f"60 steps, up to {top:,} unknowns, one core per design, {MACHINE}."
    fine = ["FNB", "FNC", "FND", "FNF"]
    turn, tooth = RUNS["turn"], RUNS["anim"]
    img = HERE / "img"
    table = {
        "joint-80mm-access-pareto-front.png": (img / "joint-front.webp", f"Run time: {span(front)} per design",
            f"{joint} The four checks on 4.2 mm cells: {span(fine)} each."),
        "joint-80mm-access-front-designs.png": (img / "joint-designs.webp", f"Run time: {each}", joint),
        "joint-80mm-access-convergence.png": (img / "joint-convergence.webp", f"Run time: {each}",
            f"C from few large holes: {t('NCb')}. {joint}"),
        "joint-c-finer-cells.png": (img / "joint-c-finer.webp",
            f"Run time: 8.3 mm cells {t('NC')} on 1 core, 2.8 mm cells {t('C36')} on 4 cores",
            f"{RUNS['NC']['unknowns']:,} and {RUNS['C36']['unknowns']:,} unknowns at most, {MACHINE}. "
            "The finer time is the sum of its logged solves."),
        "forces-over-turn.png": (img / "gear-forces-over-turn.webp", f"Run time: about {t('turn')} for 241 positions",
            f"{turn['unknowns']:,} unknowns, one core, {MACHINE}. Read from the start and finish messages, not a timer."),
        "stress-finer-cells.png": (img / "gear-stress-finer-cells.webp",
            f"Run time: 0.6 mm {t('W5')}, 1.25 mm {t('U444')}, 2.5 mm about {t('turn')}",
            f"0.6 mm: 14 positions, {cells('W5')}. 1.25 mm: 28 positions, {cells('U444')}. 2.5 mm: 241 positions, "
            f"{cells('turn')}, all three planets. One core each, {MACHINE}."),
        "tooth-forces-against-calculix.png": (img / "gear-forces-against-calculix.webp",
            f"Run time per position: 0.08 mm cells {tooth['each']}, CalculiX {RUNS['ccx']['each']}",
            f"0.08 mm: 8 of the 24 positions timed, {tooth['size']} unknowns. Whole curves: 1.25 mm {t('U444')} (28 positions), "
            f"CalculiX {t('ccx')} (16 positions). One core each, {MACHINE}."),
        "pressure-0.04mm-against-hertz.png": (img / "gear-pressure-hertz.webp", f"Run time: {t('FINE')}",
            f"{cells('FINE')}, 8 load steps, one core, {MACHINE}."),
        "contact-stress-and-mesh-still.png": (img / "gear-stress-and-mesh.webp", f"Run time: {tooth['each']} per position",
            f"{tooth['size']} unknowns, one core, {MACHINE}."),
        "tooth-forces-zones-from-solve.png": (img / "gear-zones.webp",
            f"Run time: refined {t('ZONE')}, uniform {t('U444')}",
            f"28 positions each, one core, {MACHINE}. Refined: {cells('ZONE')}. Uniform: {cells('U444')}."),
        "stress-against-depth.png": (img / "gear-stress-depth.webp", f"Run time: {t('HB640')}",
            f"{cells('HB640')}, one core, {MACHINE}."),
        "boss-3d.png": (img / "boss-fillet.webp", f"Run time: sharp {t('B0')}, blend {t('B4')}, CAD fillet {t('BF')}",
            f"Time to mesh, one core each, {MACHINE}."),
        "chamfer-3d.png": (img / "chamfer.webp", f"Run time: {span(['C45', 'C45P', 'C30', 'C30A'])} per mesh",
            f"One core each, {MACHINE}."),
        "cad/part3d.webp": (CAD / "part3d.webp", f"Run time: {clock(RUNS['p3c']['seconds'] + RUNS['p3f']['seconds'])}",
            f"Coarse grid {t('p3c')}, fine grid {t('p3f')}, up to {cells('p3f')}, one core, cloud machine (Xeon 2.1 GHz)."),
        "cad/bolted_bracket.webp": (CAD / "bolted_bracket.webp", f"Run time: {span(['C15', 'C25', 'C35'])} per design",
            f"60 steps, up to {cells('C35')}, one core, {MACHINE}."),
    }
    table["cad/part3d_final.webp"] = (CAD / "part3d_final.webp", *table["cad/part3d.webp"][1:])
    table["cad/bolted_bracket_card.webp"] = (CAD / "bolted_bracket_card.webp", *table["cad/bolted_bracket.webp"][1:])
    for name in ("gear_develop", "pump_develop", "heat_sink_develop", "fillet", "plates", "sketch_mesh"):
        table[f"cad/{name}.webp"] = (CAD / f"{name}.webp", "Run time: not recorded", "")
    for part in ("gear", "pump", "heat_sink", "rod"):
        for tail in ("", "_mesh", "_crisp", "_plain"):
            run = f"cad_{part}" + ("_plain" if tail == "_plain" else "")
            table[f"cad/{part}{tail}.webp"] = (CAD / f"{part}{tail}.webp", f"Run time: {t(run)} to mesh the whole part",
                f"One core, {MACHINE}.")
    return table


def chart_runs(target):
    """All runs on one time axis."""
    rows = []
    for area in AREAS:
        rows += [(area, None)] + [(area, r) for r in RUNS.values() if r["area"] == area and r.get("chart")]
    fig, ax = plt.subplots(figsize=(7.2, 0.52 * len(rows) + 2.9), dpi=150)
    low = 1 / 12
    for y, (area, run) in enumerate(rows):
        name, color = AREAS[area]
        if run is None:
            ax.text(low * 1.35, y + 0.1, name, fontsize=13, fontweight="bold", color=INK, va="center")
            ax.plot([low], [y + 0.1], "s", color=color, ms=9, clip_on=False)
            continue
        minutes = run["seconds"] / 60
        ax.plot([low, minutes], [y, y], color=color, lw=2, alpha=0.35)
        ax.plot(minutes, y, "o", color=color, ms=10)
        ax.annotate(("about " if run.get("rough") else "") + clock(run["seconds"]), (minutes, y), (10, 0),
                    textcoords="offset points", fontsize=12, fontweight="bold", color=INK, va="center")
        ax.text(low * 0.9, y - 0.02, run["chart"], fontsize=11, color=INK, va="center", ha="right")
    ax.set(xscale="log", xlim=(low, 16000), ylim=(len(rows) - 0.4, -0.6), yticks=[])
    ax.set_xticks([0.1, 1, 10, 60, 600], ["6 s", "1 min", "10 min", "1 h", "10 h"], fontsize=11)
    ax.minorticks_off()
    ax.grid(axis="x", color="#dddddd", lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_xlabel("Wall clock time of the whole run (each gridline is 6 to 10 times the last)", fontsize=11, color=INK)
    ax.xaxis.set_label_coords(0.2, -0.045)
    fig.subplots_adjust(left=0.47, right=0.985, top=0.885, bottom=0.085)
    fig.text(0.02, 0.972, "How long each run took", fontsize=19, fontweight="bold", color=INK)
    fig.text(0.02, 0.925, "Bolted joint, planetary gear and CAD meshes, solved with Moris.\n"
             f"One core unless the row says 4, {MACHINE}.", fontsize=11.5, color=SOFT)
    fig.text(0.02, 0.012, "k = thousand unknowns. “About”: read from messages, not from a timer.", fontsize=10.5, color=SOFT)
    save(fig, target)


def chart_scaling(target):
    """Time against cores, and memory against the number of unknowns."""
    s = DATA["scaling"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 11), dpi=150)
    for key, color, spot in (("cantilever", "#257de0", (1.33, 590)), ("filter", "#f47230", (0.97, 48))):
        case = s[key]
        cores = [1, 2, 4]
        a.plot(cores, case["seconds"], "-o", color=color, lw=2, ms=9)
        a.plot(cores, [case["seconds"][0] / c for c in cores], "--", color="#999999", lw=1.2, zorder=1)
        for c, v in zip(cores, case["seconds"]):
            a.text(c * 1.03, v * 1.13, f"{v:.0f} s", fontsize=12, fontweight="bold", color=INK)
        a.text(*spot, case["label"], fontsize=11.5, color=INK, va="center")
    a.text(3.0, 25, "dashed: perfect speed-up", fontsize=11, color=SOFT, ha="center")
    a.set(xscale="log", yscale="log", xlim=(0.93, 4.9), ylim=(20, 800))
    a.set_xticks([1, 2, 4], ["1", "2", "4"])
    a.set_yticks([30, 60, 120, 240, 480], ["30", "60", "120", "240", "480"])
    a.minorticks_off()
    a.set_xlabel("Number of cores", fontsize=12)
    a.set_ylabel("Wall clock time, s", fontsize=12)
    a.set_title("Four cores: about 3.5 times faster", fontsize=14, fontweight="bold", loc="left")
    b.axhline(15.6, color="#ec4647", lw=1.6)
    b.text(20.8, 16.8, "memory of the machine: 15.6 GB", fontsize=11.5, color=INK)
    for dim, color, name, spot in (("3d", "#6a4ce2", "3D", (30, 6)), ("2d", "#008a17", "2D", (330, 2.3))):
        points = [p for p in s["memory"] if p["dim"] == dim]
        for p in points:
            b.plot(p["k"], p["GB"], "o" if p["finished"] else "X", color=color, ms=10 if p["finished"] else 12)
            b.annotate(p["label"], (p["k"], p["GB"]), (0, -17), textcoords="offset points", fontsize=11, color=INK, va="center",
                       ha="center")
        b.text(*spot, name, fontsize=17, fontweight="bold", color=color)
    b.set(xscale="log", yscale="log", xlim=(20, 2500), ylim=(0.8, 26))
    b.set_xticks([30, 100, 300, 1000], ["30,000", "100,000", "300,000", "1,000,000"])
    b.set_yticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
    b.minorticks_off()
    b.set_xlabel("Number of unknowns (displacements)", fontsize=12)
    b.set_ylabel("Peak memory, GB", fontsize=12)
    b.set_title("In 3D, memory runs out before time does", fontsize=14, fontweight="bold", loc="left")
    for ax in (a, b):
        ax.grid(color="#e3e3e3", lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=11.5)
    fig.subplots_adjust(left=0.115, right=0.975, top=0.86, bottom=0.095, hspace=0.36)
    fig.text(0.02, 0.968, "What more cores and finer grids cost", fontsize=19, fontweight="bold", color=INK)
    fig.text(0.02, 0.913, "Elastic parts under load, solved with Moris (direct solver MUMPS).\n"
             f"One evaluation = one solve with gradients. {MACHINE[0].upper() + MACHINE[1:]}.", fontsize=11.5, color=SOFT)
    fig.text(0.02, 0.012, "X: stopped because the memory was full, so the true need is higher.\n"
             "3D runs of more than one core: memory of all processes together.", fontsize=10.5, color=SOFT)
    save(fig, target)


def save(fig, target):
    fig.canvas.draw()
    Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba()).convert("RGB").save(target, quality=90, method=6)
    plt.close(fig)


def table():
    """run_times.md: every run, included by run-times.md"""
    lines = ["| Run | Wall time | Unknowns | Cores |", "|---|---|---|---|"]
    for area, (name, _) in AREAS.items():
        lines.append(f"| **{name}** | | | |")
        for r in RUNS.values():
            if r["area"] == area:
                size = f"{r['unknowns']:,}" if r.get("unknowns") else r.get("size", "")
                lines.append(f"| {r['name']} | {'about ' if r.get('rough') else ''}{clock(r['seconds'])}{MARKS.get(r['source'], '')} | {size} | {r['cores']} |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("sources", nargs="?", type=Path, help="folder with the pictures without the strip")
    parser.add_argument("--charts", action="store_true", help="only the charts and the table")
    args = parser.parse_args()
    if not args.charts and not args.sources:
        parser.error("give the folder with the source pictures, or --charts")
    (HERE / "_generated").mkdir(exist_ok=True)
    (HERE / "img").mkdir(exist_ok=True)
    chart_runs(HERE / "img" / "run-times.webp")
    chart_scaling(HERE / "img" / "scaling.webp")
    (HERE / "_generated" / "run_times.md").write_text(table())
    if not args.charts:
        for source, (target, head, detail) in pictures().items():
            stamp(args.sources / source, target, head, detail)
            print(target.name, "|", head)


if __name__ == "__main__":
    main()
