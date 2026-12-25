"""From an optimization result to a clean, checked part."""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

import numpy as np

from . import export, inspect_part
from . import held as holding
from .exodus import ReconstructError, read_exodus, read_field
from .plate import clean_plate, raw_plate
from .shapes import find_shapes
from .simplify import simplify
from .smooth import apply_holds, taubin
from .snap import assign_faces, patch_labels, snap
from .surface import Surface, compact, edge_report, extract, face_components


@dataclass
class Options:
    """Lengths named ``*_elements`` are multiples of the typical element edge."""

    blocks: list[str] | None = None
    field_name: str | None = None
    threshold: float = 0.5
    step: int = -1
    thickness: float | None = None  # for 2D results, which are extruded
    units: str | None = None  # default: the design file's units, or metres
    hold_side_sets: list[str] = field(default_factory=list)
    hold_reach_elements: float = 0.6
    smooth_iterations: int = 30
    fit_shapes: bool = True
    fit_tolerance_elements: float = 0.3
    move_limit_elements: float = 1.0  # for smoothing
    snap_limit_elements: float = 2.0  # for pulling a vertex onto a fitted shape
    simplify_elements: float = 0.05
    drop_pieces_elements: float = 8.0  # loose specks and pores up to this many element volumes go
    max_deviation_elements: float = 1.5  # a stray cube at a sharp edge sticks out by 1.4
    max_volume_change: float = 0.02
    min_thickness: float | None = None
    build_direction: tuple[float, float, float] = (0.0, 0.0, 1.0)
    overhang_angle: float = 45.0


def _drop_small(surface: Surface, elements: float) -> tuple[Surface, dict]:
    """Remove specks of material and fill pores too small to smooth."""
    small = [p for p in inspect_part.pieces(surface)[1:] if p["volume"] <= elements * surface.element_size**3]
    removed = {
        kind: {"count": len(found), "volume": sum(p["volume"] for p in found)}
        for kind, found in (
            ("specks", [p for p in small if p["kind"] == "solid"]),
            ("pores", [p for p in small if p["kind"] == "cavity"]),
        )
    }
    if small:
        keep = ~np.isin(face_components(surface.faces), [p["label"] for p in small])
        place = np.cumsum(keep) - 1
        side_sets = {n: place[f[keep[f]]] for n, f in surface.side_sets.items() if keep[f].any()}
        surface = compact(Surface(surface.vertices, surface.faces[keep], surface.element_size, side_sets))
    return surface, removed


def rebuild(surface: Surface, held: list[holding.Held], options: Options) -> tuple[Surface, np.ndarray, list, dict]:
    """Smooth, fit and simplify. Returns the surface, a label per face, the patches and notes.

    Labels: 0 is free-form, 1..H the held patches, then the fitted shapes.
    """
    size = surface.element_size
    held_label = np.full(len(surface.faces), -1)
    for i, patch in enumerate(held):
        fresh = patch.faces[held_label[patch.faces] < 0]
        held_label[fresh] = i
    holds = [(np.unique(surface.faces[held_label == i]), patch.shape) for i, patch in enumerate(held)]
    # The outline of a patch may slide along a sharp edge, but not across a larger flat face.
    for i, patch in enumerate(held):
        if patch.shape is None:
            continue
        near = np.abs(patch.shape.signed_distance(surface.vertices)) < 0.01 * size
        beside = (held_label != i) & near[surface.faces].all(axis=1)
        border = np.intersect1d(surface.faces[held_label == i], surface.faces[beside])
        if len(border):
            holds.append((border, None))
    limit = options.move_limit_elements * size
    smooth = taubin(surface, options.smooth_iterations, limit, holds)

    patches = []
    if options.fit_shapes:
        patches = find_shapes(
            smooth, options.fit_tolerance_elements * size, 16 * size**2, skip=held_label >= 0, original=surface.vertices
        )
    shaped = [(i, patch.shape) for i, patch in enumerate(held) if patch.shape is not None]
    shapes = [shape for _, shape in shaped] + [p.shape for p in patches]
    label = patch_labels(patches, len(surface.faces), len(shaped))
    for k, (i, _) in enumerate(shaped):
        label[held_label == i] = k
    pinned = np.zeros(len(surface.vertices), dtype=bool)
    for index, shape in holds:
        if shape is None:
            pinned[index] = True
    free_before = label < 0
    # Cut meshes meet a marked plane exactly; only stepped input leaves a rounded rim to fill.
    exact = np.zeros(len(shapes), dtype=bool)
    for k, (i, shape) in enumerate(shaped):
        corners = surface.vertices[np.unique(surface.faces[held_label == i])]
        exact[k] = len(corners) > 0 and np.abs(shape.signed_distance(corners)).max() < 0.01 * size
    label = assign_faces(smooth, surface.vertices, shapes, label, 0.75 * size, held_label >= 0, exact)
    label[free_before & (held_label >= 0)] = -1
    # A marked patch takes back its rounded rim, but not the flat face around it.
    for k, (i, patch_shape) in enumerate(shaped):
        around = np.abs(patch_shape.signed_distance(surface.vertices))[surface.faces].max(axis=1) < 0.01 * size
        label[(label == k) & (held_label != i) & around] = -1
    result = snap(smooth, surface.vertices, shapes, label, options.snap_limit_elements * size, pinned)
    # Marked faces have the last word where they meet a fitted shape.
    result.vertices = apply_holds(result.vertices, surface.vertices, holds, 30)

    # One numbering for both: held patches first, then fitted shapes.
    final = np.zeros(len(label), dtype=int)
    final[held_label >= 0] = held_label[held_label >= 0] + 1
    for k, (i, _) in enumerate(shaped):
        final[label == k] = i + 1
    fitted = label >= len(shaped)
    final[fitted] = label[fitted] - len(shaped) + len(held) + 1
    clean, final = simplify(result, final, options.simplify_elements * size)
    # Merging may tilt a marked face within its tolerance, so put it back exactly.
    marked = [(np.unique(clean.faces[final == i + 1]), patch.shape) for i, patch in enumerate(held) if patch.shape]
    clean.vertices = apply_holds(clean.vertices, clean.vertices, marked, 30)
    return clean, final, patches, {"smoothed_volume": smooth.volume(), "snapped_volume": result.volume()}


def _json(path: Path, data: dict) -> None:
    partial = path.with_name(path.name + ".tmp")
    partial.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    os.replace(partial, path)


def reconstruct(
    result_file: str | Path,
    output_dir: str | Path,
    design_file: str | Path | None = None,
    options: Options | None = None,
    name: str | None = None,
) -> dict:
    """Run every step, write the files and return the report."""
    options = options or Options()
    result_file, output_dir = Path(result_file), Path(output_dir)
    name = name or f"{result_file.stem}_clean"
    if Path(name).name != name:
        raise ReconstructError("the name must be a plain file name")
    design = json.loads(Path(design_file).read_text(encoding="utf-8")) if design_file else {}
    units = options.units or design.get("units", "m")
    export.unit_scale(units)

    mesh = read_exodus(result_file)
    keep = None
    if options.field_name:
        keep = read_field(result_file, mesh, options.field_name, options.step) >= options.threshold
    flat = mesh.dimension == 2
    if flat:
        if options.thickness is None:
            raise ReconstructError("this is a 2D result: give a thickness to turn it into a plate")
    elif options.thickness is not None:
        raise ReconstructError("a thickness is only for 2D results, and this one is 3D")
    blocks = mesh.select_blocks(options.blocks)
    if flat:
        raw, outline, dropped = raw_plate(mesh, blocks, options.thickness, keep, options.drop_pieces_elements)
    else:
        raw, dropped = _drop_small(extract(mesh, blocks, keep), options.drop_pieces_elements)

    warnings: list[str] = []
    held: list[holding.Held] = []
    if design_file:
        held, warnings = holding.from_design(
            raw, design, Path(design_file).parent, options.hold_reach_elements * raw.element_size
        )
    more, extra = holding.from_side_sets(raw, options.hold_side_sets)
    held, warnings = held + more, warnings + extra
    if not flat:
        held += holding.from_domain(raw, design, held)
    if any(entry["count"] for entry in dropped.values()):
        warnings.append(
            f"{dropped['specks']['count']} loose specks were removed and {dropped['pores']['count']} pores filled; "
            "volume and deviation are measured after that"
        )
    if not design_file and not options.units:
        warnings.append("no units were given, so coordinates are taken as metres")

    if flat:
        clean, label = clean_plate(
            raw, outline, options.thickness, held, options.smooth_iterations, options.simplify_elements
        )
        patches, notes = [], {"smoothed_volume": clean.volume(), "snapped_volume": clean.volume()}
    else:
        clean, label, patches, notes = rebuild(raw, held, options)
        if patches and inspect_part.self_intersections(clean):
            plain = rebuild(raw, held, replace(options, fit_shapes=False))
            if not inspect_part.self_intersections(plain[0]):
                clean, label, patches, notes = plain
                warnings.append(
                    "fitting flat and round faces made the surface cross itself, which happens with thin parts, "
                    "so the smoothed shape without fitted faces is used"
                )
    report = _report(raw, clean, label, held, patches, notes, options, units)
    report.update(source=str(result_file), blocks=[b.name for b in blocks], removed=dropped)
    report["warnings"] = warnings + report["warnings"]

    output_dir.mkdir(parents=True, exist_ok=True)
    files = {kind: output_dir / f"{name}.{kind}" for kind in ("stl", "obj", "3mf")}
    export.write_stl(files["stl"], clean, units)
    export.write_obj(files["obj"], clean)
    export.write_3mf(files["3mf"], clean, units)
    files["design"] = output_dir / f"{name}.design.json"
    _json(files["design"], _design(design, name, units, files["obj"].name, held, label))
    files["report"] = output_dir / f"{name}.report.json"
    report["files"] = {kind: str(path) for kind, path in files.items()}
    _json(files["report"], report)
    return report


def _design(design: dict, name: str, units: str, obj: str, held: list, label: np.ndarray) -> dict:
    """A design file for the clean part, so that it can go back into Blender or Moris."""
    solid = {"id": "body", "kind": "mesh", "file": obj}
    materials = {s.get("material") for s in design.get("solids", [])} - {None}
    if len(materials) == 1:
        solid["material"] = materials.pop()
    regions = []
    for i, patch in enumerate(held):
        if patch.source.get("kind") == "side_set":
            continue
        ids = np.flatnonzero(label == i + 1).tolist()
        regions.append({**patch.source, "solid": "body", "selector": {"type": "face_ids", "ids": ids}})
    result = {k: v for k, v in design.items() if k not in ("solids", "csg", "regions", "units", "name")}
    if design.get("dimension") == 2:
        result.pop("domain", None)  # a 2D grid does not fit the plate
    return {
        "schema": "moris-cad/1",
        **result,
        "dimension": 3,
        "name": name,
        "units": units,
        "solids": [solid],
        "csg": "body",
        "regions": regions,
    }


def _report(raw, clean, label, held, patches, notes, options, units) -> dict:
    size = raw.element_size
    before, after = raw.volume(), clean.volume()
    change = (after - before) / before
    offset = inspect_part.deviation(raw, clean)
    thickness = inspect_part.wall_thickness(clean)
    parts = inspect_part.pieces(clean)
    solids = [p for p in parts if p["kind"] == "solid"]
    edges = edge_report(clean.faces)
    crossings = inspect_part.self_intersections(clean)

    held_report = []
    for i, patch in enumerate(held):
        ids = np.flatnonzero(label == i + 1)
        entry = {
            "id": patch.id,
            "triangles": len(ids),
            "area": float(clean.areas()[ids].sum()),
            "area_before": float(raw.areas()[patch.faces].sum()),
            "shape": patch.shape.to_dict() if patch.shape else None,
        }
        if patch.shape is not None and len(ids):
            entry["max_offset"] = float(np.abs(patch.shape.signed_distance(clean.corners[ids].reshape(-1, 3))).max())
        held_report.append(entry)
    shape_report = []
    for i, patch in enumerate(patches):
        ids = np.flatnonzero(label == len(held) + 1 + i)
        entry = {
            **patch.shape.to_dict(),
            "fit_rms": patch.rms,
            "area": float(clean.areas()[ids].sum()),
            "face_ids": ids.tolist(),
        }
        if "radius" in entry:
            entry.update(coverage_degrees=patch.coverage, hollow=patch.hollow)
        shape_report.append(entry)

    limits = {
        "watertight": edges["open_edges"] == 0 and edges["non_manifold_edges"] == 0,
        "volume_change": abs(change) <= options.max_volume_change,
        "deviation": offset["max"] <= options.max_deviation_elements * size,
        "held_faces": all(
            h.get("max_offset", 0.0) <= 1e-6 * size and 0.7 <= h["area"] / h["area_before"] <= 1.4 for h in held_report
        ),
    }
    if options.min_thickness is not None:
        limits["thickness"] = thickness["min"] is not None and thickness["min"] >= options.min_thickness
    warnings = []
    sharpened = (notes["snapped_volume"] - notes["smoothed_volume"]) / before
    if not limits["volume_change"] and abs(sharpened) > 0.5 * abs(change):
        warnings.append(
            f"fitting flat and round faces changed the volume by {sharpened:+.1%}; Moris cuts sharp edges off, so this "
            "is right if the part should have them: then raise the volume limit, otherwise turn shape fitting off"
        )
    if crossings:
        warnings.append(f"{crossings} edges cross another face; repair them before Boolean operations")
    if len(solids) > 1:
        warnings.append(f"the part has {len(solids)} separate pieces")
    if len(parts) > len(solids):
        warnings.append(f"the part has {len(parts) - len(solids)} enclosed cavities, which trap powder or resin")
    if thickness["min"] is not None and thickness["min"] < size:
        warnings.append("the thinnest wall is under one element, so the analysis did not resolve it")
    return {
        "ok": all(limits.values()),
        "checks": limits,
        "units": units,
        "element_size": size,
        "triangles": {"before": len(raw.faces), "after": len(clean.faces)},
        "volume": {"before": before, "after": after, "change": change, "limit": options.max_volume_change, **notes},
        "deviation": {**offset, "limit": options.max_deviation_elements * size},
        "topology": {**edges, "self_intersecting_edges": crossings},
        "thickness": thickness,
        "overhangs": inspect_part.overhangs(clean, np.array(options.build_direction), options.overhang_angle),
        "pieces": parts,
        "held": held_report,
        "shapes": shape_report,
        "options": asdict(options),
        "warnings": warnings,
    }
