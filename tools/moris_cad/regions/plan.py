"""From ``design.json`` regions to helper geometries, a phase table and side-set names."""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import phases
from .fit import classify_patch, curvature_radius
from .geometry import (boundary_edges, inside, is_watertight, point_segment_distance, signed_volume,
                       tri_normals_areas)
from .helpers import half_space, offset_volume
from .obj import read_obj, write_obj
from .selectors import REGION_KINDS, select_faces

PLAN_SCHEMA = "moris-cad/regions-plan/1"


@dataclass
class Geometry:
    """One Moris geometry: a closed mesh or a half-space."""

    id: str
    role: str  # "solid" or "helper"
    vertices: np.ndarray | None = None
    triangles: np.ndarray | None = None
    plane: dict[str, Any] | None = None
    file: str | None = None


@dataclass
class Context:
    """Arrays behind a plan, kept for verification (not written to JSON)."""

    geometries: list[Geometry] = field(default_factory=list)
    table: list[int] = field(default_factory=list)
    patches: dict[str, dict[str, Any]] = field(default_factory=dict)
    domain: dict[str, Any] | None = None


def load_design(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def save_design(path: str | Path, design: dict[str, Any]) -> None:
    Path(path).write_text(json.dumps(design, indent=2) + "\n", encoding="utf-8")


def grid_spacing(design: dict[str, Any]) -> float | None:
    """Finest background element size implied by ``design["domain"]``."""
    dom = design.get("domain")
    if not dom:
        return None
    size = np.asarray(dom["size"], dtype=np.float64)
    elems = np.asarray(dom["elements"], dtype=np.float64)
    levels = int(dom.get("initial_refinement", 0)) + int(dom.get("interface_refinement", 0))
    return float((size / elems).max() / (2**levels))


def _domain_face(design: dict[str, Any], pts: np.ndarray, tol: float) -> tuple[int, bool] | None:
    """Domain face that all patch points lie on or beyond, as (axis, is_max)."""
    dom = design.get("domain")
    if not dom:
        return None
    lo = np.asarray(dom["origin"], dtype=np.float64)
    hi = lo + np.asarray(dom["size"], dtype=np.float64)
    for axis in range(3):
        if (pts[:, axis] <= lo[axis] + tol).all():
            return axis, False
        if (pts[:, axis] >= hi[axis] - tol).all():
            return axis, True
    return None


def plan_regions(
    design: dict[str, Any],
    base_dir: str | Path,
    out_dir: str | Path | None = None,
    *,
    base: dict[str, Any] | None = None,
    thickness: float | None = None,
    strategy: str = "offset_volume",
) -> tuple[dict[str, Any], Context]:
    """Plan helper geometries, phase table and side-set names for all regions.

    ``base`` is the phase model of the design without helpers (see
    ``phases.default_base``); pass the output of the Boolean compiler for a
    design with a ``csg`` tree. ``thickness`` is the helper offset on each
    side of the surface; the default is 2.5 background elements, because the
    meshgen route samples an OBJ as a signed-distance field on grid nodes and
    cannot see anything thinner than about two elements. ``strategy`` is
    ``offset_volume`` or ``half_space`` (flat end faces only, falls back).

    Returns ``(plan, context)``. The plan is JSON-serializable. Helper OBJ
    files are written to ``out_dir`` if it is given.
    """
    if int(design.get("dimension", 3)) != 3:
        raise ValueError("moris_cad.regions handles 3D designs only in this version")
    if strategy not in ("offset_volume", "half_space"):
        raise ValueError("strategy must be 'offset_volume' or 'half_space'")
    base_dir = Path(base_dir)
    solids = {s["id"]: s for s in design.get("solids", []) if "helper_for" not in s}
    regions = design.get("regions", [])
    warnings: list[str] = []

    meshes: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    def mesh_of(solid_id: str) -> tuple[np.ndarray, np.ndarray]:
        if solid_id not in solids:
            raise ValueError(f"region refers to unknown solid {solid_id!r}")
        solid = solids[solid_id]
        if solid.get("kind") != "mesh":
            raise ValueError(
                f"solid {solid_id!r} is a {solid.get('kind')!r}: painted regions need a mesh solid in this version"
            )
        if solid_id not in meshes:
            meshes[solid_id] = read_obj(base_dir / solid["file"])
            if not is_watertight(meshes[solid_id][1]):
                warnings.append(f"solid {solid_id!r} is not watertight; inside/outside tests may be wrong")
        return meshes[solid_id]

    if base is None:
        if isinstance(design.get("csg"), dict):
            warnings.append(
                "the design has a csg tree, but no base phase model was given: every solid is treated as a "
                "separate body and cut-outs are ignored, so side-set names and phases will not match the real part; "
                "pass base= from the Boolean compiler (moris_cad.csg)"
            )
        used = [sid for sid in solids if any(r.get("solid") == sid for r in regions)]
        base = phases.default_base(used or list(solids))
    ctx = Context(domain=design.get("domain"))
    for gid in base["geometries"]:
        v, f = mesh_of(gid)
        ctx.geometries.append(Geometry(gid, "solid", v, f, file=solids[gid]["file"]))

    h = grid_spacing(design)
    targets: list[int] = []
    entries: list[dict[str, Any]] = []
    claimed: dict[str, dict[int, str]] = {}

    for region in regions:
        rid, kind, sid = region.get("id"), region.get("kind"), region.get("solid")
        if kind not in REGION_KINDS:
            raise ValueError(f"region {rid!r}: unknown kind {kind!r}; use one of {sorted(REGION_KINDS)}")
        if sid not in base["solid_phase"]:
            raise ValueError(f"region {rid!r}: solid {sid!r} has no phase in the base phase model")
        v, f = mesh_of(sid)
        ids = select_faces(v, f, region["selector"])
        if len(ids) == 0:
            raise ValueError(f"region {rid!r}: the selector picks no faces of solid {sid!r}")
        for i in ids.tolist():
            other = claimed.setdefault(sid, {}).get(i)
            if other is not None and other != rid:
                warnings.append(f"regions {other!r} and {rid!r} overlap on solid {sid!r}; {other!r} wins there")
                break
        claimed[sid].update({i: rid for i in ids.tolist() if i not in claimed[sid]})

        _, area = tri_normals_areas(v, f[ids])
        pts = v[np.unique(f[ids])]
        span = float(np.linalg.norm(np.ptp(v, axis=0)))
        patch_size = float(np.linalg.norm(np.ptp(pts, axis=0)))
        fit = classify_patch(v, f, ids)
        solid_phase = int(base["solid_phase"][sid])
        entry: dict[str, Any] = {
            "id": rid, "kind": kind, "solid": sid, "bc": REGION_KINDS[kind]["bc"],
            "physics": REGION_KINDS[kind]["physics"], "face_count": int(len(ids)),
            "area": float(area.sum()), "fit": fit, "solid_phase": solid_phase,
        }
        if "value" in region:
            entry["value"] = region["value"]
        if "pair" in region:
            entry["pair"] = region["pair"]
        ctx.patches[rid] = {"solid": sid, "ids": ids, "mode": "interface"}

        closed = len(boundary_edges(f[ids])) == 0
        face = _domain_face(design, pts, 1e-6 * span)
        if face is not None:
            ordinal = phases.DOMAIN_SIDE_ORDINAL_3D[face]
            axis, is_max = face
            normal = np.zeros(3)
            normal[axis] = 1.0 if is_max else -1.0
            dom = design["domain"]
            bound = dom["origin"][axis] + (dom["size"][axis] if is_max else 0.0)
            on_face = select_faces(v, f, {"type": "box", "tol": 1e-6 * span,
                                          "min": [(bound if (a == axis and is_max) else -1e300) for a in range(3)],
                                          "max": [(bound if (a == axis and not is_max) else 1e300) for a in range(3)]})
            entry["domain_side_ordinal"] = ordinal
            if np.array_equal(on_face, ids):
                entry.update(mapping="domain_side_set", helper=None,
                             side_sets=phases.domain_side_sets(ordinal, solid_phase))
                ctx.patches[rid]["mode"] = "none"
                entries.append(entry)
                continue
            mapping, target = "domain_helper", solid_phase
            ctx.patches[rid]["mode"] = "domain"
        elif closed:
            entry.update(mapping="whole_surface", helper=None,
                         side_sets=[phases.interface_side_set(solid_phase, int(base["void_phase"]))],
                         double_side_set=phases.double_side_set(solid_phase, int(base["void_phase"])))
            warnings.append(f"region {rid!r} covers a whole closed surface; no helper is needed, but the set "
                            "is the body's entire interface with void")
            ctx.patches[rid]["mode"] = "none"
            entries.append(entry)
            continue
        else:
            mapping, target = "interface_helper", int(base["void_phase"])

        others = [(g.vertices, g.triangles) for g in ctx.geometries if g.role == "solid" and g.id != sid]
        d = thickness if thickness is not None else (2.5 * h if h else 0.05 * max(patch_size, 1e-12))
        d_out = d_in = float(d)
        radius = curvature_radius(fit)
        if np.isfinite(radius):
            limit = 0.8 * radius
            # the offset folds over on the side the surface curves toward
            if fit.get("convex", True) and d_in > limit:
                d_in = limit
            if not fit.get("convex", True) and d_out > limit:
                d_out = limit
        if h and min(d_out, d_in) < 2.0 * h:
            warnings.append(
                f"region {rid!r}: helper thickness {min(d_out, d_in):.4g} is below two background elements "
                f"({2 * h:.4g}); the meshgen signed-distance route may not resolve it, refine the grid"
            )
        helper_id = f"region_{rid}_helper"
        use_plane = (strategy == "half_space" and fit["type"] == "plane" and mapping == "interface_helper"
                     and np.array_equal(select_faces(v, f, {"type": "plane", "point": fit["point"],
                                                             "normal": fit["normal"], "tol": 1e-6 * span}), ids)
                     and ((v - np.asarray(fit["point"])) @ np.asarray(fit["normal"]) <= 1e-6 * span).all())
        if strategy == "half_space" and not use_plane:
            warnings.append(f"region {rid!r}: not a flat end face of the body, using an offset volume instead")
        if use_plane:
            plane = half_space(v, f, ids, d_in)
            geom = Geometry(helper_id, "helper", plane=plane)
            helper = {"id": helper_id, "type": "half_space", **plane, "band": d_in}
        else:
            shrinks = 0
            while True:
                hv, hf = offset_volume(v, f, ids, d_out, d_in)
                bad = _helper_errors(v, f, ids, hv, hf, min(d_out, d_in), inward=(mapping == "domain_helper"),
                                     others=None if mapping == "domain_helper" else others)
                if bad == 0 or shrinks == 5:
                    break
                d_out, d_in, shrinks = d_out / 2, d_in / 2, shrinks + 1
            if shrinks:
                state = "still touches other faces" if bad else "isolates the patch"
                warnings.append(
                    f"region {rid!r}: the helper reached faces outside the patch (thin wall, narrow gap or tight "
                    f"curve), so its thickness was halved {shrinks} time(s) to {min(d_out, d_in):.4g} and it now {state}"
                )
                if h and min(d_out, d_in) < 2.0 * h:
                    warnings.append(
                        f"region {rid!r}: helper thickness {min(d_out, d_in):.4g} is now below two background "
                        f"elements ({2 * h:.4g}); refine the grid near this region"
                    )
            file = None
            if out_dir is not None:
                Path(out_dir).mkdir(parents=True, exist_ok=True)
                file = f"{helper_id}.obj"
                write_obj(Path(out_dir) / file, hv, hf)
            geom = Geometry(helper_id, "helper", hv, hf, file=file)
            helper = {"id": helper_id, "type": "offset_volume", "kind": "mesh", "file": file,
                      "d_out": d_out, "d_in": d_in, "watertight": bool(is_watertight(hf)),
                      "volume": signed_volume(hv, hf), "triangles": int(len(hf))}
            if not helper["watertight"]:
                warnings.append(f"region {rid!r}: helper volume is not watertight (non-manifold patch?)")
        helper["geometry_index"] = len(ctx.geometries)
        helper["splits_phase"] = target
        ctx.geometries.append(geom)
        ctx.patches[rid]["helper_slot"] = len(targets)
        targets.append(target)
        entry.update(mapping=mapping, helper=helper)
        entries.append(entry)

    table, new_phases = phases.augment_phase_table(base["table"], targets)
    ctx.table = table
    names = list(base.get("phase_names") or [f"p_{i}" for i in range(max(base["table"]) + 1)])
    by_id = {e["id"]: e for e in entries}
    for entry in entries:
        slot = ctx.patches[entry["id"]].get("helper_slot")
        if slot is None:
            continue
        new = new_phases[slot]
        s = entry["solid_phase"]
        entry["region_phase"] = new
        ctx.patches[entry["id"]]["phase"] = new
        if entry["mapping"] == "interface_helper":
            names.append(f"void_at_{entry['id']}")
            entry["side_sets"] = [phases.interface_side_set(s, new)]
            entry["double_side_set"] = phases.double_side_set(s, new)
        else:
            names.append(f"{entry['solid']}_at_{entry['id']}")
            entry["side_sets"] = phases.domain_side_sets(entry["domain_side_ordinal"], new)
            entry["extra_material_phase"] = new
            entry["continuity_double_side_set"] = phases.double_side_set(s, new)
            warnings.append(
                f"region {entry['id']!r} is part of a domain face, so the helper splits the solid: give phase "
                f"{new} the same material as phase {s} and couple them on {entry['continuity_double_side_set']}"
            )
    for entry in entries:
        pair = by_id.get(entry.get("pair"))
        if entry["kind"] == "contact" and pair and len(entry["side_sets"]) == 1 and len(pair["side_sets"]) == 1:
            entry["contact_set"] = phases.nonconformal_side_set(entry["side_sets"][0], pair["side_sets"][0])

    material_phases: dict[str, list[int]] = {}
    for sid, p in base["solid_phase"].items():
        extra = [e["extra_material_phase"] for e in entries if e["solid"] == sid and "extra_material_phase" in e]
        material_phases[sid] = [int(p), *extra]
    # the body's whole surface toward void is now spread over several sets
    surface_sets: dict[str, list[str]] = {}
    for sid, ps in material_phases.items():
        voids = [int(base["void_phase"])] + [e["region_phase"] for e in entries
                                              if e["solid"] == sid and e["mapping"] == "interface_helper"]
        surface_sets[sid] = [phases.interface_side_set(p, q) for p in ps for q in voids]
    plan = {
        "schema": PLAN_SCHEMA,
        "design": design.get("name"),
        "geometries": [
            {"index": i, "id": g.id, "role": g.role, "kind": "plane" if g.plane else "mesh",
             **({"file": g.file} if g.file else {}), **({"params": g.plane["params"]} if g.plane else {})}
            for i, g in enumerate(ctx.geometries)
        ],
        "phase_table": table,
        "phase_names": names,
        "void_phase": int(base["void_phase"]),
        "material_phases": material_phases,
        "bulk_sets": {sid: [n for p in ps for n in phases.bulk_sets(p)] for sid, ps in material_phases.items()},
        "surface_sets": surface_sets,
        "moris": {
            "gen_phase_table": phases.phase_table_string(table),
            "meshgen_phase_map": phases.phase_map_string(table),
            "meshgen_geometries_xml": geometries_xml(ctx.geometries, table),
        },
        "regions": entries,
        "warnings": warnings,
    }
    return plan, ctx


def _helper_errors(v: np.ndarray, f: np.ndarray, ids: np.ndarray, hv: np.ndarray, hf: np.ndarray,
                   thickness: float, inward: bool, per_face: int = 3,
                   others: list[tuple[np.ndarray, np.ndarray]] | None = None) -> int:
    """Count surface samples of the body that a helper volume gets wrong.

    Deterministic samples on every face, moved a hair off the surface (into
    the body for a domain helper). A sample on a painted face must be inside
    the helper and a sample on any other face must not. Samples next to the
    patch boundary are skipped. No sample just outside one of the ``others``
    (the remaining solids) may be inside the helper either: across a narrow
    gap the helper would claim the void that the other body faces.
    """
    eps = 0.02 * thickness
    w = np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])[:per_face]
    fn, _ = tri_normals_areas(v, f)
    pts = np.einsum("sk,fkd->fsd", w, v[f]).reshape(-1, 3)
    face = np.repeat(np.arange(len(f)), len(w))
    moved = pts + (-eps if inward else eps) * fn[face]
    painted = np.zeros(len(f), dtype=bool)
    painted[ids] = True
    e = boundary_edges(f[ids])
    near = point_segment_distance(pts, v[e[:, 0]], v[e[:, 1]]) < 4 * eps
    wrong = int(((inside(moved, hv, hf) != painted[face]) & ~near).sum())
    for ov, of in others or []:
        on, _ = tri_normals_areas(ov, of)
        opts = np.einsum("sk,fkd->fsd", w, ov[of]).reshape(-1, 3) + eps * np.repeat(on, len(w), axis=0)
        wrong += int(inside(opts, hv, hf).sum())
    return wrong


def geometries_xml(geometries: list[Geometry], table: list[int]) -> str:
    """``<Geometries>`` block for a ``moris --meshgen`` XML file.

    Tags follow ``Library_IO_Meshgen::load_GEN_parameters_from_xml``:
    ``object_file`` with ``FileName``/``ObjectOrigin``/``SdfShift`` and
    ``pre_defined`` ``plane`` with ``Point``/``Normal``, then ``PhaseMap``.
    """
    lines = ["<Geometries>"]
    for g in geometries:
        lines.append(f"    <!-- geometry: {g.id} ({g.role}) -->")
        if g.plane:
            c = ",".join(repr(float(x)) for x in g.plane["params"]["center"])
            n = ",".join(repr(float(x)) for x in g.plane["params"]["normal"])
            lines += ['    <Geometry field_type="pre_defined" geom="plane">',
                      f"        <Point>{c}</Point>", f"        <Normal>{n}</Normal>", "    </Geometry>"]
        else:
            lines += ['    <Geometry field_type="object_file">',
                      f"        <FileName>{g.file or g.id + '.obj'}</FileName>",
                      "        <ObjectOrigin>0.0,0.0,0.0</ObjectOrigin>",
                      "        <SdfShift>0.0</SdfShift>", "    </Geometry>"]
    lines += [f"    <PhaseMap>{phases.phase_map_string(table)}</PhaseMap>", "</Geometries>"]
    return "\n".join(lines) + "\n"


def apply_plan_to_design(design: dict[str, Any], plan: dict[str, Any], plan_file: str = "regions_plan.json") -> dict[str, Any]:
    """Copy of ``design`` with the helpers listed under ``region_helpers``.

    Helpers are **not** put into ``solids``: a design without a ``csg`` tree
    means "join all solids", so every other tool would add the helper volumes
    to the part. ``region_helpers`` is a key of its own that other areas keep
    and ignore. Each entry has ``id``, ``kind``, ``helper_for`` and ``file``
    or ``params``. Helper solids left in ``solids`` by an earlier version are
    removed. All other keys are kept as they are.
    """
    out = copy.deepcopy(design)
    if "solids" in out:
        out["solids"] = [s for s in out["solids"] if "helper_for" not in s]
    helpers = []
    for entry in plan["regions"]:
        helper = entry.get("helper")
        if not helper:
            continue
        item = {"id": helper["id"], "kind": helper["kind"], "helper_for": entry["id"]}
        if helper["kind"] == "mesh":
            item["file"] = helper["file"]
        else:
            item["params"] = helper["params"]
        helpers.append(item)
    out["region_helpers"] = helpers
    out["regions_plan"] = plan_file
    return out
