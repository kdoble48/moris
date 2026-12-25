"""Agent-callable tools of ``moris_cad.regions`` (discovered through ``TOOLS``).

Arguments and results are JSON-serializable, and large data moves as files.
Nothing here imports Blender; ``blender_*_code`` return Python text to send
through a Blender MCP server's "execute code" tool.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from . import emulate
from .obj import read_obj
from .plan import apply_plan_to_design, load_design, plan_regions, save_design
from .selectors import REGION_KINDS, select_faces


def list_region_kinds() -> dict[str, dict[str, str]]:
    """Region kinds a face can be painted with, and what each one means."""
    return REGION_KINDS


def check_regions(design_path: str) -> dict[str, Any]:
    """Count the triangles each region of a design selects, and report problems.

    Returns ``{"ok": bool, "regions": {id: {"kind", "solid", "faces"}}, "errors": [...]}``.
    """
    path = Path(design_path)
    design = load_design(path)
    solids = {s["id"]: s for s in design.get("solids", [])}
    out: dict[str, Any] = {"ok": True, "regions": {}, "errors": []}
    for region in design.get("regions", []):
        rid = region.get("id")
        try:
            if region.get("kind") not in REGION_KINDS:
                raise ValueError(f"unknown kind {region.get('kind')!r}")
            solid = solids.get(region.get("solid"))
            if solid is None or solid.get("kind") != "mesh":
                raise ValueError(f"solid {region.get('solid')!r} is missing or is not a mesh")
            v, f = read_obj(path.parent / solid["file"])
            count = int(len(select_faces(v, f, region["selector"])))
            if count == 0:
                raise ValueError("the selector picks no faces")
            out["regions"][rid] = {"kind": region["kind"], "solid": region["solid"], "faces": count}
        except (ValueError, KeyError, OSError) as err:
            out["ok"] = False
            out["errors"].append(f"region {rid!r}: {err}")
    return out


def plan_region_helpers(design_path: str, out_dir: str = "", thickness: float = 0.0,
                        strategy: str = "offset_volume", update_design: bool = True,
                        verify_samples: int = 4000) -> dict[str, Any]:
    """Build helper geometries, the phase table and side-set names for a design.

    Writes ``regions_plan.json`` and one OBJ per helper into ``out_dir`` (the
    design's folder by default). With ``update_design`` the helpers are listed
    in the design under ``region_helpers`` (never in ``solids``, so they do
    not become part of the part). ``thickness`` 0 means 2.5
    background elements. With ``verify_samples`` > 0 the plan is checked by
    sampling and the result is stored under ``"verification"``.

    Returns ``{"plan": path, "side_sets": {region: [names]}, "phase_table": str,
    "accuracy": float | None, "warnings": [...]}``.
    """
    path = Path(design_path)
    out = Path(out_dir) if out_dir else path.parent
    design = load_design(path)
    plan, ctx = plan_regions(design, path.parent, out, thickness=thickness or None, strategy=strategy)
    if out.resolve() != path.parent.resolve():
        import os

        for entry in plan["regions"]:
            if entry.get("helper") and entry["helper"].get("file"):
                entry["helper"]["file"] = os.path.relpath(out / entry["helper"]["file"], path.parent)
    accuracy = None
    if verify_samples > 0 and any(e.get("helper") for e in plan["regions"]):
        plan["verification"] = emulate.sampled_test(plan, ctx, samples=verify_samples)
        accuracy = plan["verification"]["accuracy"]
    plan_path = out / "regions_plan.json"
    plan_path.write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8")
    if update_design:
        import os

        save_design(path, apply_plan_to_design(design, plan, os.path.relpath(plan_path, path.parent)))
    return {"plan": str(plan_path), "side_sets": {e["id"]: e["side_sets"] for e in plan["regions"]},
            "phase_table": plan["moris"]["gen_phase_table"], "accuracy": accuracy, "warnings": plan["warnings"]}


def side_sets_for_regions(plan_path: str) -> dict[str, Any]:
    """Side-set names per region from a saved plan, with the boundary condition type.

    Returns ``{region: {"kind", "bc", "side_sets", "value"?, "contact_set"?}}``.
    """
    plan = json.loads(Path(plan_path).read_text(encoding="utf-8"))
    keys = ("kind", "bc", "physics", "side_sets", "value", "double_side_set", "contact_set",
            "continuity_double_side_set", "mapping")
    return {e["id"]: {k: e[k] for k in keys if k in e} for e in plan["regions"]}


def _blender_code(call: str) -> str:
    tools_dir = str(Path(__file__).resolve().parents[2])
    return (
        "import bpy, json, sys\n"
        f"sys.path.insert(0, {tools_dir!r}) if {tools_dir!r} not in sys.path else None\n"
        "from moris_cad.regions import paint_bpy\n"
        f"result = {call}\n"
        "print(json.dumps(result))\n"
    )


def blender_export_code(object_name: str, design_path: str) -> str:
    """Python text that, run in Blender, writes an object's painted regions to a design."""
    return _blender_code(f"paint_bpy.export_regions(bpy.data.objects[{object_name!r}], {str(design_path)!r})")


def blender_apply_code(object_name: str, design_path: str) -> str:
    """Python text that, run in Blender, paints a design's regions onto an object."""
    return _blender_code(f"paint_bpy.apply_regions(bpy.data.objects[{object_name!r}], {str(design_path)!r})")


TOOLS = {
    "list_region_kinds": list_region_kinds,
    "check_regions": check_regions,
    "plan_region_helpers": plan_region_helpers,
    "side_sets_for_regions": side_sets_for_regions,
    "blender_export_regions_code": blender_export_code,
    "blender_apply_regions_code": blender_apply_code,
}
