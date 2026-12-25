"""Check a plan against a real ``moris --meshgen`` run.

Writes a mesh-generation XML for the plan, runs the Moris executable and reads
the side sets back from the Exodus file: do the predicted names exist, how
much area do they have, and how far are their facets from the painted patch?

Needs ``netCDF4`` and a Moris executable; neither is imported or required by
the rest of this area.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path
from typing import Any

import numpy as np

from .geometry import point_triangle_distance
from .obj import read_obj
from .plan import load_design, plan_regions
from .selectors import select_faces

_TET_SIDES = np.array([[0, 1, 3], [1, 2, 3], [0, 3, 2], [0, 2, 1]])
_HEX_SIDES = np.array([[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [0, 4, 7, 3], [0, 3, 2, 1], [4, 5, 6, 7]])


def meshgen_xml(design: dict[str, Any], plan: dict[str, Any]) -> str:
    """Complete ``moris --meshgen`` input for a plan: linear elements, no refinement."""
    dom = design["domain"]
    join = lambda x: ",".join(repr(float(t)) if isinstance(t, float) else str(t) for t in x)  # noqa: E731
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<MeshGenerationParameterList>
{plan["moris"]["meshgen_geometries_xml"]}
    <BackgroundMeshes>
        <BaseGrid>
            <Size>{join(dom["elements"])}</Size>
            <Dimensions>{join(dom["size"])}</Dimensions>
            <Origin>{join(dom["origin"])}</Origin>
        </BaseGrid>
        <MeshGrids>
            <MeshGrid ind="0">
                <InitialRefinements>{int(dom.get("initial_refinement", 0))}</InitialRefinements>
                <InterfaceRefinements>{int(dom.get("interface_refinement", 0))}</InterfaceRefinements>
            </MeshGrid>
        </MeshGrids>
        <BsplineMeshes>
            <BsplineMesh ind="0">
                <MeshGridIndex>0</MeshGridIndex>
                <PolynomialOrder>1</PolynomialOrder>
            </BsplineMesh>
        </BsplineMeshes>
    </BackgroundMeshes>
    <ForegroundMesh>
        <DecompositionGrid>0</DecompositionGrid>
        <FgPolynomialOrder>1</FgPolynomialOrder>
        <TriangulateAllFgElems>false</TriangulateAllFgElems>
        <OutputExtractionOperators>false</OutputExtractionOperators>
    </ForegroundMesh>
</MeshGenerationParameterList>
"""


def read_side_sets(exodus_path: str | Path) -> dict[str, np.ndarray]:
    """Side sets of an Exodus file as triangles: ``{name: array (k,3,3)}``.

    Handles the TET4 and HEX8 blocks that XTK writes; a quadrilateral side is
    returned as two triangles.
    """
    import netCDF4

    with netCDF4.Dataset(str(exodus_path)) as ds:
        ds.set_auto_mask(False)
        text = lambda a: b"".join(a).decode(errors="ignore").strip("\x00 ")  # noqa: E731
        xyz = np.stack([ds[f"coord{c}"][:] for c in "xyz"], axis=1)
        blocks, start = [], 0
        for b in range(1, ds.dimensions["num_el_blk"].size + 1):
            conn = ds[f"connect{b}"]
            nodes = np.asarray(conn[:]) - 1
            blocks.append((start, start + len(nodes), nodes, str(conn.elem_type).upper()))
            start += len(nodes)
        out: dict[str, np.ndarray] = {}
        for s in range(1, ds.dimensions["num_side_sets"].size + 1):
            name = text(ds["ss_names"][s - 1])
            tris = [np.zeros((0, 3, 3))]
            if f"elem_ss{s}" in ds.variables:
                elem = np.asarray(ds[f"elem_ss{s}"][:]) - 1
                side = np.asarray(ds[f"side_ss{s}"][:]) - 1
                for lo, hi, nodes, kind in blocks:
                    pick = (elem >= lo) & (elem < hi)
                    if not pick.any():
                        continue
                    table = _TET_SIDES if kind.startswith("TET") else _HEX_SIDES
                    corners = xyz[np.take_along_axis(nodes[elem[pick] - lo], table[side[pick]], axis=1)]
                    if corners.shape[1] == 4:
                        corners = np.concatenate([corners[:, [0, 1, 2]], corners[:, [0, 2, 3]]])
                    tris.append(corners)
            out[name] = np.concatenate(tris)
    return out


def _areas(tris: np.ndarray) -> np.ndarray:
    return 0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1)


def compare(design: dict[str, Any], plan: dict[str, Any], base_dir: str | Path,
            side_sets: dict[str, np.ndarray]) -> dict[str, Any]:
    """Predicted side sets against the ones Moris wrote.

    Per region: whether each predicted set exists and is not empty, its area
    relative to the painted area, and the largest distance of a facet center
    from the painted patch. ``unexpected`` lists interface sets that touch a
    region phase but were not predicted (for example a region phase meeting a
    phase other than its solid and void).
    """
    base_dir = Path(base_dir)
    solids = {s["id"]: s for s in design["solids"]}
    regions = {r["id"]: r for r in design["regions"]}
    report: dict[str, Any] = {"regions": {}, "names_found": True}
    meshes: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for entry in plan["regions"]:
        sid = entry["solid"]
        if sid not in meshes:
            meshes[sid] = read_obj(base_dir / solids[sid]["file"])
        v, f = meshes[sid]
        patch = v[f[select_faces(v, f, regions[entry["id"]]["selector"])]]
        found = {name: side_sets.get(name, np.zeros((0, 3, 3))) for name in entry["side_sets"]}
        tris = np.concatenate(list(found.values()))
        missing = [n for n, t in found.items() if len(t) == 0]
        # a domain set has a cut and an uncut half; one of them may be empty
        ok = len(tris) > 0 if entry["mapping"].startswith("domain") else not missing
        report["names_found"] &= ok
        item: dict[str, Any] = {"side_sets": entry["side_sets"], "found": ok, "empty": missing,
                                "facets": int(len(tris)), "painted_area": entry["area"]}
        if len(tris):
            area = _areas(tris)
            dist, _ = point_triangle_distance(tris.mean(axis=1), patch)
            item.update(area=float(area.sum()), area_ratio=float(area.sum() / entry["area"]),
                        max_distance_to_patch=float(dist.max()))
        report["regions"][entry["id"]] = item
    void = plan["void_phase"]
    allowed = set()
    for entry in plan["regions"]:
        if "region_phase" in entry:
            s, r = entry["solid_phase"], entry["region_phase"]
            other = void if entry["mapping"] == "interface_helper" else s
            allowed |= {(s, r), (r, s), (r, other), (other, r), (r, void), (void, r)}
    region_phases = {e["region_phase"] for e in plan["regions"] if "region_phase" in e}
    unexpected = []
    for name, tris in side_sets.items():
        if name.startswith("iside_b0_") and len(tris):
            a, b = (int(x) for x in name[len("iside_b0_"):].split("_b1_"))
            if (a in region_phases or b in region_phases) and (a, b) not in allowed:
                unexpected.append({"name": name, "area": float(_areas(tris).sum())})
    report["unexpected"] = unexpected
    return report


def run_check(design_path: str, moris: str, workdir: str, timeout: int = 900) -> dict[str, Any]:
    """Plan a design, mesh it with Moris and compare the side sets.

    ``moris`` is the executable. Everything is written into ``workdir``,
    including copies of the solids, ``case.xml``, ``moris.log`` and
    ``moris_check.json``. Returns the report of ``compare`` plus ``exit_code``.
    """
    src = Path(design_path)
    work = Path(workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    design = load_design(src)
    for solid in design.get("solids", []):
        if solid.get("kind") == "mesh" and "helper_for" not in solid:
            target = work / Path(solid["file"]).name
            target.write_bytes((src.parent / solid["file"]).read_bytes())
            solid["file"] = target.name
    plan, _ = plan_regions(design, work, work)
    (work / "case.xml").write_text(meshgen_xml(design, plan), encoding="utf-8")
    (work / "regions_plan.json").write_text(json.dumps(plan, indent=2), encoding="utf-8")
    env = dict(os.environ, PWD=str(work), OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    with open(work / "moris.log", "w", encoding="utf-8") as log:
        done = subprocess.run([moris, "--meshgen", "case.xml"], cwd=work, env=env, stdout=log,
                              stderr=subprocess.STDOUT, timeout=timeout, check=False)
    mesh = work / "foreground_mesh.exo"
    if done.returncode != 0 or not mesh.exists():
        return {"exit_code": done.returncode, "names_found": False, "error": "moris did not write foreground_mesh.exo"}
    report = compare(design, plan, work, read_side_sets(mesh))
    report.update(exit_code=done.returncode, warnings=plan["warnings"])
    (work / "moris_check.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report
