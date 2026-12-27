"""The one-command analysis for an agent. The pictures and files stay on disk; the result is the short report."""

from __future__ import annotations

from .pipeline import run_part


def run_step_part(step_path: str, job: dict, out_dir: str, processes: int = 1, overwrite: bool = False,
                  timeout: float | None = None) -> dict:
    """Analyse a STEP part in Moris: import, pick faces, mesh check, run, report.md and result.png in `out_dir`.

    `job` is the content of a job file: {"units": "mm", "material": "aluminum", "cell_size": 2.5, "regions": [
    {"id": "wall", "kind": "fixed", "faces": {"normal": [-1, 0, 0]}},
    {"id": "end", "kind": "force", "value": [0, 0, -1000], "faces": {"near": [80, 20, 5]}}]}.
    Face filters are ids, surface, radius, normal and near, in `units`; step_inspect lists the faces of a part.
    With "optimize": {"volume_fraction": 0.6} the part is also optimized for stiffness, made into a solid and analysed again; that
    takes many times longer and needs MORIS_COMPILER. If `optimized.unfinished` is not empty, it says why the shape must not be used.
    Material stays around round holes; "keep_holes" is the diameter of that ring in hole diameters, 3 by default.
    Read `warnings` in the result: they say where the mesh differs from the CAD part. `timeout` is in seconds.
    """
    return run_part(step_path, job, out_dir, processes=processes, overwrite=overwrite, timeout=timeout)


TOOLS = {"run_step_part": run_step_part}
