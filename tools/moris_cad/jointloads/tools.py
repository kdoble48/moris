"""Functions that an agent can call. Each one takes file paths and plain values, and returns JSON data."""

import json
from pathlib import Path

from . import document


def export_joint_loads(
    joints_path: str,
    result_path: str,
    output_path: str | None = None,
    iteration: int | None = None,
    run_json: str | None = None,
    moris_input: str | None = None,
    moris_log: str | None = None,
    moris_version: str | None = None,
    run_seconds: float | None = None,
    tolerance: float | None = None,
) -> dict:
    """Read the force and moment at each joint of a part from a Moris result.

    `joints_path` is a joints file (schema moris-joints/1): units, material, symmetry planes, and for
    each joint its position and the region that a free-body drawing would cut off around it.
    `result_path` is the Exodus result. Returns the joint loads document (schema moris-joint-loads/1,
    SI units) and writes it to `output_path` if given. Its `status` is "ok" only if every check
    passed: regions, balance of forces and moments, loads meant to act, and the run status when
    `run_json` is given. `moris_log`, `moris_input`, `moris_version` and `run_seconds` fill the
    fingerprint. `tolerance` replaces the balance limit of the joints file (default 0.001).
    """
    loads = document.export(
        joints_path,
        result_path,
        iteration=iteration,
        run_json=run_json,
        moris_input=moris_input,
        moris_log=moris_log,
        moris_version=moris_version,
        run_seconds=run_seconds,
        tolerance=tolerance,
    )
    if output_path:
        Path(output_path).write_text(json.dumps(loads, indent=1) + "\n")
    return loads


def check_joint_loads(loads_path: str) -> dict:
    """Check a joint loads file without the result it came from.

    Passes only if the file matches its schema, its status is "ok" and agrees with its own checks,
    and the listed joint forces and moments balance within the file's limit. Returns `passed`, the
    `problems` found, and the balance worked out again.
    """
    return document.check(json.loads(Path(loads_path).read_text()))


def joint_loads_table(loads: dict | str) -> str:
    """The joint loads as a text table. `loads` is a joint loads document or the path of one."""
    if isinstance(loads, str):
        loads = json.loads(Path(loads).read_text())
    return document.table(loads)


TOOLS = {
    "export_joint_loads": export_joint_loads,
    "check_joint_loads": check_joint_loads,
    "joint_loads_table": joint_loads_table,
}
