"""The job file: what an analysis needs and a STEP file does not say."""

from __future__ import annotations

import json
import math
from collections.abc import Mapping
from dataclasses import dataclass, field, fields
from pathlib import Path


class JobError(Exception):
    """The job cannot be run, with a message for the person who wrote it."""


@dataclass(frozen=True)
class Job:
    """One analysis of a part. Lengths, also those in the face filters, are in ``units``."""

    # Name of a material, from the library or from ``materials``.
    material: str
    # Regions as in a design file, with ``faces`` in place of the selector.
    regions: list[dict]
    units: str = "mm"
    # Edge of a grid cell. None takes a 30th of the longest side of the part.
    cell_size: float | None = None
    # Own materials in SI units, as in a design file.
    materials: dict[str, dict] = field(default_factory=dict)
    # Options of the case template, such as {"order": 1} for a quick look.
    options: dict[str, object] = field(default_factory=dict)
    # Options of the shape optimization, such as {"volume_fraction": 0.5, "max_iterations": 30}. None does not optimize.
    optimize: dict[str, object] | None = None


FACE_FILTERS = {"ids": "face_ids", "surface": "surface", "radius": "radius", "normal": "normal", "near": "near"}
_REGION_KEYS = {"id", "kind", "value", "faces", "body"}
KINDS = ("fixed", "force", "traction", "pressure")


def load_job(source: str | Path | Mapping) -> Job:
    """Read and check a job. Every fault is in the message, not only the first."""
    if isinstance(source, Mapping):
        data = dict(source)
    else:
        try:
            data = json.loads(Path(source).read_text(encoding="utf-8"))
        except OSError as error:
            raise JobError(f"cannot read the job {source}: {error.strerror}") from error
        except json.JSONDecodeError as error:
            raise JobError(f"the job {source} is not JSON: {error}") from error
        if not isinstance(data, dict):
            raise JobError(f"the job {source} must be a JSON object")
    problems = _problems(data)
    if problems:
        raise JobError("the job has faults:\n  " + "\n  ".join(problems))
    return Job(**data)


def _problems(data: dict) -> list[str]:
    known = {entry.name for entry in fields(Job)}
    problems = [f"unknown entry {name!r}; known: {', '.join(sorted(known))}" for name in sorted(set(data) - known)]
    problems += [f"{name!r} is missing" for name in ("material", "regions") if not data.get(name)]
    size = data.get("cell_size")
    if size is not None and (isinstance(size, bool) or not isinstance(size, (int, float)) or not 0 < size < math.inf):
        problems.append("cell_size must be a positive length")
    problems += [f"{name} must be an object" for name in ("materials", "options", "optimize")
                 if not isinstance(data.get(name) or {}, dict)]
    regions = data.get("regions") or []
    if not isinstance(regions, list) or not all(isinstance(region, dict) for region in regions):
        return [*problems, "regions must be a list of objects"]
    names = [region.get("id") for region in regions]
    if len(set(names)) != len(names):
        problems.append("every region needs its own id")
    for index, region in enumerate(regions):
        name = f"region {region.get('id') or index + 1!r}"
        if not region.get("id"):
            problems.append(f"{name}: id is missing")
        if region.get("kind") not in KINDS:
            problems.append(f"{name}: kind must be one of {', '.join(KINDS)}, not {region.get('kind')!r}")
        elif region["kind"] != "fixed" and region.get("value") is None:
            problems.append(f"{name}: a {region['kind']} needs a value")
        for key in sorted(set(region) - _REGION_KEYS):
            problems.append(f"{name}: unknown entry {key!r}; known: {', '.join(sorted(_REGION_KEYS))}")
        faces = region.get("faces")
        if not isinstance(faces, dict) or not faces:
            problems.append(f"{name}: faces must have at least one filter of {', '.join(FACE_FILTERS)}")
        else:
            problems += [f"{name}: unknown face filter {key!r}; known: {', '.join(FACE_FILTERS)}"
                         for key in sorted(set(faces) - set(FACE_FILTERS))]
    kinds = {region.get("kind") for region in regions}
    if regions and "fixed" not in kinds:
        problems.append("no region of kind fixed holds the part")
    return problems
