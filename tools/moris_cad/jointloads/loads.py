"""Force and moment at each joint, by virtual work, and the balance of the whole part.

For a part in equilibrium and a weight ``w`` that is 1 on the faces one joint holds and 0 on every
other loaded face, the force of that joint on the part is the integral of ``stress . grad(w)`` over
the part.  The moment about a point uses ``r x (stress . grad(w))``.  No face has to be found in the
cut mesh.  This is the free-body cut of a hand calculation: the region is the piece that is cut
off, and the fade is the thickness of the cut.
"""

from dataclasses import dataclass, field

import numpy as np

from . import regions
from .field import Field, Totals


@dataclass
class JointLoad:
    name: str
    kind: str
    position: np.ndarray  # model units
    axis: np.ndarray | None
    force: np.ndarray  # of the joint on the part, model units
    moment: np.ndarray  # about ``position``
    mirror_of: str | None = None
    copies: int = 1  # halves of a joint on a symmetry plane that were added up
    notes: list[str] = field(default_factory=list)


def _reflect(vector: np.ndarray, normal: np.ndarray) -> np.ndarray:
    return vector - 2.0 * (vector @ normal) * normal


def site_weights(joints: list[dict], fld: Field) -> np.ndarray:
    """Weight of every joint at every site of the field, shape (joints, sites)."""
    return np.array([regions.weight(joint["region"], fld.sites, fld.dim) for joint in joints])


def region_problems(joints: list[dict], weights: np.ndarray, fld: Field, planes: list[dict] = ()) -> tuple[list[str], list[str]]:
    """Faults that make the forces wrong, and warnings that make them less exact."""
    errors, warnings = [], []
    used = fld.used_sites()
    cell = fld.cell_size
    size = float(np.ptp(fld.sites[used], axis=0).max())
    for i, joint in enumerate(joints):
        name = joint["name"]
        if not (used & (weights[i] >= 1.0)).any():
            errors.append(f"joint {name}: its region holds no node of the part")
        if not (used & (weights[i] > 0.0) & (weights[i] < 1.0)).any():
            errors.append(f"joint {name}: the part has no material where the region fades out")
        fade = regions.smallest_fade(joint["region"], fld.dim)
        if fade < (1.0 - 1e-9) * cell:
            warnings.append(f"joint {name}: a fade of {fade:g} is under one cell ({cell:g}), so the force is coarse")
        for j, other in enumerate(joints):
            if i != j and (used & (weights[i] > 1e-9) & (weights[j] >= 1.0)).any():
                errors.append(
                    f"joint {name}: its region reaches into the region of joint {other['name']}; "
                    "move a cut or use a shorter fade"
                )
        position = np.asarray(joint["position"], dtype=float)
        for plane in planes:
            point, normal = np.asarray(plane["point"], dtype=float), regions._unit(plane["normal"])
            on_plane = joint.get("on_symmetry_plane")
            if on_plane is None:
                on_plane = abs((position - point) @ normal) <= 1e-6 * size
            touches = used & (weights[i] > 1e-9) & (np.abs((fld.sites - point) @ normal) <= 1e-6 * size)
            if not on_plane and touches.any():
                message = (
                    f"joint {name}: its region touches a symmetry plane, so its force across that plane "
                    "includes what the plane carries"
                )
                if joint.get("allow_symmetry_contact"):
                    warnings.append(message + "; the joints file accepts this")
                else:
                    errors.append(
                        message + "; end the region before the plane, or set allow_symmetry_contact for this joint"
                    )
    return errors, warnings


def integrate(joints: list[dict], fld: Field, weights: np.ndarray) -> tuple[list[JointLoad], Totals]:
    """Force and moment of each joint on the modeled part, in model units, and the part's totals."""
    positions = np.array([joint["position"] for joint in joints], dtype=float)
    totals = fld.integrate(weights, positions)
    loads = []
    for joint, position, force, moment in zip(joints, positions, totals.forces, totals.moments):
        axis = regions._unit(joint["axis"]) if joint.get("axis") is not None else None
        loads.append(JointLoad(joint["name"], joint.get("kind", "other"), position, axis, force.copy(), moment.copy()))
    return loads, totals


def unfold(loads: list[JointLoad], joints: list[dict], planes: list[dict], size: float) -> list[JointLoad]:
    """Joint loads of the whole part, from those of the modeled piece and its symmetry planes.

    A joint that lies on a plane is one joint cut in two: its halves are added.  Any other joint
    gets a mirror image with its own name.
    """
    specs = {joint["name"]: joint for joint in joints}
    for plane in planes:
        point, normal = np.asarray(plane["point"], dtype=float), regions._unit(plane["normal"])
        suffix = plane.get("mirror_suffix", "_mirror")
        unfolded = []
        for load in loads:
            spec = specs[load.mirror_of or load.name]
            on_plane = spec.get("on_symmetry_plane")
            if on_plane is None:
                on_plane = abs((load.position - point) @ normal) <= 1e-6 * size
            if on_plane:
                # force: the mirror image has the opposite normal part.  moment: the opposite in-plane part.
                load.force = load.force + _reflect(load.force, normal)
                load.moment = 2.0 * (load.moment @ normal) * normal
                load.copies *= 2
                unfolded.append(load)
                continue
            image = JointLoad(
                load.name + suffix,
                load.kind,
                point + _reflect(load.position - point, normal),
                None if load.axis is None else _reflect(load.axis, normal),
                _reflect(load.force, normal),
                -_reflect(load.moment, normal),
                mirror_of=load.mirror_of or load.name,
                copies=load.copies,
            )
            unfolded += [load, image]
        loads = unfolded
    return loads


def balance(loads: list[JointLoad], tolerance: float) -> dict:
    """Sum of all joint forces and moments on the part, which is zero for a part in equilibrium.

    The force is compared with half the sum of the force sizes, which is the load passing through
    the part.  The moment is taken about the middle of the joints and compared the same way.  Where
    no moment passes through the part, it is compared with a millionth of the force times the
    distance across the joints, so that rounding does not count as a fault.  A part with no load
    passing through it is not balanced: there is nothing to hand on.
    """
    positions = np.array([load.position for load in loads])
    middle = positions.mean(axis=0)
    force = sum(load.force for load in loads)
    moments = [load.moment + np.cross(load.position - middle, load.force) for load in loads]
    moment = sum(moments)
    force_scale = 0.5 * sum(np.linalg.norm(load.force) for load in loads)
    span = float(np.linalg.norm(np.ptp(positions, axis=0)))
    moment_scale = max(0.5 * sum(np.linalg.norm(m) for m in moments), 1e-6 * force_scale * span)
    force_ratio = float(np.linalg.norm(force) / force_scale) if force_scale > 0.0 else 0.0
    moment_ratio = float(np.linalg.norm(moment) / moment_scale) if moment_scale > 0.0 else 0.0
    return {
        "force_residual": force,
        "force_scale": force_scale,
        "force_ratio": force_ratio,
        "moment_point": middle,
        "moment_residual": moment,
        "moment_scale": moment_scale,
        "moment_ratio": moment_ratio,
        "tolerance": tolerance,
        "loaded": bool(force_scale > 0.0),
        "balanced": bool(force_scale > 0.0 and force_ratio <= tolerance and moment_ratio <= tolerance),
    }
