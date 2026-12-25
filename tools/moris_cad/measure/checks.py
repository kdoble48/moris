"""Design rules that a design file carries under the optional key "checks".

    "checks": [
      {"id": "walls", "type": "min_thickness", "value": 0.1},
      {"id": "fit",   "type": "min_clearance", "value": 0.01, "solids": ["shaft", "housing"]},
      {"id": "light", "type": "max_mass", "value": 12.0},
      {"id": "print", "type": "fits_in_box", "size": [0.2, 0.2, 0.2]}
    ]

Lengths are in the units of the design and mass is in kg. "solid" limits a rule to one solid or
Boolean tree. A rule that cannot be evaluated has the status "error" and never counts as a pass.
"""

import numpy as np
from manifold3d import ManifoldError

from . import measure
from . import thickness as walls
from .design import DesignError
from .solids import bounds_of


def _number(rule, name="value"):
    value = rule.get(name)
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not value > 0:
        raise DesignError(f"the rule needs a positive {name!r}")
    return float(value)


def _outcome(passed, measured, limit, tolerance, message, annotations=(), **place):
    return {
        "status": "pass" if passed else "fail",
        "measured": measured,
        "limit": limit,
        "tolerance": tolerance,
        "message": message,
        **place,
        "annotations": list(annotations),
    }


def _slack(limit, tolerance):
    """Allowance for facets and rounding, so that a wall of exactly the limit passes."""
    return tolerance + 1e-9 * limit


def min_thickness(shapes, rule):
    limit, unit = _number(rule), shapes.design.unit
    node = rule.get("solid")
    result = measure.wall_thickness(
        shapes, node, rule.get("samples", walls.SAMPLES), rule.get("max_angle", walls.MAX_ANGLE)
    )
    smallest, tolerance = result["minimum"], result["tolerance"]
    if smallest is None:
        raise DesignError("found no two opposite faces to measure a thickness between")
    passed = smallest >= limit - _slack(limit, tolerance)
    places = [p for p in result["places"] if p["thickness"] < limit - _slack(limit, tolerance)]
    worst = result["places"][0]
    message = f"thinnest wall of {measure.describe(node)} is {smallest:.4g} {unit}, the limit is {limit:.4g} {unit}"
    return _outcome(
        passed,
        smallest,
        limit,
        tolerance,
        message,
        result["annotations"][: max(1, len(places))],
        location=(0.5 * (np.array(worst["from"]) + worst["to"])).tolist(),
        places=places,
    )


def min_clearance(shapes, rule):
    limit, unit = _number(rule), shapes.design.unit
    if "solids" in rule:
        if len(rule["solids"]) != 2:
            raise DesignError("'solids' needs exactly two entries")
        first, second = rule["solids"]
        found = measure.distance(shapes, first, second)
        value, start, end, tolerance = (found[key] for key in ("distance", "from", "to", "tolerance"))
        names = f"{measure.describe(first)} and {measure.describe(second)}"
        if found["interferes"]:
            shared = measure.interference(shapes, first, second)
            message = f"{names} overlap by {shared['volume']:.4g} {unit}^3"
            return _outcome(
                False, 0.0, limit, tolerance, message, shared["annotations"], location=shared["centroid"]
            )
    else:
        node = rule.get("solid")
        found = measure.piece_clearance(shapes, node)
        if found is None:
            # two parts that touch merge into one, so a single piece must not count as a pass
            raise DesignError(
                f"{measure.describe(node)} is one piece, so there is no gap to measure; name two 'solids'"
            )
        value, (start, end) = found
        tolerance = 2.0 * shapes.deviation(node)
        names = f"the pieces of {measure.describe(node)}"
    message = f"clearance between {names} is {value:.4g} {unit}, the limit is {limit:.4g} {unit}"
    return _outcome(
        value >= limit - _slack(limit, tolerance),
        value,
        limit,
        tolerance,
        message,
        [measure.dimension(start, end, unit)],
        location=(0.5 * (np.asarray(start) + np.asarray(end))).tolist(),
    )


def max_mass(shapes, rule):
    limit = _number(rule)
    result = measure.properties(shapes, rule.get("solid"))
    if result["mass"] is None:
        raise DesignError(
            "no density for " + ", ".join(result["missing_density"]) + "; add it in kg/m^3 under 'materials'"
        )
    mass = result["mass"]
    tolerance = mass * result["tolerance"]["volume"] / result["volume"]
    message = f"mass of {measure.describe(rule.get('solid'))} is {mass:.4g} kg, the limit is {limit:.4g} kg"
    return _outcome(
        mass <= limit + _slack(limit, tolerance),
        mass,
        limit,
        tolerance,
        message,
        [measure.note(result["center_of_mass"], f"{mass:.4g} kg")],
        location=result["center_of_mass"],
    )


def fits_in_box(shapes, rule):
    """Compare extents. With "origin" the box has a fixed place, with "any_order" its sides may be swapped."""
    unit = shapes.design.unit
    size = np.asarray(rule.get("size", []), dtype=float)
    if size.shape != (3,) or np.any(size <= 0.0):
        raise DesignError("the rule needs a 'size' of three positive lengths")
    if "origin" in rule and rule.get("any_order"):
        raise DesignError("a box with an 'origin' has a fixed place, so 'any_order' cannot be used")
    node = rule.get("solid")
    shape = measure.solid_shape(shapes, node)
    tolerance = shapes.deviation(node)
    low, high = bounds_of(shape)
    extent = high - low

    if "origin" in rule:
        origin = np.asarray(rule["origin"], dtype=float)
        excess = np.maximum(origin - low, high - origin - size)
    else:
        allowed = size.copy()
        if rule.get("any_order"):
            allowed[np.argsort(extent)] = np.sort(size)
        excess = extent - allowed

    axis = int(np.argmax(excess))
    passed = bool(excess[axis] <= _slack(size.max(), tolerance))
    size_text = " x ".join(f"{x:.4g}" for x in extent)
    message = f"{measure.describe(node)} measures {size_text} {unit}"
    message += ", inside the box" if passed else f" and sticks out by {excess[axis]:.4g} {unit} in {'XYZ'[axis]}"
    # the vertex that sticks out the most, or the far end of the side that is too long
    vertices = np.asarray(shape.to_mesh64().vert_properties)[:, :3]
    below = "origin" in rule and origin[axis] - low[axis] > high[axis] - origin[axis] - size[axis]
    location = vertices[np.argmin(vertices[:, axis]) if below else np.argmax(vertices[:, axis])]
    end = low + np.eye(3)[axis] * extent
    return _outcome(
        passed,
        extent.tolist(),
        size.tolist(),
        tolerance,
        message,
        [measure.dimension(low, end, unit, f"{'XYZ'[axis]} ")],
        location=location.tolist(),
    )


RULES = {
    "min_thickness": min_thickness,
    "min_clearance": min_clearance,
    "max_mass": max_mass,
    "fits_in_box": fits_in_box,
}


def run_checks(shapes, rules=None):
    """Evaluate rules, by default those of the design file."""
    rules = shapes.design.data.get("checks", []) if rules is None else shapes.design.resolve(rules)
    if not rules:
        raise DesignError("there are no rules: the design has no 'checks'")
    results = []
    for number, rule in enumerate(rules):
        name, kind = rule.get("id", f"check {number + 1}"), rule.get("type")
        try:
            if kind not in RULES:
                raise DesignError(f"unknown rule type {kind!r}, expected one of {', '.join(RULES)}")
            outcome = RULES[kind](shapes, rule)
        except (DesignError, ManifoldError, KeyError, TypeError, ValueError) as error:
            text = f"missing {error}" if isinstance(error, KeyError) else str(error)
            outcome = {"status": "error", "message": text, "annotations": []}
        results.append({"id": name, "type": kind, **outcome})
    found = {result["status"] for result in results}
    return {
        "design": shapes.design.data.get("name"),
        "units": shapes.design.unit,
        "status": "fail" if "fail" in found else "error" if "error" in found else "pass",
        "checks": results,
    }
