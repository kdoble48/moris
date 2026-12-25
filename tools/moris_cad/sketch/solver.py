"""Solve a sketch and explain the result in plain words.

The numbers come from SciPy least squares. The explanations come from the matrix
of derivatives at the solution: missing rank means something can still move,
dependent rows mean a constraint repeats what others already say, and equations
that stay away from zero mean a conflict.
"""

import copy
import math
from dataclasses import asdict, dataclass, field

import numpy as np
from scipy.optimize import least_squares

from .equations import Equations
from .errors import ConflictError, SketchError
from .model import VALUED, Sketch

SOLVED = 1e-9  # Largest equation error of a solved sketch, relative to its size.
RANK = 1e-6  # Below this, a direction counts as free or a row as dependent.
EXACT = 12  # Conflicts up to this size are reduced until nothing can be left out.
LISTED = 6  # Loose items named before the message says "and N more".


@dataclass
class Report:
    """`status` is 'fully constrained', 'under-constrained' or 'over-constrained'.

    An over-constrained sketch still solves: its extra constraints agree with the
    rest. If they disagreed, `solve` would have raised `ConflictError`.
    """

    status: str
    degrees_of_freedom: int
    free: list[str] = field(default_factory=list)
    redundant: dict[str, list[str]] = field(default_factory=dict)
    messages: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Solution:
    """`sketch` is a copy of the input with solved coordinates."""

    sketch: Sketch
    report: Report


def solve(sketch: Sketch, parameters: dict[str, float] | None = None) -> Solution:
    """Solve `sketch`, optionally with changed dimensions, without modifying it."""
    sketch = copy.deepcopy(sketch)
    if parameters:
        sketch.set_parameters(parameters)
    system = Equations(sketch)
    rows = list(range(len(system.equations)))
    x, solved, folded = _search(system, rows)
    if not solved:
        _raise_conflict(system)

    report = _diagnose(system, x)
    for name in folded:
        first, second = sketch.constraints[name].of
        report.messages.append(
            f"The joint between '{first}' and '{second}' folds back on itself. "
            "A radius is probably too large for the lines next to it."
        )
    raw = system.unpack(x)
    for name in sketch.points:
        i = system.index[name]
        sketch.points[name] = (float(raw[i]), float(raw[i + 1]))
    for entity in sketch.entities.values():
        if entity.kind == "circle":
            entity.radius = float(raw[system.index[entity.id]])
    return Solution(sketch, report)


# ---- finding a solution ----


def _attempt(system: Equations, rows: list[int], x: np.ndarray) -> tuple[np.ndarray, bool]:
    if not rows:
        return x.copy(), True
    result = least_squares(
        system.residual,
        x,
        jac=system.jacobian,
        args=(rows,),
        method="trf",
        xtol=1e-14,
        ftol=1e-8,  # Stops hopeless searches early; Newton steps finish good ones.
        gtol=1e-14,
        max_nfev=100,
    )
    x, error = result.x, np.abs(result.fun).max()
    for _ in range(5):  # Newton steps remove what least squares leaves behind.
        if error < 1e-14 or error > 1e-3:
            break
        step = np.linalg.lstsq(
            system.jacobian(x, rows), -system.residual(x, rows), rcond=1e-9
        )[0]
        trial = np.abs(system.residual(x + step, rows)).max()
        if trial >= error:
            break
        x, error = x + step, trial
    return x, bool(error < SOLVED and not system.collapsed(x) and not system.ran_away(x))


def _folded(system: Equations, rows: list[int], x: np.ndarray) -> list[str]:
    owners = {system.equations[row].owner for row in rows}
    return [
        name
        for name in system.contacts
        if name in owners
        and system.contact_side(system.start, name) * system.contact_side(x, name) < 0
    ]


def _measure(system: Equations, x: np.ndarray, name: str) -> float:
    """What a dimension currently measures, in the units the user typed it in."""
    row = next(i for i, e in enumerate(system.equations) if e.owner == name)
    kept, system.values[name] = system.values[name], 0.0
    value = float(system.residual(x, [row])[0])
    system.values[name] = kept
    kind = system.sketch.constraints[name].kind
    if kind == "angle":
        return math.degrees(value)
    return value * system.scale * (2 if kind == "diameter" else 1)


def _feasible(system: Equations, rows: list[int]) -> tuple[np.ndarray, bool]:
    """A quicker `_search`, for the many trial solves needed to explain a conflict."""
    random = np.random.default_rng(2)
    for size in (0, 0.1, 0.3):
        x, solved = _attempt(
            system, rows, system.start + size * random.uniform(-1, 1, len(system.start))
        )
        if solved:
            break
    return x, solved


def _search(system: Equations, rows: list[int]) -> tuple[np.ndarray, bool, list[str]]:
    """Try the drawing, then small steps toward the dimensions, then nearby starts."""
    x, solved = _attempt(system, rows, system.start)
    folded = _folded(system, rows, x) if solved else []
    if solved and not folded:
        return x, True, []
    fallback = (x, solved, folded)

    # Moving dimensions gradually keeps the shape the user drew. The first step
    # settles the geometric constraints at the drawn size.
    targets = dict(system.values)
    drawn = {name: _measure(system, system.start, name) for name in targets}
    current = system.start
    for fraction in np.linspace(0, 1, 9):
        for name, target in targets.items():
            system.values[name] = drawn[name] + fraction * (target - drawn[name])
        current, ok = _attempt(system, rows, current)
    system.values = targets
    if ok:
        folded = _folded(system, rows, current)
        if not folded:
            return current, True, []
        if not fallback[1]:
            fallback = (current, True, folded)

    random = np.random.default_rng(0)
    for size in (0.01, 0.1, 0.3):
        x, solved = _attempt(
            system, rows, system.start + size * random.uniform(-1, 1, len(system.start))
        )
        if solved:
            folded = _folded(system, rows, x)
            if not folded:
                return x, True, []
            if not fallback[1]:
                fallback = (x, True, folded)
    return fallback


# ---- conflicts ----


def _raise_conflict(system: Equations) -> None:
    """Find a small set of constraints that cannot hold together, and name it.

    The constraint that gets the blame is the first one, in the order they were
    added, that the ones before it rule out.
    """
    sketch = system.sketch
    owned: dict[str, list[int]] = {}
    geometry = []
    for row, equation in enumerate(system.equations):
        if equation.owner is None:
            geometry.append(row)
        else:
            owned.setdefault(equation.owner, []).append(row)

    def rows_of(names: list[str]) -> list[int]:
        return geometry + [row for name in names for row in owned[name]]

    def solves(names: list[str]) -> bool:
        return _feasible(system, rows_of(names))[1]

    # Adding constraints never makes a sketch solvable again, so bisect.
    order = list(owned)
    good, bad = 0, len(order)
    while bad - good > 1:
        middle = (good + bad) // 2
        if solves(order[:middle]):
            good = middle
        else:
            bad = middle
    names = order[:bad]
    before, solved = _feasible(system, rows_of(names[:-1]))
    causes = (
        _causes(system, before, rows_of(names[:-1]), owned[names[-1]]) if solved else None
    )
    if causes is not None:
        # The culprit is fixed by a few others, which its derivatives reveal. Lines
        # that would escape by bending are found by letting them, one at a time.
        chosen = {names[-1], *causes}
        while len(chosen) < len(names):
            fewer = [name for name in names if name in chosen]
            escaped, solved = _feasible(system, rows_of(fewer))
            if not solved:
                names = fewer
                break
            broken = {
                name: np.abs(system.residual(escaped, owned[name])).max()
                for name in names
                if name not in chosen
            }
            chosen.add(max(broken, key=broken.get))
    if len(names) <= EXACT:
        for name in names[:-1]:
            rest = [other for other in names if other != name]
            if not solves(rest):
                names = rest

    if not names:
        raise SketchError("The sketch could not be solved from this drawing.")
    if len(names) == 1:
        raise ConflictError(
            f"{sketch.describe(names[0])} cannot hold for the geometry it is attached to.", names
        )
    last = names[-1]
    # Dimensions come first, because they are what people usually change.
    others = sorted(names[:-1], key=lambda name: sketch.constraints[name].kind not in VALUED)
    listed = ", ".join(sketch.describe(name) for name in others[:LISTED])
    if len(others) > LISTED:
        listed += f", and {len(others) - LISTED} more"
    text = f"{sketch.describe(last)} conflicts with {listed}."
    if sketch.constraints[last].kind in VALUED:
        # Quote a number only if the rest of the sketch really pins it down.
        rest, solved = _feasible(system, rows_of([name for name in owned if name != last]))
        row = owned[last][0]
        if solved and _follows(system, rest, row):
            unit = "degrees" if sketch.constraints[last].kind == "angle" else sketch.units
            measured = _measure(system, rest, last)
            text += (
                f" The rest of the sketch already makes it {measured:.6g} {unit},"
                f" not {system.values[last]:g} {unit}."
            )
    text += " Change or remove one of these constraints."
    raise ConflictError(text, names)


def _causes(
    system: Equations, x: np.ndarray, rows: list[int], targets: list[int]
) -> set[str] | None:
    """Constraints that leave `targets` no freedom at `x`, or None if they have some."""
    matrix = system.jacobian(x, rows)
    basis: list[int] = []
    for i, vector in enumerate(matrix):
        if _remainder(matrix[basis], vector)[1] > RANK:
            basis.append(i)
    found: set[str] = set()
    for vector in system.jacobian(x, targets):
        weights, left = _remainder(matrix[basis], vector)
        if left > RANK:
            continue
        owners = {system.equations[rows[i]].owner for i, w in zip(basis, weights) if abs(w) > RANK}
        found |= {owner for owner in owners if owner is not None}
    return found or None


def _remainder(basis: np.ndarray, vector: np.ndarray) -> tuple[np.ndarray, float]:
    """Weights that best rebuild `vector` from `basis`, and what they miss."""
    weights = np.linalg.lstsq(basis.T, vector, rcond=None)[0]
    return weights, float(np.linalg.norm(vector - basis.T @ weights))


def _follows(system: Equations, x: np.ndarray, row: int) -> bool:
    """Whether the other equations leave no freedom to change this one."""
    others = [i for i in range(len(system.equations)) if i != row]
    free = _null_space(system.jacobian(x, others))
    return bool(np.linalg.norm(system.jacobian(x, [row]) @ free) < RANK)


# ---- explaining a solution ----


def _null_space(matrix: np.ndarray) -> np.ndarray:
    _, sizes, rows = np.linalg.svd(matrix, full_matrices=True)
    return rows[int((sizes > RANK).sum()) :].T


def _diagnose(system: Equations, x: np.ndarray) -> Report:
    rows = list(range(len(system.equations)))
    matrix = system.jacobian(x, rows)
    basis, redundant, special = _dependent_rows(system, x, matrix)
    # A special position looks loose to first order but does not really move.
    freedom = max(len(x) - len(basis) - len(special), 0)

    messages, free = [], []
    if freedom:
        free = _loose_parts(system, x, matrix)
        messages.append(
            f"The sketch is under-constrained: {freedom} "
            f"{'dimension or constraint is' if freedom == 1 else 'dimensions or constraints are'}"
            " missing. " + " ".join(free)
        )
    for name, causes in redundant.items():
        reason = (
            "already follows from " + ", ".join(f"'{cause}'" for cause in causes)
            if causes
            else "already follows from the geometry"
        )
        messages.append(
            f"The sketch is over-constrained: {system.sketch.describe(name)} {reason}. "
            "It agrees with them now, but remove one so that dimensions can change."
        )
    for name in special:
        messages.append(
            f"{system.sketch.describe(name)} only just holds in this position. "
            "A small change to a dimension may make it impossible."
        )
    if redundant:
        status = "over-constrained"
    elif freedom:
        status = "under-constrained"
    else:
        status = "fully constrained"
        messages.insert(0, "The sketch is fully constrained.")
    return Report(status, freedom, free, redundant, messages)


def _dependent_rows(system: Equations, x: np.ndarray, matrix: np.ndarray):
    """Split equations into independent, truly redundant, and special-position ones."""
    basis: list[int] = []
    redundant: dict[str, list[str]] = {}
    special: list[str] = []
    for row, equation in enumerate(system.equations):
        vector = matrix[row]
        weights, left = _remainder(matrix[basis], vector)
        if left > RANK:
            basis.append(row)
            continue
        name = equation.owner
        if name is None:
            continue
        if _is_implied(system, x, row):
            causes = [
                system.equations[other].owner
                for other, weight in zip(basis, weights)
                if abs(weight) > RANK
            ]
            merged = redundant.get(name, []) + [c for c in causes if c and c != name]
            redundant[name] = list(dict.fromkeys(merged))
        elif name not in special:
            special.append(name)
    return basis, redundant, special


def _is_implied(system: Equations, x: np.ndarray, row: int) -> bool:
    """Whether an equation still holds after dropping it and nudging the sketch."""
    others = [other for other in range(len(system.equations)) if other != row]
    random = np.random.default_rng(1)
    for _ in range(3):
        moved, solved = _attempt(system, others, x + 0.01 * random.uniform(-1, 1, len(x)))
        if solved and abs(system.residual(moved, [row])[0]) > 1e-7:
            return False
    return True


def _loose_parts(system: Equations, x: np.ndarray, matrix: np.ndarray) -> list[str]:
    names = list(system.sketch.points)
    free = _null_space(matrix)
    count = 2 * len(names)
    points = x[:count].reshape(-1, 2)

    # The three ways the whole drawing can move: two slides and a turn.
    rigid = np.zeros((len(x), 3))
    rigid[0:count:2, 0] = 1
    rigid[1:count:2, 1] = 1
    rigid[0:count:2, 2] = -points[:, 1]
    rigid[1:count:2, 2] = points[:, 0]
    if len(names) == 1:
        rigid = rigid[:, :2]

    def shared(modes: np.ndarray) -> np.ndarray:
        """Combinations of `modes` that no constraint resists."""
        return modes @ _null_space(matrix @ modes)

    sentences = []
    whole = shared(rigid)
    slides = shared(rigid[:, :2]).shape[1]
    turns = whole.shape[1] - slides
    if slides and turns:
        sentences.append(
            "The whole sketch can still slide and turn: fix a point, and make a line "
            "horizontal or vertical."
        )
    elif slides:
        sentences.append("The whole sketch can still slide: fix a point.")
    elif turns:
        sentences.append(
            "The whole sketch can still turn: make a line horizontal or vertical, or set an angle."
        )

    if whole.shape[1]:
        # Hold one point and one direction still, so only changes of shape remain.
        far = int(np.argmax(np.linalg.norm(points - points[0], axis=1)))
        hold = np.zeros((3, len(x)))
        hold[0, 0] = hold[1, 1] = 1
        hold[2, 2 * far] = -(points[far] - points[0])[1]
        hold[2, 2 * far + 1] = (points[far] - points[0])[0]
        free = free - whole @ np.linalg.lstsq(hold @ whole, hold @ free, rcond=None)[0]

    parts = []
    for i, name in enumerate(names):
        moves = np.linalg.norm(free[2 * i : 2 * i + 2], axis=1) > 1e-5
        if moves.all():
            parts.append(f"point '{name}' can still move")
        elif moves[0]:
            parts.append(f"point '{name}' can still move left and right")
        elif moves[1]:
            parts.append(f"point '{name}' can still move up and down")
    for entity in system.sketch.entities.values():
        if entity.kind == "circle":
            if np.linalg.norm(free[system.index[entity.id]]) > 1e-5:
                parts.append(f"the radius of '{entity.id}' can still change")
    if parts:
        extra = f", and {len(parts) - LISTED} more" if len(parts) > LISTED else ""
        text = "; ".join(parts[:LISTED]) + extra + "."
        sentences.append(text[0].upper() + text[1:])
    return sentences
