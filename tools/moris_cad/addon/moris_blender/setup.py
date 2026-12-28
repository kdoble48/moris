"""What the nodes say about a part, checked and written as a Moris design file. Needs numpy only, not Blender."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field, fields
from pathlib import Path

import numpy as np

FORCE, PRESSURE = 1, 2
# The same grid as moris_cad.step and as the node Preview draws. The uneven margin keeps grid planes off flat faces.
MARGIN_CELLS, EXTRA_CELLS = 2.37, 5
MAX_CELLS = 2_000_000


class SetupError(Exception):
    """The nodes do not describe an analysis. The message lists every fault, one per line."""


def _write_obj(path: Path, vertices: np.ndarray, faces: np.ndarray) -> None:
    with open(path, "w", newline="\n", encoding="utf-8") as file:
        # Moris counts the spaces of a line, so nothing may follow the numbers.
        file.writelines(f"v {' '.join(format(value, '.9g') for value in vertex)}\n" for vertex in vertices.tolist())
        file.writelines(f"f {' '.join(map(str, face))}\n" for face in (faces + 1).tolist())


@dataclass
class Setup:
    """One part. Lengths are in mm along the part's own axes. The arrays have one entry per triangle."""

    name: str
    vertices: np.ndarray  # (n, 3)
    triangles: np.ndarray  # (m, 3)
    support: np.ndarray  # held directions: 1 for x, 2 for y, 4 for z, added up
    load: np.ndarray  # number of the load, 0 for none
    load_kind: np.ndarray
    load_value: np.ndarray  # (m, 3), in N or MPa
    material: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))  # GPa, -, kg/m³
    cell_size: np.ndarray = field(default_factory=lambda: np.zeros(0))
    order: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    flat: np.ndarray = field(default_factory=lambda: np.zeros(0, int))  # 1 for a plate that is solved in 2D
    # What the nodes counted, to find out if one of them has no faces. Empty or 0 if other nodes wrote the attributes.
    support_number: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    support_count: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    load_count: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    overlap: np.ndarray = field(default_factory=lambda: np.zeros(0, int))

    @property
    def cell(self) -> float:
        """Edge of a grid cell. Without the node Grid, a 30th of the longest side of the part."""
        given = float(self.cell_size.max(initial=0.0))
        return given or float(np.ptp(self.vertices, axis=0).max()) / 30.0

    @property
    def dimension(self) -> int:
        return 2 if self.flat.any() else 3

    @property
    def thickness(self) -> float:
        """Size along z, which is the thickness of a plate that is solved in 2D."""
        return float(np.ptp(self.vertices[:, 2]))

    @property
    def elements(self) -> list[int]:
        """Cells of the grid along each axis."""
        return [math.ceil(side / self.cell - 1e-4) + EXTRA_CELLS for side in np.ptp(self.vertices[:, :self.dimension], axis=0)]

    def loads(self) -> list[int]:
        return [int(number) for number in np.unique(self.load) if number > 0]

    def holds(self) -> list[int]:
        return [int(mask) for mask in np.unique(self.support) if mask > 0]

    @property
    def all_held(self) -> int:
        """The mask of a face that is held in every direction. In 2D, nothing moves along z."""
        return 2**self.dimension - 1

    def supports(self) -> int:
        """How many supports have faces. Without the numbers of our nodes, each set of held directions counts as one."""
        numbers = self.support_number[self.support_number > 0]
        return len(np.unique(numbers)) or len(self.holds())

    def load_region(self, number: int) -> dict:
        """One load as the design file has it."""
        first = int(np.flatnonzero(self.load == number)[0])
        value, total = self.load_value[first].astype(float), self.load_kind[first] == FORCE
        return {"id": f"load_{number}", "kind": "force" if total else "pressure", "solid": "part",
                "value": value.tolist() if total else float(value[0])}

    def area(self, chosen: np.ndarray) -> float:
        """Area of some triangles in mm²."""
        a, b, c = np.moveaxis(self.vertices[self.triangles[chosen]], 1, 0)
        return float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)

    def _on_flat_face(self, top: bool) -> np.ndarray:
        """Which triangles are on the upper or the lower flat face of a plate."""
        z = self.vertices[:, 2]
        near = np.abs(z - (z.max() if top else z.min())) < 1e-4 * self.thickness
        return near[self.triangles].all(axis=1)

    def outline(self) -> tuple[np.ndarray, np.ndarray]:
        """The edge of a plate as lines, with the material on the left of each: vertices as (n, 2), and the triangle of the side
        wall that stands on each line. It takes a closed surface."""
        top = self._on_flat_face(top=True)
        starts, ends = self.triangles.astype(np.int64), np.roll(self.triangles, -1, axis=1).astype(np.int64)
        size = len(self.vertices)
        there, back = starts * size + ends, ends * size + starts
        walls, side = np.nonzero(np.isin(back, there[top]) & ~top[:, None])  # seen from there, the line goes the other way
        return np.column_stack([ends[walls, side], starts[walls, side]]), walls

    def plate_problems(self) -> list[str]:
        """Why a closed part cannot be solved in 2D."""
        top, bottom = self._on_flat_face(top=True), self._on_flat_face(top=False)
        wall = ~(top | bottom)
        a, b, c = np.moveaxis(self.vertices[self.triangles[wall]], 1, 0)
        normal = np.cross(b - a, c - a)
        if not top.any() or not bottom.any() or (np.abs(normal[:, 2]) > 1e-3 * np.linalg.norm(normal, axis=1).max(initial=0.0)).any():
            return ["This is not a flat plate in its own XY plane, so it cannot be solved in 2D. Turn off Solve in 2D on the block Grid."]
        found = []
        lines, walls = self.outline()
        length = np.linalg.norm(np.diff(self.vertices[lines], axis=1)[:, 0], axis=1)
        for name, numbers in (("The supports", self.support), ("The loads", self.load)):
            if numbers[~wall].any():
                found.append(f"{name} are on the flat faces too. In 2D, pick only the edge of the plate, such as the wall of a hole.")
            elif any(abs(self.area(numbers == n) / self.thickness - length[numbers[walls] == n].sum()) > 1e-3 * length.sum()
                     for n in np.unique(numbers[numbers > 0])):
                found.append(f"{name} cover only a part of the thickness. In 2D, they go all the way through.")
        for number in self.loads():
            on = self.load == number
            if self.load_kind[on][0] == FORCE and np.abs(self.load_value[on][:, 2]).max() > 0:
                found.append(f"Load {number} pushes along Z, out of the plate. In 2D, loads are along X and Y.")
        return found

    def open_edges(self) -> int:
        """How many edges are not between two faces that agree on what is outside."""
        first, second = self.triangles.astype(np.int64), np.roll(self.triangles, -1, axis=1).astype(np.int64)
        size = len(self.vertices)
        there, count = np.unique((first * size + second).ravel(), return_counts=True)
        back = (second * size + first).ravel()
        return int((count > 1).sum() + (~np.isin(back, there)).sum())

    def fingerprint(self) -> str:
        """The same for the same setup, to tell whether a result still belongs to the part."""
        arrays = [getattr(self, entry.name) for entry in fields(self) if entry.name != "name"]
        return hashlib.sha256(b"".join(np.ascontiguousarray(array).tobytes() for array in arrays)).hexdigest()[:16]

    def problems(self) -> list[str]:
        """Everything that keeps this from being an analysis."""
        if not len(self.triangles):
            return ["The part has no faces."]
        if self.dimension == 2 and not self.thickness > 0:
            return ["The plate has no thickness. Add the modifier Solidify above the nodes."]
        found = []
        if self.open_edges():
            found.append(f"The surface is not closed at {self.open_edges():,} edges. Fill its holes, and merge double points by distance.")
        for name, numbers, count in (("Support", self.support_number, self.support_count), ("Load", self.load, self.load_count)):
            for number in sorted(set(range(1, int(count.max(initial=0)) + 1)) - set(numbers.tolist())):
                found.append(f"{name} {number}, in the order of the nodes, has no faces. Its Selection picks none, or a later node took them.")
        if self.overlap.any():
            found.append("Some faces are picked by two loads or by two supports, and only the later one counts there. Pick each face once.")
        if not self.holds():
            found.append("Nothing is held. Add a Moris Support node, or check what its Selection picks.")
        elif np.bitwise_or.reduce(self.support) & self.all_held != self.all_held:
            free = [axis for bit, axis in enumerate("XYZ"[:self.dimension]) if not np.bitwise_or.reduce(self.support) >> bit & 1]
            found.append(f"The part can slide along {' and '.join(free)}. Hold that direction somewhere.")
        if not self.loads():
            found.append("Nothing is loaded. Add a Moris Force or Moris Pressure node, or check what its Selection picks.")
        for number in self.loads():
            on = self.load == number
            values, kinds = self.load_value[on], self.load_kind[on]
            if np.ptp(values, axis=0).max() > 1e-6 * max(1.0, float(np.abs(values).max())) or np.ptp(kinds):
                found.append(f"Load {number} is not the same on all its faces. Use one node for each value.")
            elif not np.abs(values).max() > 0:
                found.append(f"Load {number} is zero.")
            if (self.support[on] & self.all_held == self.all_held).any():
                found.append(f"Load {number} also pushes faces that are held, where it has no effect.")
        if not len(self.material) or not self.material[:, 0].max() > 0:
            found.append("The part has no material. Add a Moris Material node.")
        elif np.ptp(self.material, axis=0).max() > 1e-6 * self.material.max():
            found.append("The part has more than one material. Moris gets one material per part from this add-on.")
        if len(self.cell_size) and np.ptp(self.cell_size) > 1e-6 * self.cell:
            found.append("The cell size is not the same on all faces.")
        if self.dimension == 2 and not self.open_edges():
            found += self.plate_problems()
        if math.prod(self.elements) > MAX_CELLS:
            found.append(f"The grid would have {math.prod(self.elements):,} cells. Use a larger Cell Size.")
        return found

    def design(self) -> dict:
        """The design file, for the part in ``part.obj``. Raises :class:`SetupError`."""
        problems = self.problems()
        if problems:
            raise SetupError("\n".join(problems))
        regions, support = [], self.support & self.all_held
        for mask in [int(mask) for mask in np.unique(support) if mask > 0]:
            region = {"id": f"support_{mask}", "kind": "fixed", "solid": "part"}
            if mask != self.all_held:
                region["value"] = [0.0 if mask >> axis & 1 else None for axis in range(self.dimension)]
            regions.append((region, support == mask))
        regions += [(self.load_region(number), self.load == number) for number in self.loads()]
        plate = {}
        if self.dimension == 2:
            _, walls = self.outline()
            regions = [(region, on[walls]) for region, on in regions]  # by line instead of by triangle
            for region, _ in regions:
                if region["kind"] == "force":  # the design file has it for each mm of thickness
                    region["value"] = [value / self.thickness for value in region["value"][:2]]
            plate = {"plate": {"bottom": float(self.vertices[:, 2].min()), "thickness": self.thickness}}
        modulus, ratio, density = self.material[0].astype(float)
        low = self.vertices.min(axis=0)[:self.dimension] - MARGIN_CELLS * self.cell
        return {
            "schema": "moris-cad/1",
            "name": "part",
            "title": self.name,
            "units": "mm",
            "dimension": self.dimension,
            **plate,
            "materials": {"part": {"youngs_modulus": modulus * 1e9, "poisson_ratio": ratio, "density": density}},
            "solids": [{"id": "part", "kind": "mesh", "file": "part.obj", "material": "part"}],
            "csg": "part",
            "regions": [{**region, "selector": {"type": "face_ids", "ids": np.flatnonzero(on).tolist()}}
                        for region, on in regions],
            "domain": {"origin": low.tolist(), "size": [count * self.cell for count in self.elements],
                       "elements": self.elements, "initial_refinement": 0, "interface_refinement": 0},
            "options": {"order": int(self.order.max(initial=0)) or 2},
        }

    def write(self, folder: Path) -> Path:
        """Write ``design.json`` and ``part.obj``. Returns the path of the design file.

        For a plate in 2D, ``part.obj`` has its outline, and ``plate.obj`` the body, to check its surface."""
        design = self.design()
        folder.mkdir(parents=True, exist_ok=True)
        if self.dimension == 2:
            lines, _ = self.outline()
            used, lines = np.unique(lines, return_inverse=True)
            _write_obj(folder / "part.obj", self.vertices[used, :2], lines.reshape(-1, 2))
        _write_obj(folder / ("plate.obj" if self.dimension == 2 else "part.obj"), self.vertices, self.triangles)
        path = folder / "design.json"
        path.write_text(json.dumps(design, indent=1) + "\n", encoding="utf-8")
        return path
