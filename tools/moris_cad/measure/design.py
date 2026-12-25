"""Read a design.json file (schema "moris-cad/1") for measuring.

This is a small read-only reader, so that measuring does not depend on another area.
"""

import json
from pathlib import Path

UNIT_IN_METERS = {"m": 1.0, "cm": 0.01, "mm": 1e-3, "um": 1e-6, "in": 0.0254, "ft": 0.3048}


class DesignError(ValueError):
    """The design file, or a request about it, does not make sense."""


class Design:
    """A design whose `$param` references are replaced by numbers."""

    def __init__(self, data, folder=".", parameters=None):
        self.folder = Path(folder)
        if data.get("schema", "moris-cad/1") != "moris-cad/1":
            raise DesignError(f"unsupported schema {data['schema']!r}, expected 'moris-cad/1'")
        if data.get("dimension", 3) != 3:
            raise DesignError("measuring supports 3D designs only")

        self.values = {
            name: entry["value"] if isinstance(entry, dict) else entry
            for name, entry in data.get("parameters", {}).items()
        }
        for name, value in (parameters or {}).items():
            if name not in self.values:
                raise DesignError(f"unknown parameter {name!r}")
            self.values[name] = value

        self.data = {key: item if key == "parameters" else self.resolve(item) for key, item in data.items()}

        self.unit = self.data.get("units", "m")
        if self.unit not in UNIT_IN_METERS:
            raise DesignError(f"unknown units {self.unit!r}, expected one of {', '.join(UNIT_IN_METERS)}")
        self.meters = UNIT_IN_METERS[self.unit]

        self.solids = {}
        for solid in self.data.get("solids", []):
            if solid["id"] in self.solids:
                raise DesignError(f"solid id {solid['id']!r} is used twice")
            self.solids[solid["id"]] = solid
        if not self.solids:
            raise DesignError("the design has no solids")

    @classmethod
    def load(cls, path, parameters=None):
        path = Path(path)
        with open(path, encoding="utf-8") as file:
            return cls(json.load(file), path.parent, parameters)

    def resolve(self, item):
        """Replace every {"$param": name} inside item by the parameter's value."""
        if isinstance(item, dict):
            if "$param" in item:
                name = item["$param"]
                if name not in self.values:
                    raise DesignError(f"unknown parameter {name!r}")
                return self.values[name]
            return {key: self.resolve(value) for key, value in item.items()}
        if isinstance(item, list):
            return [self.resolve(value) for value in item]
        return item

    @property
    def csg(self):
        """The Boolean tree of the final shape. Without one, the shape is the union of all solids."""
        return self.data.get("csg") or {"op": "union", "args": list(self.solids)}

    def density(self, material):
        """Density in kg/m^3 from the optional "materials" key, or None."""
        entry = self.data.get("materials", {}).get(material)
        return entry.get("density") if isinstance(entry, dict) else None

    @property
    def domain_bounds(self):
        """Lower and upper corner of the Moris background grid, or None."""
        domain = self.data.get("domain")
        if not domain:
            return None
        origin = [float(x) for x in domain["origin"]]
        return origin, [o + float(s) for o, s in zip(origin, domain["size"])]
