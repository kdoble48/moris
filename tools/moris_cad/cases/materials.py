"""Material data for the templates.

The built-in values are typical room-temperature handbook figures, good for a first analysis and not for
sign-off. A design file can add materials, or replace single values, under its ``materials`` key. Material
data is always in SI. A case uses the design's length unit with newton and watt, so for a design in mm the
loads are in N/mm^2 and W/mm^2, and that is the only conversion needed here.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import asdict, dataclass, replace

from .errors import CaseError


@dataclass(frozen=True)
class Material:
    """Isotropic material data in one consistent unit system."""

    youngs_modulus: float | None = None
    poisson_ratio: float | None = None
    density: float | None = None
    conductivity: float | None = None


# SI: Pa, kg/m^3, W/(m K).
LIBRARY = {
    "steel": Material(210e9, 0.30, 7850.0, 50.0),
    "stainless_steel": Material(193e9, 0.29, 8000.0, 16.0),
    "aluminum": Material(69e9, 0.33, 2700.0, 200.0),
    "titanium": Material(114e9, 0.34, 4430.0, 6.7),
    "copper": Material(117e9, 0.34, 8960.0, 390.0),
    "pla": Material(3.5e9, 0.36, 1240.0, 0.13),
}
ALIASES = {"aluminium": "aluminum"}

# Length of one unit in metres.
UNITS = {"m": 1.0, "cm": 0.01, "mm": 0.001, "um": 1e-6, "in": 0.0254, "ft": 0.3048}


def get_material(name: str, units: str, custom: Mapping[str, Mapping[str, float]] | None = None) -> Material:
    """The material ``name`` for a design in ``units``. Values in ``custom`` win over the built-in ones."""
    base = LIBRARY.get(ALIASES.get(name, name))
    own = (custom or {}).get(name)
    if base is None and own is None:
        known = ", ".join(sorted({*LIBRARY, *(custom or {})}))
        raise CaseError(f"unknown material {name!r}; known: {known}. Add others under `materials`.")
    if units not in UNITS:
        raise CaseError(f"unknown units {units!r}; known: {', '.join(UNITS)}")
    values = asdict(base) if base else {}
    # Other tools may keep more data in the same entry, so keys this area does not know are left alone.
    values.update({key: float(value) for key, value in (own or {}).items() if key in Material.__dataclass_fields__})
    material = Material(**values)
    if material.poisson_ratio is not None and not -1.0 < material.poisson_ratio < 0.5:
        raise CaseError(f"material {name!r}: Poisson's ratio must be between -1 and 0.5")
    for key in ("youngs_modulus", "density", "conductivity"):
        value = getattr(material, key)
        if value is not None and value <= 0:
            raise CaseError(f"material {name!r}: {key} must be positive")
    length = UNITS[units]
    scale = {"youngs_modulus": length**2, "density": length**3, "conductivity": length}
    return replace(material, **{key: getattr(material, key) * factor for key, factor in scale.items()
                                if getattr(material, key) is not None})


def require(material: Material, name: str, *keys: str) -> None:
    """Raise when ``material`` lacks a value that a template needs."""
    missing = [key for key in keys if getattr(material, key) is None]
    if missing:
        raise CaseError(f"material {name!r} needs {', '.join(missing)}")
