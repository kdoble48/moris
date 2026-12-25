"""Length units. Open CASCADE works in millimetres after a STEP file is read."""

from .errors import StepError

METRES_PER_UNIT = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "in": 0.0254, "ft": 0.3048}


def units_per_mm(units: str) -> float:
    """Factor that turns a length in millimetres into `units`."""
    if units not in METRES_PER_UNIT:
        raise StepError(f"unknown units '{units}'; use one of {', '.join(METRES_PER_UNIT)}")
    return 1e-3 / METRES_PER_UNIT[units]
