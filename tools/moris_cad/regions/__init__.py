"""Loads and supports painted on faces, carried into Moris side sets.

Pure NumPy except ``paint_bpy``, which is the only module that imports Blender.
"""

from .plan import apply_plan_to_design, plan_regions  # noqa: F401
from .selectors import REGION_KINDS, fit_selector, select_faces  # noqa: F401
