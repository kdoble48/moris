"""Boolean (CSG) trees to Moris phases. See NOTES.md."""

from .compiler import Compiled, choose_strategy, compile_design, design_factory_order, simulate_moris
from .design import Design
from .tree import CsgError, evaluate, evaluate_material, leaves, normalize

__all__ = ["Compiled", "CsgError", "Design", "choose_strategy", "compile_design", "design_factory_order",
           "evaluate", "evaluate_material", "leaves", "normalize", "simulate_moris"]
