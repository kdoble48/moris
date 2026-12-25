"""Export Blender objects as Moris geometry (`design.json` plus one OBJ per mesh).

Only `extract_bpy` needs Blender. Everything else runs on plain numpy.
"""


class ExportError(ValueError):
    """The scene cannot be exported as it is. The message says what to fix."""
