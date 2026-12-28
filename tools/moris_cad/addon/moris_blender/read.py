"""Reads a part, and what the nodes wrote on it, from Blender."""

from __future__ import annotations

import numpy as np
from mathutils import Matrix

from . import nodes
from .setup import Setup, SetupError

MM = 1000.0
_SLOTS = {"INT": ("value", np.int32, 1), "FLOAT": ("value", np.float32, 1), "FLOAT_VECTOR": ("vector", np.float32, 3)}


def scene_to_mm(scene) -> float:
    """How many mm one Blender unit is. Without a unit system, it is a metre."""
    settings = scene.unit_settings
    return MM * (settings.scale_length if settings.system != "NONE" else 1.0)


def in_mm(scene) -> bool:
    """Whether one unit is one mm. Blender stores the scale in single precision, so 0.001 is not exact."""
    return abs(scene_to_mm(scene) - 1.0) < 1e-6


def has_node(obj, name: str = "") -> bool:
    """Whether the Moris node ``name``, or any without a name, is anywhere in the modifiers of ``obj``."""
    def used(tree, seen) -> bool:
        if tree is None or tree in seen:
            return False
        seen.add(tree)
        return tree.name.startswith(nodes.PREFIX + name) and "moris_version" in tree or any(
            used(node.node_tree, seen) for node in tree.nodes if node.type == "GROUP")

    return obj is not None and obj.type == "MESH" and any(
        used(modifier.node_group, set()) for modifier in obj.modifiers if modifier.type == "NODES")


def is_set_up(obj) -> bool:
    return has_node(obj)


def placement(obj) -> Matrix:
    """Where the part is, without its scale, which is in the vertices of the setup."""
    location, rotation, _ = obj.matrix_world.decompose()
    return Matrix.LocRotScale(location, rotation, None)


def read(obj, scene, depsgraph) -> Setup:
    """The part ``obj`` with all its modifiers. Raises :class:`SetupError`."""
    if obj is None or obj.type != "MESH":
        raise SetupError("Select the mesh object that is the part.")
    if obj.mode == "EDIT":
        obj.update_from_editmode()
    scale = np.array(obj.matrix_world.to_scale())
    if np.ptp(scale) > 1e-5 * scale.max() or scale.min() <= 0:
        raise SetupError(f"{obj.name} is stretched or mirrored. Apply its scale first (Ctrl A, Scale).")
    geometry = obj.evaluated_get(depsgraph).evaluated_geometry()  # the mesh lives as long as this does
    mesh = geometry.mesh
    if mesh is None or not len(mesh.polygons):
        raise SetupError(f"The nodes of {obj.name} give no mesh. If they end in instances, add Realize Instances.")
    factor = scene_to_mm(scene) * float(scale[0])

    vertices = np.empty(3 * len(mesh.vertices), np.float32)
    mesh.vertices.foreach_get("co", vertices)
    mesh.calc_loop_triangles()
    triangles = np.empty(3 * len(mesh.loop_triangles), np.int32)
    mesh.loop_triangles.foreach_get("vertices", triangles)
    polygon = np.empty(len(mesh.loop_triangles), np.int32)
    mesh.loop_triangles.foreach_get("polygon_index", polygon)

    def values(name: str) -> np.ndarray:
        kind = nodes.CONTRACT[name][0]
        slot, dtype, width = _SLOTS[kind]
        attribute = mesh.attributes.get(name)
        found = np.zeros(len(mesh.polygons) * width, dtype)
        if attribute is not None:
            if attribute.domain != "FACE" or attribute.data_type != kind:
                raise SetupError(f"The attribute {name} must be of type {kind} on faces, "
                                 f"not {attribute.data_type} on {attribute.domain}.")
            attribute.data.foreach_get(slot, found)
        return found.reshape(-1, width)[polygon] if width > 1 else found[polygon]

    # Vertices that no face uses would move the box of the part.
    used, triangles = np.unique(triangles, return_inverse=True)
    return Setup(
        name=obj.name,
        vertices=vertices.reshape(-1, 3)[used].astype(float) * factor,
        triangles=triangles.reshape(-1, 3),
        support=values("moris_support"),
        load=values("moris_load"),
        load_kind=values("moris_load_kind"),
        load_value=values("moris_load_value"),
        material=values("moris_material"),
        cell_size=values("moris_cell_size") * factor,
        order=values("moris_order"),
        support_number=values("moris_support_number"),
        support_count=values("moris_support_count"),
        load_count=values("moris_load_count"),
        keep_number=values("moris_keep_number"),
        keep_count=values("moris_keep_count"),
        overlap=values("moris_overlap"),
        keep=values("moris_keep") * factor,
        share=values("moris_share"),
        designs=values("moris_designs"),
        perimeter_penalty=values("moris_perimeter_penalty"),
    )


def read_active(context) -> Setup:
    return read(context.active_object, context.scene, context.evaluated_depsgraph_get())
