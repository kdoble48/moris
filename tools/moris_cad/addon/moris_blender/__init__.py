"""Moris in Blender: geometry nodes say how a part is held, loaded and meshed, for an analysis with Moris.

``setup`` does not need Blender. ``bpy`` is imported when the add-on is switched on.
"""

bl_info = {
    "name": "Moris",
    "author": "Moris",
    "version": (0, 1, 0),
    "blender": (5, 1, 0),
    "location": "3D View > Sidebar > Moris, and Add > Moris in the geometry node editor",
    "description": "Set up Moris analyses with geometry nodes",
    "category": "Physics",
}


def register():
    import bpy

    from . import ops, panel

    for cls in (*ops.CLASSES, *panel.CLASSES):
        bpy.utils.register_class(cls)
    bpy.types.NODE_MT_add.append(panel.add_menu)


def unregister():
    import bpy

    from . import ops, panel

    bpy.types.NODE_MT_add.remove(panel.add_menu)
    for cls in reversed((*ops.CLASSES, *panel.CLASSES)):
        bpy.utils.unregister_class(cls)
