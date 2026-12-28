"""Moris in Blender: geometry nodes say how a part is held, loaded and meshed, and Moris solves it.

``setup`` and ``run`` do not need Blender. ``bpy`` is imported when the add-on is switched on.
"""

bl_info = {
    "name": "Moris",
    "author": "Moris",
    "version": (0, 1, 0),
    "blender": (5, 1, 0),
    "location": "3D View > Sidebar > Moris, and Add > Moris in the geometry node editor",
    "description": "Set up, run and show Moris analyses with geometry nodes",
    "category": "Physics",
}


def register():
    import bpy

    from . import animate, deck, legend, ops, panel

    for cls in (*deck.CLASSES, *ops.CLASSES, *animate.CLASSES, *panel.CLASSES):
        bpy.utils.register_class(cls)
    bpy.types.NODE_MT_add.append(panel.add_menu)
    bpy.app.handlers.depsgraph_update_post.append(ops.note_changes)
    bpy.app.handlers.load_post.append(ops.forget_parts)
    legend.register()
    deck.register()


def unregister():
    import bpy

    from . import animate, deck, legend, ops, panel

    deck.unregister()
    legend.unregister()
    bpy.app.handlers.depsgraph_update_post.remove(ops.note_changes)
    bpy.app.handlers.load_post.remove(ops.forget_parts)
    if ops.CURRENT is not None:
        ops.CURRENT.stop()
    if animate.is_saving():
        animate.CLIP.stop()
    bpy.types.NODE_MT_add.remove(panel.add_menu)
    for cls in reversed((*deck.CLASSES, *ops.CLASSES, *animate.CLASSES, *panel.CLASSES)):
        bpy.utils.unregister_class(cls)
