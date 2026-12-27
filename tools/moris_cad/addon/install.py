"""Links the add-on into Blender and switches it on. Run it once per Blender version, inside Blender:

    blender -b --python tools/moris_cad/addon/install.py

The folder is linked, not copied, so an update of the checkout is an update of the add-on.
"""

import os
from pathlib import Path

import bpy

NAME = "moris_blender"

source = Path(__file__).resolve().parent / NAME
link = Path(bpy.utils.user_resource("SCRIPTS", path="addons", create=True)) / NAME
if link.is_symlink() or (hasattr(link, "is_junction") and link.is_junction()):
    link.unlink()
elif link.exists():
    raise SystemExit(f"{link} is a real folder and not a link. Remove it first.")
if os.name == "nt":  # symbolic links need special rights on Windows, junctions do not
    import _winapi

    _winapi.CreateJunction(str(source), str(link))
else:
    link.symlink_to(source, target_is_directory=True)
bpy.utils.refresh_script_paths()
bpy.ops.preferences.addon_enable(module=NAME)
bpy.ops.wm.save_userpref()
print(f"Installed: {link} -> {source}")
