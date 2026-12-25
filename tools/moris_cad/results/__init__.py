"""Show Moris results (Exodus files) in Blender.

The work is split in two, because the Python inside Blender usually has no netCDF4:

* ``exodus``, ``surface`` and ``package`` read Exodus files and write one ``.npz`` package.
* ``scene_bpy`` runs inside Blender, needs only numpy, and turns a package into objects.
"""
