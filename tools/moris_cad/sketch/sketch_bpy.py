"""Show sketch-based solids in Blender. The only file here that needs `bpy`."""

import json
from pathlib import Path

import bpy

from .design import load_design


def show_design(design_path: str) -> dict:
    """Create or update one Blender object per sketch-based solid of a design.

    Running it again after a rebuild replaces the mesh but keeps the object, so its
    materials and modifiers survive. Each sketch entity becomes a face attribute
    value, listed in the object's `moris_faces` property.
    """
    path = Path(design_path)
    shown = []
    for solid in load_design(path).get("solids", []):
        recipe = solid.get("sketch")
        if recipe is None or recipe["operation"] == "outline":
            continue
        rows = [line.split() for line in (path.parent / solid["file"]).read_text().splitlines()]
        vertices = [tuple(map(float, row[1:])) for row in rows if row[0] == "v"]
        triangles = [tuple(int(i) - 1 for i in row[1:]) for row in rows if row[0] == "f"]
        faces = json.loads((path.parent / recipe["faces"]).read_text(encoding="utf-8"))

        mesh = bpy.data.meshes.new(solid["id"])
        mesh.from_pydata(vertices, [], triangles)
        numbers = [0] * len(triangles)
        for number, members in enumerate(faces.values()):
            for i in members:
                numbers[i] = number
        mesh.attributes.new("moris_face", "INT", "FACE").data.foreach_set("value", numbers)
        mesh.update()

        target = next(
            (item for item in bpy.data.objects if item.get("moris_id") == solid["id"]), None
        )
        if target is None:
            target = bpy.data.objects.new(solid["id"], mesh)
            bpy.context.scene.collection.objects.link(target)
        else:
            old = target.data
            for material in old.materials:
                mesh.materials.append(material)
            target.data = mesh
            if old.users == 0:
                bpy.data.meshes.remove(old)
        target["moris_id"] = solid["id"]
        target["moris_kind"] = "mesh"
        if solid.get("material"):
            target["moris_material"] = solid["material"]
        target["moris_faces"] = list(faces)
        shown.append({"object": target.name, "triangles": len(triangles)})
    return {"objects": shown}
