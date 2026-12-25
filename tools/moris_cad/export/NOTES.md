# Blender scene to Moris geometry

**Continue: yes.** Blender models export to closed, correctly sized geometry that the real Moris
loader reads. Parts with holes also need a fix in the Moris raycast (see "Bug found in Moris").

## Use

```sh
PYTHONPATH=tools python -m moris_cad.export part.blend out --units mm [--object Body] [--repair]
```

In a running Blender, pass the code from `export_code_for_blender` (in `tools.py`) to the
`execute_blender_code` tool of a Blender MCP server, or call `extract_bpy.export_scene`.

What gets exported: the objects you name, else the collection `MORIS`, else the selection.

| Custom property | Effect |
|---|---|
| `moris_id` | Solid id and OBJ file name. The object name is used without it. |
| `moris_kind` | `mesh` (default), or a primitive such as `cylinder`. |
| `moris_material` | Copied to `material`. |

## What works

- Modifiers, parent and world transforms, mirrored objects and scene units are applied.
- Curves, text and metaballs are converted to meshes.
- Each mesh is checked with the single-precision coordinates that Moris will see. Open edges,
  non-manifold edges, flipped normals, crossings, duplicate and zero-area triangles reject the
  export. The message names the object and gives locations. Nothing is written on rejection.
- `--repair` merges vertices, fills holes, removes flat triangles and corrects normals, then runs
  the checks again. It does not guess about crossings or non-manifold edges.
- A marked primitive is checked against its mesh, so a gear marked as a cylinder is refused.
- Exporting again keeps parameters, regions, the `csg` tree and unknown keys. A `$param` link stays
  while its value still matches Blender, and is replaced with a warning when it does not.
- A sphere of 80,000 triangles is checked in about 1.2 s.

## Choices the shared contract left open

Primitive conventions follow `tools/README.md`. In addition:

- Boxes and ellipsoids have no orientation in `design.json`, so only quarter turns export as
  primitives. Others are refused, with the advice to use `mesh`.
- Objects used as Boolean cutters by an exported object are skipped, unless named, because
  exporting them would fill the hole. The csg area handles cutters as separate solids.
- A new design gets a union of all solids as its `csg`.
- `domain` is not written. The domain area proposes it.

## What does not work

- Overlaps that lie exactly in one plane are only found when the triangles are identical.
- Modifiers use their viewport settings, so a subdivision surface exports at its viewport level.
- Instances (collection or geometry nodes) are not exported. You get a note instead.
- Holes whose outline is far from flat may stay open. The export is then still rejected.
- Face numbers can change on every export, so `face_ids` regions produce a warning.

## Tested against Moris

No full Moris build was available, so `--meshgen` was not run. Instead, the real
`cl_SDF_Object.cpp` and `fn_SDF_Raycast.cpp` were compiled in a scratch harness, which is not
checked in. The loader read a drilled block, a cube with a slanted round hole and a sphere with
the right triangle counts and with volumes that match to single precision.

### Bug found in Moris

`check_if_node_is_inside_triangles` in `projects/GEN/SDF/src/fn_SDF_Raycast.cpp` overwrites its
answer in a loop, so only the last stretch of material along a ray counts. Points inside a part
with a hole or a concave shape can be reported as outside:

| Shape | Wrong points | After a one-line change |
|---|---|---|
| Block with a square hole | 262 of 3000 | 0 |
| Cube with a slanted round hole | 228 of 3000 | 0 |
| Sphere | 0 of 2969 | 0 |

The change is to assign only while the answer is not yet "inside". That file belongs to the
geometry query feature, so it is not changed here.
