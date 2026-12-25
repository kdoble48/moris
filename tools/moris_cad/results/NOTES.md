# Moris results in Blender

Reads the Exodus files that Moris writes and builds Blender objects from them, with colors, a legend, deformation and an
animation of the optimization iterations or time steps.

```sh
pip install -r tools/moris_cad/results/requirements.txt
export PYTHONPATH=tools
F=projects/EXA/structure/thermo_elastic/MOPAR/mat1.e

python -m moris_cad.results info $F             # steps, blocks, side sets, field ranges
python -m moris_cad.results render $F -o out    # out/mat1.png and out/mat1.blend
python -m moris_cad.results code $F -o out      # Python to run in an open Blender
python -m pytest tools/moris_cad/results
```

Give the file name from the Moris input, such as `Beam.exo`, to load every `Beam.exo.e-s.NNNN` file as one animation.

## What you get

- One collection per result, with `blocks`, `side sets` and `view` (camera, legend, step label) inside it.
- One object per element block and step. Solids keep only their outer faces. Midside nodes are used, not dropped.
- Every field as an attribute with its original values, plus `moris_color`, a color attribute of the field on show.
- A `Displacement` shape key, if the file has `UX`, `UY`, `UZ` or similar. `--displacement-scale` is built in, and the slider
  multiplies it by 0 to 10.
- Keyframes on object visibility. Each step has its own objects, because Moris cuts the mesh again in every iteration.
- Side sets, hidden at first because they share faces with the blocks. Use `--show side_sets` or `scene_bpy.set_show`.
- In an open Blender, `scene_bpy.set_field(collection, field, (low, high), "coolwarm")` changes field, range and colors.

`tools.py` offers `results_summary`, `results_render` and `results_blender_code` to agents.

## Choices worth knowing

- **Two halves.** Blender's own Python usually has no netCDF4, so reading happens outside and Blender loads one `.npz` file.
- **Range.** The legend covers all nodes of the shown blocks at all steps, including nodes inside a solid. The hottest point
  can therefore be hotter than any visible color.
- **Missing values.** Moris fills some fields with NaN. These are left out of the range, and faces that touch them are gray.
- **True colors.** Materials emit light and pictures use the `Standard` view transform, so colors match the legend. In 3D,
  faces turned away from a fixed light are up to 35 % darker, to show the shape.
- **Numbering.** Side and node order is Exodus order. Moris writes its own order unchanged. A test compares HEX27 with the
  table in `cl_MTK_Cell_Info_Hex27.cpp`.

## Checked

- Files in this repository: `mat1.e`, `beam_temperature_quadratic.e` and `sandwich.e` in the tests; `hmr_Field_IO_Test.exo` and
  `frf_background.exo` (150,698 tetrahedra, about 3 s including the picture) by hand.
- Generated files: a bending beam over time, iterations with different meshes, a two-processor split, and every element type below.
- Fresh Moris runs (main at 1cc76be): five designs of a plate with a growing hole, and a 3D pressure vessel cut from a grid, each on
  one and two processors. Both give the same blocks, side sets and field ranges. Part of the plate run is a test (`tests/data`).
  This found one fault, now fixed: `node_num_map` differs per processor, so parallel files are joined by the `Node_Id` field.
- By hand, next to the open branches of features 1 and 4: the tools were found and called through the Moris MCP server, and the
  code ran through `run_in_blender` and through the `execute_code` function of `mcp-for-blender` 2.7.0. All without a window.

## Not checked, or does not work

- Not tried in a Blender window, or with Blender Lab's MCP server.
- `mcp-for-blender` with `BLENDER_MCP_SAFE_MODE=1` refuses the generated code, because it imports `sys`. Open the
  `.blend` file from `render` instead.
- The runs used a test build without GCMMA, so the iterations are a sweep over given designs, not an optimizer's own steps.
- Parallel files without a `Node_Id` field, such as `xtk_temp.exo`, are shown with the faces between processors left in.
- Shown: TRI3/6, QUAD4/8/9, TET4/10, HEX8/20/27, PRISM6/WEDGE15, PYRAMID5. Other sizes use the corner nodes only. Bars and
  points are skipped with a warning.
- Where a refined region meets a coarser one, faces of different size do not cancel. The extra faces are inside the solid.
- Files left from an earlier, longer run with the same name are loaded as extra iterations.
- Each step is a full copy, so long runs on fine meshes make large `.blend` files. There is no step-skipping option yet.
- Fields on side sets are not read. The tools accept any path; keeping to a workspace is left to the MCP server.

## Continue?

Yes. It is useful now for looking at results. Next: try it in a Blender window, then add a step stride and side-set fields.
