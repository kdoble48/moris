# Constrained 2D sketches

Draw roughly, state the rules, get exact geometry. A sketch has points, lines, arcs and
circles, constraints between them, and named dimensions. Solved sketches become watertight
solids or 2D outlines that Moris can read, and they are remade when a dimension changes.

```sh
pip install -r tools/moris_cad/sketch/requirements.txt
export PYTHONPATH="$PWD/tools"
cp tools/moris_cad/sketch/examples/bracket.sketch.json /tmp && cd /tmp
python -m moris_cad.sketch check bracket.sketch.json --picture bracket.svg
python -m moris_cad.sketch extrude design.json body bracket.sketch.json --height 0.02
python -m moris_cad.sketch rebuild design.json --set width=0.11
```

## What works

- **Constraints:** coincident (point to point, line, circle or arc), horizontal, vertical,
  parallel, perpendicular, tangent, equal, distance, radius and angle, plus fixed, midpoint,
  diameter, and horizontal and vertical distance.
- **Explanations.** Under-constrained: what can still move and in which direction.
  Over-constrained: which constraint repeats others, and which ones. Conflict: the constraints
  that disagree and, if the rest pins it down, the value they already give.
- **Outlines:** any number of loops, with holes and islands. Open ends, branches, crossings and
  joints that fold back are refused, with the point or entity named.
- **Solids:** extrude, and full or partial revolve, on any plane. Every mesh is checked for
  watertightness before it is written. Exact volume (true arcs) and mesh volume are both reported.
- **Faces keep their names.** `<solid>.faces.json` lists the triangles made by each sketch entity
  and by `cap:start` and `cap:end`. The ids match the `face_ids` selector in `design.json`, so
  loads can be re-attached after a rebuild (feature 6).
- **Design file:** a solid is an ordinary `mesh` solid with an extra `sketch` key that says how to
  remake it. Dimensions in the design win over those in the sketch. A failed rebuild changes nothing.
- **Blender:** `sketch_bpy.show_design` creates or updates the objects and keeps their modifiers.

## Choices

- **SciPy, not SolveSpace.** `python-solvespace` 3.0.8 does build on Python 3.13, but it is GPL
  while Moris is MIT. Its Python wrapper also has no line-to-circle tangency (only arcs that share an
  end point). It is used only in a test, where it finds the same bracket and the same freedom.
- **The drawing picks the side.** Distances and angles are positive, and the side they fall on comes
  from the drawing. Large changes are applied in steps so the shape does not flip.
- **The blame goes to the first constraint, in order, that the earlier ones rule out.**
- `manifold3d` (Apache-2.0) triangulates the caps, because it keeps vertices that lie on straight
  edges. Triangulators that drop them leave cracks.

## Limits

- **Not run against Moris.** No Moris binary was used. The OBJ files were read back with a Python copy
  of the parsing rules in `cl_SDF_Object.cpp`, and a sketch of `rhombus.obj` reproduces that file's
  points and segments. Solids were not meshed by Moris.
- Arcs become chords, within a thousandth of the sketch size by default (`tolerance`).
- Moris reads coordinates in single precision today, so details that would merge are refused.
- The solver is numerical: "conflict" means no solution was found from several starts. Conflicts of
  more than 12 constraints are listed without proof that every one is needed.
- Measured here on an outline with 82 lines and about 160 constraints: about 0.4 s to solve, about 5 s to
  explain a conflict. The equations are evaluated in Python, so sketches with hundreds of lines will
  need vectorized equations first.
- No splines, ellipses, symmetry constraint, automatic fillets or trimming, and no interactive sketching
  in Blender. A changed `faces.json` does not update `regions` in the design by itself.
- `rebuild` trusts the file paths in the design, so a server must confine them to its workspace.

## Continue?

Yes. The solver and its messages hold up on the cases tried. Next, in order: mesh a solid and a 2D
outline with a real Moris binary; let regions refer to a sketch entity instead of triangle numbers; add
symmetry and a fillet helper; then a Blender panel for drawing.

## Tests

`pip install -r tools/moris_cad/sketch/tests/requirements.txt`, then
`PYTHONPATH=tools python -m pytest tools/moris_cad/sketch`. The Blender and SolveSpace tests are
skipped if those packages are missing.
