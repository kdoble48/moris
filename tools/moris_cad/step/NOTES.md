# STEP import with face identity

Reads a STEP file and writes a design file, one OBJ per solid, and one face map per solid. The face map
links every triangle to the CAD face it came from, so loads can be placed on "the 6 mm hole" instead of on
triangle numbers.

```sh
pip install -r tools/moris_cad/step/requirements.txt
export PYTHONPATH=tools
python -m moris_cad.step inspect part.step --units mm
python -m moris_cad.step import part.step out --grid-size 0.003
python -m moris_cad.step select out/part.faces.json --surface cylinder --radius 0.006
python -m moris_cad.step select out/part.faces.json --normal 1 0 0 --near 0.08 0.02 0.005
python -m moris_cad.step export design.json part.step
```

An agent can call the same four actions through `tools.py`.

## The face map: `<body>.faces.json`

- `triangle_face[i]` is the face id of triangle `i`. Triangles count from zero, in the order of the OBJ, as
  in a `face_ids` selector.
- `faces[id]` has the surface type, area and dimensions: radius, axis, center, height, and whether the
  surface is `concave` (material around the axis, as in a hole).
- `holes` lists complete round holes with radius, axis, depth and `through`, `blind` or `enclosed`, even if
  the file splits the wall into halves. `through` means that both ends are open, so the narrow and the wide
  part of a stepped hole are each listed as a `through` hole.

Face ids depend only on the STEP file, not on the tolerance or grid size.

## What works

- Watertight meshes. Faces are joined through the edges they share in the CAD model, not by comparing
  coordinates.
- Tolerance from the grid size: 2% of an element for the chord, and at most 15 degrees between facets.
- Assemblies with nested placements, names, repeated parts, and file units. Output units can be chosen.
- Planes, cylinders, cones and spheres that the file stores as splines are still recognized. Tori only when
  stored as tori.
- With `--analytic`, bodies that are exactly a box, cylinder, capsule, cone, sphere or torus are stored as
  primitives. The match must reproduce the exact volume.
- Loose surfaces are sewn into a solid if they close. Open surfaces are refused with the number of open edges.
- STEP export of designs made of those primitives, including Booleans and `$param` values.

Besides the generated test files, seven public files were imported by hand: those in Ubuntu's `gmsh-doc` and
`occt-misc` packages, including the `as1` assembly with 18 solids. All came out watertight, with volumes
within 0.4% of exact at the default grid size. They are not in the repository.

## Run in Moris

Three imported parts were meshed with `moris --meshgen` (a scratch build of `main` at 1cc76be, without asserts).
The OBJ files needed no change. The solid volume of the Moris mesh, as a share of the exact CAD volume:

| Part | Element | `main` | `main` with pull request 108 |
|---|---:|---:|---:|
| Tilted rod, 40 mm across | 6 mm | 96.3% | 96.3% |
| Tilted rod, 40 mm across | 3 mm | 98.9% | 98.9% |
| Test bracket, 2 holes | 4 mm | 89.2% | 96.7% |
| Test bracket, 2 holes | 2.5 mm | 91.2% | 99.2% |
| `as1` L-bracket, 4 holes | 4 mm | 86.3% | 96.2% |
| `as1` L-bracket, 4 holes | 2.5 mm | 89.3% | 99.1% |

**On `main`, parts with holes or inner corners lose material, and a finer grid does not cure it.** Moris wrongly
treats 4 to 7% of the volume, well inside the part, as empty. The cause is `check_if_node_is_inside_triangles`,
which keeps only the last pair of ray hits. Pull request 108 (built at deef5e3)
fixes it. What is still missing then lies within half an element of the surface and shrinks as the grid gets finer.

Only the mesh was checked. No analysis was run, and face selections were not followed into the Moris mesh.

## Limits

- Moris tests every triangle for each ray, so curved parts cost time. The importer warns above 100,000.
- The design file has no orientation for boxes and no second radius for cones, so rotated boxes and truncated
  cones stay meshes.
- Face ids belong to one STEP file. If the part is changed and saved again in the CAD system, select faces
  again by type, radius, normal or the nearest point.
- Materials, colors and tolerances (PMI) in the STEP file are not read. The Python bindings crashed when
  following material links.
- Export does not accept meshes, planes or ellipsoids.
- The proposed `domain` is only a starting point; the grid assistant (feature 10) should replace it.
- Bodies of an assembly become a `union`. Give them materials and separate phases where that matters.

## Two findings worth knowing

- Open CASCADE's default volume integration was off by 0.005% on a plain rod stored as splines. The importer
  uses the adaptive version, which matches the formula.
- Open CASCADE prints to standard output, which would corrupt a stdio MCP server, so its messages are off.

## Continue?

Yes, once pull request 108 is in. Next, carry a face selection through `regions` (feature 6) into a Moris run,
then match faces between two versions of a part.
