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

## Limits

- **Not run in Moris.** The OBJ files follow the loader's rules as read from `cl_SDF_Object.cpp`, and the tests
  read them back in single precision, but no Moris binary has loaded one.
- Moris tests every triangle for each ray, so curved parts cost time. The importer warns above 100,000.
- The design file has no orientation for boxes and no second radius for cones, so rotated boxes and truncated
  cones stay meshes.
- Face ids belong to one STEP file. If the part is changed and saved again in the CAD system, select faces
  again by type, radius or normal.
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

Yes. Next steps, in order: load an imported part in a real Moris run, then carry a face selection through
`regions` (feature 6), then match faces between two versions of a part.
