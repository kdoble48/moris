# Moris CAD tools

Python tools that use Blender as a CAD front end for Moris. You model in Blender, Moris builds
the mesh and runs the analysis, and the results come back to Blender.

The tools are optional. Moris does not depend on them, and only files named `*_bpy.py` import
Blender's `bpy`, which is GPL.

## Install

Python 3.13 is required.

```sh
pip install -e "tools[blender,test]"
```

Leave out `blender` if you use a running Blender instead (see below). Each area lists its own
extra packages in `moris_cad/<area>/requirements.txt`. To run without installing, set
`PYTHONPATH=tools`.

```sh
python -m moris_cad.core design.json   # check a design file
python -m moris_cad.demo work          # model, mesh and show a bracket
python -m moris_cad.run part.step job.json --out result   # STEP part to stress report
blender -b --python tools/moris_cad/addon/install.py      # Moris in Blender, set up with geometry nodes
cd tools && python -m pytest           # run the tests
```

## Layout

Each folder in `moris_cad/` is one area with its own `NOTES.md` and tests. `moris_cad` is a
namespace package, so do not add `moris_cad/__init__.py`. Areas meet in two files: `design.json`
describes the part, and `run.json` describes a finished run. An area that an agent can call has
a `tools.py` with a `TOOLS` dictionary.

## Shared functions in `moris_cad.core`

### Design files

```python
from moris_cad.core import load_design

design = load_design("bracket.json", check_files=True)
design.solid("hole").params["radius"]   # 0.2, with the parameter reference replaced
design.set_parameter("hole_r", 0.25)
design.save()
```

`design.data` is the parsed file and is what gets saved, so keys that `core` does not know are
kept. `DesignError.problems` lists every fault, one line each. The schema is
[`core/schema.json`](moris_cad/core/schema.json) and the full example is
[`core/examples/bracket.json`](moris_cad/core/examples/bracket.json).

The design format leaves some points open. `core` settles them like this:

- `center` defaults to the origin and `axis` to +z. `core` does not fill these in.
- `center` is the middle of a box, cylinder, capsule or cone, halfway along its height.
- A cone's `radius` is at the base, and `axis` points from the base to the tip.
- A capsule's `height` includes both round ends.
- A plane passes through `center`, and `axis` is its normal, pointing to the positive (outer) side.
- Without `csg`, the design is the union of all solids.

### Blender

```python
from moris_cad.core import run_in_blender

run_in_blender("import bpy; result = {'n': len(bpy.data.objects) + args['k']}", {"k": 1})
```

The code reads `args` and stores a dictionary in `result`. If it fails, `BlenderError` carries
Blender's traceback.

| Backend | What it uses | Choose it with |
|---|---|---|
| `bpy` | Blender as a Python module, no window | default when `bpy` is installed |
| `socket` | a Blender window running the `mcp-for-blender` add-on | `MORIS_CAD_BLENDER=socket` |

The add-on runs any code it receives and has no password, so `core` only connects to localhost.
Set `DISABLE_TELEMETRY=true` for the add-on's own server.

### Moris

```python
from moris_cad.core import run_moris

run = run_moris("bracket.xml", "work", timeout=600)
run["status"], run["outputs"]
```

This copies the input and its geometry files to the work folder, runs Moris there, and writes
`moris.log` and `run.json`. A failed run is reported in the result and does not raise.
`MORIS_BIN` sets the executable, and `MORIS_DOCKER_IMAGE` runs it in a container.
