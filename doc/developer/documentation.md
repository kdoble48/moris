# Writing documentation

This site is built with [Sphinx](https://www.sphinx-doc.org). The prose pages are Markdown
([MyST](https://myst-parser.readthedocs.io)); the C++ API pages are generated from Doxygen
comments in the headers and rendered through [Breathe](https://breathe.readthedocs.io).

## Building the site

```bash
python3 -m venv ~/.venvs/moris-docs
~/.venvs/moris-docs/bin/pip install -r doc/requirements.txt
make -C doc html SPHINXBUILD=~/.venvs/moris-docs/bin/sphinx-build
```

Open `doc/_build/html/index.html`. The build needs `doxygen` on the `PATH`, or pass
`DOXYGEN=/path/to/doxygen`. CI pins Doxygen 1.12.0; other versions generally work, but because
warnings are errors, a different version can surface warnings CI does not.

| Target | What it does |
|---|---|
| `make -C doc html` | Doxygen (XML and HTML), then Sphinx; the Doxygen HTML is copied to `_build/html/doxygen/` |
| `make -C doc html-nodox` | Sphinx only — fast, for editing prose; API directives render as placeholders |
| `make -C doc lint` | spelling (codespell) and errors in the Python tools (ruff); a word that is a name goes into `doc/.codespellrc` |
| `make -C doc clean` | remove `doc/_build` |

The Sphinx step runs with warnings as errors, as CI does. `make -C doc html` then runs `doc/check_links.py`, which
stops at a link to a page, file or heading that is not in the built site. From a configured CMake tree,
`cmake --build build_opt --target docs` runs the same build when Sphinx and Doxygen are found.

## Publishing

Two workflows share the build script `doc/ci_build.sh`, which installs the pinned Doxygen and the
Python requirements and runs `make -C doc lint`, the tests in `doc/tests` and `make -C doc html`:

- `.github/workflows/docs.yml` builds the site as a check on every pull request that touches
  `doc/` or a header. It uses no action besides `actions/checkout`.
- `.github/workflows/docs-deploy.yml` builds and publishes the site to GitHub Pages. It runs
  once a week and on demand (`gh workflow run docs-deploy.yml --ref develop`). It needs Pages enabled with source "GitHub Actions" and the Pages actions
  on the repository's Actions allow-list.

## Style

The site is written for engineers who use MORIS and have not followed its development. Describe what a
feature does, when to use it, how to use it and what its limits are, as it works in the current version. Leave out
the history of a change, links to pull requests, and the machine a run used; give run times without it. Every figure
states what it shows, the case and the load, and labels its axes and color bars with quantity and unit.

## Adding a page

1. Write `doc/<section>/<page>.md`, starting with a single `#` title.
2. Add it to the `toctree` of the section's `index.md` (or, for a new section, to
   `doc/index.md`).
3. Link to other pages with `` {doc}`../user-guide/interlinks` `` and to headings with
   `[text](../user-guide/interlinks.md#heading-anchor)` (anchors are generated for `#` to
   `###` headings).

### Example pages

Every example under `projects/EXA` has a page at `doc/examples/exa/<category>/<Example>.md`, where
`<category>` is the first directory level (`optimization`, `structure`, `thermal`, `fluid`,
`mesh_generation`) and `<Example>` the example's directory name. A page opens with a summary
paragraph and the generated facts block,

````md
```{exa-summary} projects/EXA/structure/linear/Plane_Strain
```
````

which lists the decks, the ctest names, and the features detected in the deck source. It
continues with **Problem**, **Setup in MORIS** (one paragraph per configured module), **What the test checks**, **Run it** and, where needed, **Notes**; `doc/examples/exa/optimization/LevelSet_Boxbeam_NewIO.md` is the
reference. Every value on the page comes from the deck, its `example_test_case.cpp`, or its
`CMakeLists.txt`. `doc/tests/test_example_numbers.py` checks this for every number with a decimal point or a power of ten,
so a value that changes in the deck has to change on the page too. Write the formula of a calculated number into
`doc/examples/exa/numbers.yml`; the test calculates it again. Every new example needs such a page.

### Regenerating the example gallery

Each example page carries an interactive 3D scene of the example's own output, and the
{doc}`../examples/example-gallery` shows them as a card grid. The scenes are static vtk.js files
(`.vtksz`) shown in an iframe by trame-vtk's standalone `viewer.html`; no server runs anywhere. They
are generated locally — they need ParaView and a build tree in which the examples have been run — and
stored outside git, as the `gallery-assets` release asset that the docs workflows download.

```bash
# 1. run the examples in a build configured with MORIS_USE_EXAMPLES=ON
ctest --test-dir build_opt -R '<pattern>' --output-on-failure

# 2. export one scene per example (ParaView 6 pvpython; vendors trame-vtk into doc/gallery/_vendor)
python3 doc/gallery/build_gallery.py --build build_opt --out $MORIS_RUNS_DIR/docs_gallery

# 3. check the thumbnails in the output directory, then publish
python3 doc/gallery/build_gallery.py --build build_opt --out $MORIS_RUNS_DIR/docs_gallery --upload
```

#### Full-length runs for the gallery

The examples are regression tests: their optimizations stop after a few iterations. Decks that call
`exa::pick( <regression>, <showcase> )` (`projects/EXA/runner/EXA_Mode.hpp`) run to their full length
when `MORIS_EXA_MODE=showcase` is set; ctest never sets it. To render those runs instead of the
regression output:

```bash
# queue one full run per showcase-capable example, at low priority;
# each runs in $MORIS_RUNS_DIR/docs_gallery_runs/<Example>
python3 doc/gallery/build_gallery.py --build build_opt --queue-showcase

# after the jobs finish (each writes DONE), export as above: finished showcase runs replace the regression output
python3 doc/gallery/build_gallery.py --build build_opt --out $MORIS_RUNS_DIR/docs_gallery
```

The example pages say which kind of run each scene comes from.

| File | Role |
|---|---|
| `doc/gallery/gallery_select.py` | picks the file and field per example: a VIS result field, else the XTK integration mesh by phase, else a GEN field, else the bare mesh |
| `doc/gallery/export_scenes.py` | pvpython: renders the choice and writes `<id>.png`, `<id>-thumb-raw.png`, `<id>.vtksz`, `<id>.json`; for a series of three or more steps (an `.e-s.NNNN` optimization series, or a transient run) also one frame per step, up to 60, under one color range |
| `doc/gallery/scene_export.py` | serializes a render view with trame-vtk (partitioned-dataset and categorical-color workarounds) |
| `doc/gallery/build_gallery.py` | one pvpython process per example, thumbnails, the animated WebP from the frames, scene validation, `manifest.json`, zip, upload |
| `doc/gallery/overrides.json` | optional per-example choices and the declarative part of an attached view (below) |
| `doc/gallery/views/<Example>.py` | an attached view script: `def view(scene)` adjusting the default scene (below) |
| `doc/_ext/moris_gallery.py` | Sphinx: scenes on the example pages, the gallery cards, `viewer.html` |

#### Attaching a view to an example

The default scene is chosen automatically: the VIS result field of the last iteration on the bulk
phases only, outlined, straight down z in 2D and an isometric cutaway in 3D. To decide what an
example's page shows, attach a view in one or both of these places:

- **`doc/gallery/overrides.json`**, declarative, for the common adjustments. Keys: `file` (which
  output, or the stem of an `.e-s` series), `array`/`label`/`vector` (what to color by), `phases`
  (the element-block phases to show, overriding the bulk-phase detection), `interface` (`false`,
  or the level-set value of the contour), `edges` (`true` draws cells whatever their number,
  `false` never), `clip` (`{"normal": [0, 1, 0], "origin": [x, y, z], "invert": false, "crinkle": false}`),
  `threshold` (`{"array": "TEMP", "lower": 0, "upper": 1}`), `contour` (`{"array": "LVLSET", "values": [0]}`),
  `color_range` (`[lower, upper]`), `camera` (`{"azimuth": 30, "elevation": 15, "zoom": 1.2}` from
  the default, or `position`/`focal`/`up`/`parallel` outright), `caption` (appended to the page
  caption), `no_animation`, `skip`. Keys starting with `_` are notes. Unknown keys are reported
  when the gallery is built.
- **`doc/gallery/views/<Example>.py`** (or `gallery_view.py` next to the deck), a pvpython script
  with `def view(scene)`, run after the declarative keys. `scene` holds the displayed `source` and
  its `rep`, the `view`, the `reader`, `bounds`, `three_d`, `times` and `phases`, and offers
  `clip()`, `threshold()` (both act on the cells, extract the surface in 3D and re-centre the
  camera), `contour()`, `color_by()`, `color_blocks()`, `color_range()`, `edges()`, `camera()`,
  `reset_camera()`, `replace(filter)` for any other ParaView filter, `caption()` and `note()`.
  `paraview.simple` is available as usual. Example: `doc/gallery/views/Voxel_Grain_Structure.py`
  cuts the cube open and colors the cut face by grain.

Both apply to the still image, the interactive scene and every animation frame alike.

#### ParaView bundles

Each exported scene also comes as `<Example>-paraview.zip`: the output file the scene is rendered
from (the last iteration only), the ParaView state of the view and an `open.py` that loads it
(`pvpython open.py`, or `File > Load State` in ParaView, pointed at the unpacked folder). The
zips are uploaded as release assets next to the gallery archive, not packed into it, so the site
stays small; the example page links the bundle with its size. Examples whose output file exceeds
12 MB (`PARAVIEW_MAX_BYTES` in `export_scenes.py`) get a note instead of a bundle.

`build_gallery.py` uses the `pvpython` of ParaView 6, from a Windows installation under WSL if there is one and
otherwise from the `PATH` (`--pvpython` overrides). To preview without uploading, unzip the archive into
`doc/_static/gallery/` and build the site; CI downloads the release instead
(`MORIS_DOCS_GALLERY=download bash doc/ci_build.sh` does the same locally). Each upload changes the
manifest's timestamp, which the pages append to the asset URLs, so browsers and the GitHub Pages
cache load the new scenes without renamed files.

## Documenting C++ code

Doxygen reads every header under `projects/*/src`. Comments in Javadoc style appear in the API
reference; the first sentence is the brief description:

```cpp
/**
 * Computes the residual of the linear elastic bulk weak form.
 *
 * Assembles the internal-force contribution of the current integration cell into the
 * leader residual, using the constitutive model registered as "ElastLinIso".
 *
 * @param aWStar  integration weight times the Jacobian determinant
 */
void compute_residual( real aWStar ) override;
```

Use `//!` for one-line member comments. Formulas go in `\f$ … \f$` (inline) or `\f[ … \f]`
(display) and render with MathJax.

To feature a class on a curated API page, add a Breathe directive to the page under `doc/api/`:

````md
```{doxygenclass} moris::fem::IWG
:members: compute_residual, compute_jacobian
```
````

The fully qualified name must match Doxygen's; search
`doc/_build/doxygen/xml/index.xml` when unsure.
