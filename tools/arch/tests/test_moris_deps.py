#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
"""Tests for moris_deps.py.  Run with:  python3 -m unittest discover tools/arch/tests"""

import contextlib
import io
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import moris_deps as md  # noqa: E402

REPO = HERE.parents[2]

LAYERS = {"layers": [
    {"name": "low", "modules": ["COR", "LINALG"]},
    {"name": "mesh", "modules": ["MTK", "HMR"]},
    {"name": "geo", "modules": ["GEN", "XTK"]},
    {"name": "fem", "modules": ["INT"]},
    {"name": "apps", "modules": ["MAIN"]},
]}


def write(root, rel, text):
    path = Path(root) / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def run(argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = md.main(argv)
    return code, out.getvalue()


class FakeTree(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        r = self.tmp
        write(r, "projects/MRS/COR/src/core.hpp", "#include <vector>\n")
        write(r, "projects/LINALG/src/cl_Matrix.hpp", '#include "core.hpp"\n#include <armadillo>\n')
        write(r, "projects/MTK/src/mesh/cl_MTK_Mesh.hpp", '#include "cl_Matrix.hpp"\n')
        write(r, "projects/MTK/src/mesh/cl_MTK_Mesh.cpp",
              '#include "cl_MTK_Mesh.hpp"\n#include "cl_HMR_Mesh.hpp"\n#include <Epetra_Map.h>\n')
        write(r, "projects/HMR/src/cl_HMR_Mesh.hpp", '#include "cl_MTK_Mesh.hpp"\n')
        write(r, "projects/GEN/src/ADV/cl_GEN_Field.hpp",
              '#include "cl_MTK_Mesh.hpp"\n// #include "cl_FEM_Old.hpp"\n/* #include "cl_FEM_Old.hpp" */\n'
              '#ifdef MORIS_HAVE_X\n#include "cl_FEM_Set.hpp"\n#endif\n')
        write(r, "projects/GEN/test/ut_GEN.cpp", '#include "cl_FEM_Set.hpp"\n#include "catch.hpp"\n')
        write(r, "projects/FEM/INT/src/CORE/cl_FEM_Set.hpp", '#include "cl_MTK_Mesh.hpp"\n')
        write(r, "projects/FEM/INT/src/CORE/cl_FEM_Old.hpp", "\n")
        write(r, "projects/XTK/include/catch.hpp", "\n")
        write(r, "projects/mains/meshgen_main.cpp", '#include "cl_GEN_Field.hpp"\n')
        self.layers = Path(r) / "layers.json"
        cfg = dict(LAYERS, meshgen={"roots": ["projects/mains/meshgen_main.cpp"], "forbidden": ["INT"]})
        self.layers.write_text(json.dumps(cfg))
        self.baseline = Path(r) / "baseline.json"
        self.repo = md.Repo(Path(r))

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def graph(self):
        modules, edges = self.repo.module_graph()
        return {(md.s(a), md.s(b)): len(v) for a in edges for b, v in edges[a].items()}

    def test_modules_and_nested_roots(self):
        self.assertEqual(self.repo.files["projects/FEM/INT/src/CORE/cl_FEM_Set.hpp"].module, "FEM/INT")
        self.assertEqual(self.repo.files["projects/MRS/COR/src/core.hpp"].module, "MRS/COR")
        self.assertEqual(self.repo.files["projects/GEN/test/ut_GEN.cpp"].kind, "test")

    def test_edges_ignore_comments_and_tests(self):
        g = self.graph()
        self.assertEqual(g[("MTK", "HMR")], 1)
        self.assertEqual(g[("HMR", "MTK")], 1)
        # only the #ifdef-guarded include counts; commented ones and the test do not
        self.assertEqual(g[("GEN", "INT")], 1)
        inc = [i for i in self.repo.files["projects/GEN/src/ADV/cl_GEN_Field.hpp"].includes if i.name == "cl_FEM_Set.hpp"][0]
        self.assertEqual(inc.guard, "ifdef MORIS_HAVE_X")

    def test_bundled_catch_is_external(self):
        self.assertNotIn(("GEN", "XTK"), self.graph())
        modules, edges = self.repo.module_graph(("src", "test"))
        self.assertNotIn("XTK", {md.s(b) for b in edges["GEN"]})

    def test_cycles(self):
        modules, edges = self.repo.module_graph()
        comps = md.cyclic_components(modules, edges)
        self.assertEqual([[md.s(m) for m in c] for c in comps], [["HMR", "MTK"]])
        self.assertEqual([(md.s(a), md.s(b)) for a, b, _, _ in md.two_cycles(edges)], [("HMR", "MTK")])

    def test_layer_violations(self):
        modules, edges = self.repo.module_graph()
        _, rank = md.load_layers(self.layers)
        viol, unknown = md.layer_violations(modules, edges, rank)
        self.assertEqual([(md.s(a), md.s(b)) for a, b in viol], [("GEN", "INT")])
        self.assertEqual(unknown, [])

    def test_third_party_classification(self):
        self.assertEqual(md.classify_external("armadillo"), "Armadillo")
        self.assertEqual(md.classify_external("Epetra_Map.h"), "Trilinos")
        self.assertEqual(md.classify_external("stk_io/StkMeshIoBroker.hpp"), "Trilinos STK")
        self.assertEqual(md.classify_external("boost/algorithm/string.hpp"), "Boost")
        self.assertIsNone(md.classify_external("vector"))

    def test_closure_stops_and_reports_blocked(self):
        blocked = []
        files = md.file_closure(self.repo, ["projects/mains/meshgen_main.cpp"], True, {"FEM/INT"}, blocked)
        self.assertIn("projects/MTK/src/mesh/cl_MTK_Mesh.cpp", files)      # the .cpp is paired with its header
        self.assertIn("projects/HMR/src/cl_HMR_Mesh.hpp", files)
        self.assertFalse([f for f in files if "/FEM/" in f])
        self.assertEqual([(i.src, i.name) for i in blocked],
                         [("projects/GEN/src/ADV/cl_GEN_Field.hpp", "cl_FEM_Set.hpp")])

    def check(self, *extra):
        return run(["--root", self.tmp, "check", "--layers", str(self.layers), "--baseline", str(self.baseline), *extra])

    def test_check_passes_then_fails_on_new_cycle(self):
        self.assertEqual(self.check("--update")[0], 0)
        self.assertEqual(self.check()[0], 0)
        # LINALG starts to include MTK: a new cycle and an upward edge
        write(self.tmp, "projects/LINALG/src/fn_bad.hpp", '#include "cl_MTK_Mesh.hpp"\n')
        code, out = self.check()
        self.assertEqual(code, 1)
        self.assertIn("LINALG -> MTK", out)
        self.assertIn("projects/LINALG/src/fn_bad.hpp:1", out)
        self.assertIn("new or larger cycle group", out)

    def test_check_fails_when_meshgen_needs_more(self):
        self.assertEqual(self.check("--update")[0], 0)
        write(self.tmp, "projects/HMR/src/cl_HMR_Extra.hpp", '#include "cl_FEM_Set.hpp"\n')
        write(self.tmp, "projects/HMR/src/cl_HMR_Mesh.hpp", '#include "cl_MTK_Mesh.hpp"\n#include "cl_HMR_Extra.hpp"\n')
        code, out = self.check()
        self.assertEqual(code, 1)
        self.assertIn("moris_meshgen", out)
        self.assertIn("cl_HMR_Extra.hpp -> cl_FEM_Set.hpp", out)

    def test_check_reports_improvements(self):
        self.assertEqual(self.check("--update")[0], 0)
        write(self.tmp, "projects/MTK/src/mesh/cl_MTK_Mesh.cpp", '#include "cl_MTK_Mesh.hpp"\n')
        code, out = self.check()
        self.assertEqual(code, 0)
        self.assertIn("MTK -> HMR", out)
        self.assertEqual(self.check("--strict")[0], 1)


class RealTree(unittest.TestCase):
    """The checked-in baseline must match the checked-in sources."""

    def test_check_passes_on_repository(self):
        code, out = run(["--root", str(REPO), "check", "--strict"])
        self.assertEqual(code, 0, out)

    def test_wrk_and_geometry_modules_are_not_in_a_cycle(self):
        repo = md.Repo(REPO)
        modules, edges = repo.module_graph()
        cyclic = {md.s(m) for c in md.cyclic_components(modules, edges) for m in c}
        for module in ("WRK", "XTK", "GEN", "SDF", "MIG", "OPT"):
            self.assertNotIn(module, cyclic)

    def test_build_options_configure_what_they_link(self):
        code, out = run(["--root", str(REPO), "cmake", "--strict"])
        self.assertEqual(code, 0, out)


if __name__ == "__main__":
    unittest.main()
