#!/usr/bin/env python3
#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
"""Map #include dependencies between MORIS modules without building MORIS.

The script reads every source file below ``projects/``, resolves each
``#include`` to the file it names, and aggregates the result to a graph of
modules.  A module is one CMake library: ``HMR``, ``XTK``, ``MTK`` ... and the
nested ones ``MRS/IOS``, ``FEM/INT``, ``SOL/DLA``, ``GEN/SDF``, ``MTK/MAP`` and
so on (see ``MODULE_ROOTS``).

Sub-commands
------------
map      print or write the module graph (text, JSON, Graphviz dot, Markdown)
cycles   list every cycle (strongly connected component) with the includes
         that cause it and the cheapest edges to cut
layers   compare the graph with the target layers in ``layers.json``
check    fail (exit code 1) when a new cycle edge or a new layer violation
         appears that is not recorded in ``baseline.json``
closure  list what a set of root modules or files pulls in, including
         third-party libraries
cmake    compare the include graph with share/cmake/dependencies/*_Depends.cmake

Everything runs on the Python standard library and takes a few seconds.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

SOURCE_SUFFIXES = {".hpp", ".cpp", ".h", ".tpp", ".hh", ".cc", ".cxx", ".c"}
HEADER_SUFFIXES = {".hpp", ".h", ".tpp", ".hh"}

# Directories (relative to projects/) that are one CMake library each.  The
# longest matching prefix wins, so GEN/SDF is its own module and the rest of
# GEN is "GEN".
MODULE_ROOTS = [
    "ALG",
    "COM",
    "FEM/INT",
    "FEM/MDL",
    "FEM/MSI",
    "FEM/VIS",
    "GEN",
    "GEN/SDF",
    "GUI",
    "HMR",
    "LINALG",
    "MIG",
    "MOD",
    "MRS/ASR",
    "MRS/CHR",
    "MRS/CNT",
    "MRS/COR",
    "MRS/EXC",
    "MRS/IOS",
    "MTK",
    "MTK/MAP",
    "OPT",
    "PYBIND",
    "PRM",
    "PRM/ENM",
    "SOL/DLA",
    "SOL/NLA",
    "SOL/SOL_CORE",
    "SOL/TSA",
    "TOL",
    "WRK",
    "XTK",
    "mains",
    "EXA",
]

# Short names used in reports: the last path component, as CMake does.
SHORT = {m: m.split("/")[-1] for m in MODULE_ROOTS}
SHORT["mains"] = "MAIN"

# Parts of a module tree.  Only "src" defines the library's dependencies; the
# others are reported on request.
KIND_DIRS = {"test": "test", "tutorials": "tutorial", "tutorial": "tutorial", "doc": "doc"}

INCLUDE_RE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*([<"])([^>"]+)[>"]', re.M)
BLOCK_COMMENT_RE = re.compile(r"/\*.*?\*/", re.S)
PP_RE = re.compile(r"^[ \t]*#[ \t]*(if|ifdef|ifndef|elif|else|endif)\b(.*)$")

# Third-party libraries recognised by include name.  First match wins.
TPL_PATTERNS = [
    ("ArborX", r"^ArborX"),
    ("Kokkos (Trilinos)", r"^Kokkos"),
    ("Trilinos", r"^(Teuchos|Epetra|EpetraExt|Tpetra|Thyra|Amesos2?|AztecOO|Belos|Ifpack2?|ML_|ml_|MueLu|Xpetra|Zoltan2?|zoltan|Isorropia|NOX|LOCA|Anasazi|Stratimikos|Rythmos|Sacado|Intrepid2?|Shards|Galeri|Trilinos|BelosEpetra|Ifpack_|Amesos_|Aztec|ROL_|Stokhos|Piro|Phalanx|Panzer|Tempus|Komplex)"),
    ("Trilinos STK", r"^(stk_|Ioss_|Ionit_|init/Ionit|Ioss)"),
    ("Exodus/NetCDF (Trilinos SEACAS)", r"^(exodusII|netcdf|ne_nemesisI|exodusII_par)"),
    ("PETSc", r"^petsc"),
    ("SLEPc", r"^slepc"),
    ("HDF5", r"^(hdf5|H5)"),
    ("MPI", r"^mpi\.h$"),
    ("Boost", r"^boost/"),
    ("Armadillo", r"^armadillo"),
    ("Eigen", r"^(Eigen/|unsupported/Eigen)"),
    ("SuperLU", r"^(slu_|superlu)"),
    ("ARPACK", r"^arpack"),
    ("MKL", r"^mkl"),
    ("GCMMA", r"^(gcmma|mma|GCMMA)"),
    ("SNOPT", r"^snopt"),
    ("L-BFGS-B", r"^lbfgs"),
    ("gperftools", r"^gperftools"),
    ("OpenMP", r"^omp\.h$"),
    ("Qt", r"^Q[A-Z]"),
    ("Catch (bundled)", r"^catch\.hpp$"),
    ("dlfcn (libdl)", r"^dlfcn\.h$"),
]
TPL_PATTERNS = [(name, re.compile(rx)) for name, rx in TPL_PATTERNS]

# Third-party headers that are checked in below projects/.  They are treated as
# external, otherwise every user of Catch would appear to depend on XTK.
BUNDLED = {"catch.hpp"}

# Standard headers are recognised as "no dot, or a known C/POSIX header".
C_POSIX = {
    "assert.h", "ctype.h", "errno.h", "float.h", "limits.h", "locale.h", "math.h", "setjmp.h",
    "signal.h", "stdarg.h", "stddef.h", "stdio.h", "stdlib.h", "string.h", "time.h", "stdint.h",
    "unistd.h", "execinfo.h", "cxxabi.h", "inttypes.h", "sys/stat.h", "sys/types.h", "sys/time.h",
    "sys/resource.h", "sys/wait.h", "sys/mman.h", "fcntl.h", "dirent.h", "pthread.h", "malloc.h",
    "fenv.h", "complex.h", "wchar.h", "stdbool.h", "libgen.h", "strings.h", "sys/sysinfo.h",
    "sys/utsname.h", "sys/ioctl.h", "termios.h", "memory.h", "values.h", "ext/stdio_filebuf.h",
}


@dataclass
class Include:
    src: str                 # including file, relative to the repository root
    line: int
    name: str                # text between the quotes or angle brackets
    target: str | None       # resolved file, relative to the repository root
    guard: str = ""          # innermost enclosing #if condition, if any
    how: str = ""            # "relative", "unique", "same-module", "ambiguous", "external"


@dataclass
class SourceFile:
    path: str
    module: str
    kind: str                # src, test, tutorial, doc, other
    includes: list[Include] = field(default_factory=list)


def module_of(rel_to_projects: str) -> str | None:
    best = None
    for root in MODULE_ROOTS:
        if rel_to_projects == root or rel_to_projects.startswith(root + "/"):
            if best is None or len(root) > len(best):
                best = root
    return best


def kind_of(rel_to_projects: str, module: str) -> str:
    rest = rel_to_projects[len(module) + 1:].split("/")
    if module in ("EXA",):
        return "example"
    if module == "mains":
        return "src"
    head = rest[0] if rest else ""
    if head in ("src", "include"):
        return "src"
    return KIND_DIRS.get(head, "other")


def strip_comments(text: str) -> str:
    # Keep line numbers: replace block comments by the same number of newlines.
    def repl(m):
        return "\n" * m.group(0).count("\n")

    text = BLOCK_COMMENT_RE.sub(repl, text)
    out = []
    for line in text.split("\n"):
        stripped = line.lstrip()
        if stripped.startswith("//"):
            out.append("")
        else:
            out.append(line)
    return "\n".join(out)


def parse_includes(text: str) -> list[tuple[int, str, str, str]]:
    """Return (line, quote, name, guard) for each active #include line."""
    text = strip_comments(text)
    result = []
    stack: list[str] = []
    for number, line in enumerate(text.split("\n"), 1):
        if "#" not in line:
            continue
        m = PP_RE.match(line)
        if m:
            word, rest = m.group(1), m.group(2).strip()
            if word in ("if", "ifdef", "ifndef"):
                stack.append((word + " " + rest).strip())
            elif word in ("elif", "else"):
                if stack:
                    stack[-1] = "else of " + stack[-1] if word == "else" else "elif " + rest
            elif word == "endif":
                if stack:
                    stack.pop()
            continue
        m = INCLUDE_RE.match(line)
        if m:
            # The include guard of a header is not a meaningful condition.
            guards = [g for g in stack if not re.match(r"ifndef\s+\S*(_HPP|_H|_HPP_|_H_|_TPP_?)\s*$", g, re.I)]
            if any(g.strip() in ("if 0", "if 0 ") for g in guards):
                continue
            result.append((number, m.group(1), m.group(2).strip(), guards[-1] if guards else ""))
    return result


class Repo:
    def __init__(self, root: Path):
        self.root = root
        self.projects = root / "projects"
        self.files: dict[str, SourceFile] = {}
        self.by_name: dict[str, list[str]] = defaultdict(list)
        self.external: dict[str, list[Include]] = defaultdict(list)
        self.ambiguous: list[Include] = []
        self._scan()
        self._resolve()

    # ------------------------------------------------------------------
    def _scan(self):
        for dirpath, dirnames, filenames in os.walk(self.projects):
            dirnames[:] = [d for d in dirnames if d not in ("CMakeFiles", ".git")]
            for name in filenames:
                if os.path.splitext(name)[1] not in SOURCE_SUFFIXES:
                    continue
                full = Path(dirpath) / name
                rel_p = full.relative_to(self.projects).as_posix()
                module = module_of(rel_p)
                if module is None:
                    continue
                rel = full.relative_to(self.root).as_posix()
                self.files[rel] = SourceFile(rel, module, kind_of(rel_p, module))
                self.by_name[name].append(rel)

    def _resolve(self):
        for rel, sf in self.files.items():
            try:
                text = (self.root / rel).read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            for line, quote, name, guard in parse_includes(text):
                inc = Include(rel, line, name, None, guard)
                inc.target, inc.how = self._lookup(sf, name, quote)
                sf.includes.append(inc)
                if inc.target is None:
                    self.external[name].append(inc)
                if inc.how == "ambiguous":
                    self.ambiguous.append(inc)

    def _lookup(self, sf: SourceFile, name: str, quote: str):
        if os.path.basename(name) in BUNDLED:
            return None, "external"
        # 1. relative to the including file, as the compiler does for "..."
        here = os.path.dirname(sf.path)
        cand = os.path.normpath(os.path.join(here, name)).replace(os.sep, "/")
        if quote == '"' and cand in self.files:
            return cand, "relative"
        # 2. by path suffix among all MORIS files (include dirs are flat lists
        #    of src folders, so the basename is what identifies the file)
        base = os.path.basename(name)
        cands = self.by_name.get(base, [])
        if "/" in name:
            tail = "/" + os.path.normpath(name).replace(os.sep, "/").lstrip("./")
            narrowed = [c for c in cands if c.endswith(tail)]
            cands = narrowed or cands
        if not cands:
            return None, "external"
        if len(cands) == 1:
            return cands[0], "unique"
        # prefer library sources over tests/tutorials, then the same module
        src_cands = [c for c in cands if self.files[c].kind == "src"]
        if len(src_cands) == 1 and sf.kind == "src":
            return src_cands[0], "unique"
        same = [c for c in cands if self.files[c].module == sf.module]
        if len(same) >= 1:
            same.sort(key=lambda c: (self.files[c].kind != sf.kind, len(c)))
            return same[0], "same-module"
        pool = src_cands or cands
        return sorted(pool)[0], "ambiguous"

    # ------------------------------------------------------------------
    def module_graph(self, kinds=("src",), with_guarded=True):
        """edges[a][b] = list of Include from module a to module b (a != b)."""
        edges: dict[str, dict[str, list[Include]]] = defaultdict(lambda: defaultdict(list))
        modules = set()
        for sf in self.files.values():
            if sf.kind not in kinds:
                continue
            modules.add(sf.module)
            for inc in sf.includes:
                if inc.target is None:
                    continue
                if not with_guarded and inc.guard:
                    continue
                tgt = self.files[inc.target]
                if tgt.module != sf.module:
                    edges[sf.module][tgt.module].append(inc)
                    modules.add(tgt.module)
        return modules, edges


# ----------------------------------------------------------------------
# graph helpers

def tarjan_scc(nodes, succ):
    """Strongly connected components, iterative Tarjan."""
    index = {}
    low = {}
    on = set()
    stack = []
    out = []
    counter = [0]
    for start in sorted(nodes):
        if start in index:
            continue
        work = [(start, iter(sorted(succ(start))))]
        index[start] = low[start] = counter[0]
        counter[0] += 1
        stack.append(start)
        on.add(start)
        while work:
            node, it = work[-1]
            advanced = False
            for nxt in it:
                if nxt not in index:
                    index[nxt] = low[nxt] = counter[0]
                    counter[0] += 1
                    stack.append(nxt)
                    on.add(nxt)
                    work.append((nxt, iter(sorted(succ(nxt)))))
                    advanced = True
                    break
                elif nxt in on:
                    low[node] = min(low[node], index[nxt])
            if advanced:
                continue
            work.pop()
            if work:
                parent = work[-1][0]
                low[parent] = min(low[parent], low[node])
            if low[node] == index[node]:
                comp = []
                while True:
                    w = stack.pop()
                    on.discard(w)
                    comp.append(w)
                    if w == node:
                        break
                out.append(sorted(comp))
    return out


def cyclic_components(modules, edges):
    comps = tarjan_scc(modules, lambda n: edges.get(n, {}).keys())
    return sorted([c for c in comps if len(c) > 1], key=lambda c: (-len(c), c))


def two_cycles(edges):
    """Pairs of modules that include each other, with include counts."""
    pairs = []
    for a in sorted(edges):
        for b in sorted(edges[a]):
            if a < b and a in edges.get(b, {}):
                pairs.append((a, b, len(edges[a][b]), len(edges[b][a])))
    return pairs


def feedback_edges(comp, edges):
    """Greedy minimum feedback arc set inside one component.

    Weight of an edge is the number of #include lines that realise it, which
    is a fair first estimate of the work needed to cut it.  The heuristic is
    Eades-Lin-Smyth ordering; the edges that point backwards in the ordering
    are the suggested cuts.
    """
    nodes = set(comp)
    w = {(a, b): len(edges[a][b]) for a in comp for b in edges.get(a, {}) if b in nodes}
    remaining = set(nodes)
    left, right = [], []
    while remaining:
        changed = True
        while changed:
            changed = False
            for n in sorted(remaining):
                outw = sum(w.get((n, m), 0) for m in remaining if m != n)
                inw = sum(w.get((m, n), 0) for m in remaining if m != n)
                if outw == 0:
                    right.insert(0, n)
                    remaining.discard(n)
                    changed = True
                elif inw == 0:
                    left.append(n)
                    remaining.discard(n)
                    changed = True
        if remaining:
            best = max(sorted(remaining), key=lambda n: sum(w.get((n, m), 0) for m in remaining) - sum(w.get((m, n), 0) for m in remaining))
            left.append(best)
            remaining.discard(best)
    order = left + right            # dependants first, providers last
    pos = {n: i for i, n in enumerate(order)}
    back = sorted(((a, b) for (a, b) in w if pos[a] > pos[b]), key=lambda e: (w[e], e))
    return order, back


def s(module):
    return SHORT.get(module, module)


def classify_external(name):
    if name == "armadillo":
        return "Armadillo"
    if name in C_POSIX or ("." not in name and "/" not in name):
        return None
    for lib, rx in TPL_PATTERNS:
        if rx.search(name):
            return lib
    return "unrecognised"


# ----------------------------------------------------------------------
# layers and baseline

def load_layers(path: Path):
    data = json.loads(path.read_text())
    rank = {}
    for i, layer in enumerate(data["layers"]):
        for m in layer["modules"]:
            rank[m] = i
    return data, rank


def layer_violations(modules, edges, rank):
    """Edges that go from a lower layer up to a higher one."""
    viol = []
    unknown = sorted(m for m in modules if s(m) not in rank)
    for a in sorted(edges):
        for b in sorted(edges[a]):
            ra, rb = rank.get(s(a)), rank.get(s(b))
            if ra is None or rb is None:
                continue
            if rb > ra:
                viol.append((a, b))
    return viol, unknown


def edge_key(a, b):
    return f"{s(a)} -> {s(b)}"


def current_state(repo: Repo, layers_path: Path):
    modules, edges = repo.module_graph()
    comps = cyclic_components(modules, edges)
    cycle_edges = {}
    for comp in comps:
        inside = set(comp)
        for a in comp:
            for b in edges.get(a, {}):
                if b in inside:
                    cycle_edges[edge_key(a, b)] = len(edges[a][b])
    data, rank = load_layers(layers_path)
    viol, unknown = layer_violations(modules, edges, rank)
    upward = {edge_key(a, b): len(edges[a][b]) for a, b in viol}
    # geometry-only target: includes that lead from its file closure into the
    # modules it must not need
    slim = {}
    cfg = data.get("meshgen")
    if cfg:
        roots = [r for r in cfg["roots"] if r in repo.files]
        stop = {m for m in modules if s(m) in set(cfg["forbidden"])}
        blocked = []
        file_closure(repo, roots, True, stop, blocked)
        for inc in blocked:
            slim[f"{inc.src} -> {os.path.basename(inc.name)}"] = s(repo.files[inc.target].module)
    return {
        "meshgen_blocked_includes": dict(sorted(slim.items())),
        "cycles": [[s(m) for m in c] for c in comps],
        "cycle_edges": dict(sorted(cycle_edges.items())),
        "upward_edges": dict(sorted(upward.items())),
        "unknown_modules": [s(m) for m in unknown],
    }


# ----------------------------------------------------------------------
# commands

def cmd_map(repo, args):
    kinds = ("src", "test", "tutorial") if args.with_tests else ("src",)
    modules, edges = repo.module_graph(kinds)
    if args.format == "json":
        data = {
            "modules": sorted(s(m) for m in modules),
            "edges": [
                {"from": s(a), "to": s(b), "includes": len(edges[a][b]),
                 "files": sorted({i.src for i in edges[a][b]})}
                for a in sorted(edges) for b in sorted(edges[a])
            ],
        }
        text = json.dumps(data, indent=1)
    elif args.format == "dot":
        comps = cyclic_components(modules, edges)
        in_cycle = {m for c in comps for m in c}
        lines = ["digraph moris {", "  rankdir=BT; node [shape=box, fontname=Helvetica];"]
        for m in sorted(modules):
            colour = ' style=filled fillcolor="#ffd9d9"' if m in in_cycle else ""
            lines.append(f'  "{s(m)}" [label="{s(m)}"{colour}];')
        for a in sorted(edges):
            for b in sorted(edges[a]):
                n = len(edges[a][b])
                back = a in edges.get(b, {})
                attr = f'label="{n}"' + (' color="red"' if back else "")
                lines.append(f'  "{s(a)}" -> "{s(b)}" [{attr}];')
        lines.append("}")
        text = "\n".join(lines)
    else:
        lines = [f"{len(modules)} modules, {sum(len(v) for v in edges.values())} module edges, "
                 f"{sum(len(i) for v in edges.values() for i in v.values())} cross-module includes"]
        for a in sorted(edges, key=s):
            deps = ", ".join(f"{s(b)}({len(edges[a][b])})" for b in sorted(edges[a], key=s))
            lines.append(f"{s(a):9s} -> {deps}")
        text = "\n".join(lines)
    emit(text, args.output)
    return 0


def describe_edge(edges, a, b, limit):
    incs = sorted(edges[a][b], key=lambda i: (i.src, i.line))
    files = defaultdict(list)
    for i in incs:
        files[i.src].append(i)
    lines = [f"  {s(a)} -> {s(b)}: {len(incs)} includes in {len(files)} files"]
    for n, (src, lst) in enumerate(sorted(files.items())):
        if limit and n >= limit:
            lines.append(f"      ... and {len(files) - limit} more files")
            break
        names = ", ".join(sorted({os.path.basename(i.name) + (" [#" + i.guard + "]" if i.guard else "") for i in lst}))
        lines.append(f"      {src}:{lst[0].line}  includes {names}")
    return lines


def cmd_cycles(repo, args):
    modules, edges = repo.module_graph()
    comps = cyclic_components(modules, edges)
    lines = []
    if not comps:
        lines.append("No cycles between modules.")
    for n, comp in enumerate(comps, 1):
        lines.append(f"Cycle group {n}: {len(comp)} modules: {', '.join(s(m) for m in comp)}")
        order, back = feedback_edges(comp, edges)
        lines.append("  suggested order (top depends on bottom): " + " > ".join(s(m) for m in order))
        total = sum(len(edges[a][b]) for a, b in back)
        lines.append(f"  suggested cuts: {len(back)} edges, {total} include lines")
        for a, b in back:
            lines.extend("  " + l for l in describe_edge(edges, a, b, args.limit))
        lines.append("")
    pairs = two_cycles(edges)
    lines.append(f"Direct two-way pairs: {len(pairs)}")
    for a, b, ab, ba in pairs:
        lines.append(f"  {s(a)} <-> {s(b)}: {ab} includes one way, {ba} the other")
    if args.edge:
        lines.append("")
        for spec in args.edge:
            a, b = [x.strip() for x in spec.split("->")]
            fa = next((m for m in modules if s(m) == a), None)
            fb = next((m for m in modules if s(m) == b), None)
            if fa and fb and fb in edges.get(fa, {}):
                lines.extend(describe_edge(edges, fa, fb, 0))
            else:
                lines.append(f"  {a} -> {b}: no includes")
    emit("\n".join(lines), args.output)
    return 0


def cmd_layers(repo, args):
    modules, edges = repo.module_graph()
    data, rank = load_layers(Path(args.layers))
    viol, unknown = layer_violations(modules, edges, rank)
    lines = ["Target layers (a module may include its own layer and the layers below it):"]
    for i, layer in reversed(list(enumerate(data["layers"]))):
        lines.append(f"  {i}  {layer['name']:12s} {', '.join(layer['modules'])}")
    lines.append("")
    total = sum(len(edges[a][b]) for a, b in viol)
    lines.append(f"Upward edges: {len(viol)} module edges, {total} include lines")
    for a, b in sorted(viol, key=lambda e: len(edges[e[0]][e[1]])):
        lines.extend(describe_edge(edges, a, b, args.limit))
    same = []
    for comp in cyclic_components(modules, edges):
        by_layer = defaultdict(list)
        for m in comp:
            by_layer[rank.get(s(m))].append(s(m))
        same.extend(v for k, v in by_layer.items() if len(v) > 1)
    if unknown:
        lines.append("Modules without a layer: " + ", ".join(s(m) for m in unknown))
    emit("\n".join(lines), args.output)
    return 0


def cmd_check(repo, args):
    state = current_state(repo, Path(args.layers))
    base_path = Path(args.baseline)
    if args.update:
        base_path.write_text(json.dumps(state, indent=1) + "\n")
        print(f"baseline written: {base_path}")
        return 0
    base = json.loads(base_path.read_text())
    problems, fixed = [], []
    for key, label in (("cycle_edges", "new include edge inside a cycle"),
                       ("upward_edges", "new include from a lower layer to a higher one")):
        for edge, count in state[key].items():
            if edge not in base.get(key, {}):
                problems.append(f"{label}: {edge} ({count} include lines)")
        for edge in base.get(key, {}):
            if edge not in state[key]:
                fixed.append(f"{key[:-6]} edge removed: {edge}")
    for inc, mod in state["meshgen_blocked_includes"].items():
        if inc not in base.get("meshgen_blocked_includes", {}):
            problems.append(f"the geometry-only target (moris_meshgen) newly needs {mod}: {inc}")
    for inc in base.get("meshgen_blocked_includes", {}):
        if inc not in state["meshgen_blocked_includes"]:
            fixed.append(f"moris_meshgen no longer needs: {inc}")
    base_cycles = {frozenset(c) for c in base.get("cycles", [])}
    for comp in state["cycles"]:
        if not any(set(comp) <= b for b in base_cycles):
            problems.append("new or larger cycle group: " + ", ".join(comp))
    for m in state["unknown_modules"]:
        problems.append(f"module without a layer in layers.json: {m}")
    modules, edges = repo.module_graph()
    if problems:
        print("Module boundary check FAILED")
        for p in problems:
            print("  " + p)
            m = re.search(r": (\S+) -> (\S+) \(", p)
            if m:
                fa = next(x for x in modules if s(x) == m.group(1))
                fb = next(x for x in modules if s(x) == m.group(2))
                for line in describe_edge(edges, fa, fb, 5)[1:]:
                    print("  " + line)
        print("Remove the include, or move the shared declaration to a lower module.")
        print("If the new dependency is intended, record it with: check --update")
        return 1
    print(f"Module boundary check passed: {len(state['cycles'])} known cycle groups, "
          f"{len(state['cycle_edges'])} known cycle edges, {len(state['upward_edges'])} known upward edges, "
          f"{len(state['meshgen_blocked_includes'])} includes left between moris_meshgen and a slim build.")
    if fixed:
        print("Improvements not yet recorded in the baseline (run check --update):")
        for f in fixed:
            print("  " + f)
        if args.strict:
            return 1
    return 0


def file_closure(repo, roots, pair_sources=True, stop_modules=(), blocked=None):
    """Transitive include closure of files.  With pair_sources, a header that
    is reached also pulls in the .cpp of the same name, which approximates
    what must be compiled and linked."""
    seen = set()
    todo = list(roots)
    while todo:
        f = todo.pop()
        if f in seen or f not in repo.files:
            continue
        sf = repo.files[f]
        if sf.module in stop_modules:
            continue
        seen.add(f)
        for inc in sf.includes:
            if inc.target:
                if blocked is not None and repo.files[inc.target].module in stop_modules:
                    blocked.append(inc)
                todo.append(inc.target)
        if pair_sources and os.path.splitext(f)[1] in HEADER_SUFFIXES:
            stem = os.path.splitext(f)[0]
            for ext in (".cpp", ".tpp"):
                if stem + ext in repo.files:
                    todo.append(stem + ext)
    return seen


def cmd_closure(repo, args):
    modules, edges = repo.module_graph()
    by_short = {s(m): m for m in modules}
    lines = []
    files = set()
    if args.files:
        roots = []
        for f in args.files:
            match = [p for p in repo.files if p == f or p.endswith("/" + f)]
            if not match:
                print(f"no such file: {f}", file=sys.stderr)
                return 2
            roots.extend(match)
        stop = {by_short[m] for m in (args.stop or []) if m in by_short}
        blocked = []
        files = file_closure(repo, roots, not args.headers_only, stop, blocked)
        mods = defaultdict(int)
        for f in files:
            mods[repo.files[f].module] += 1
        lines.append(f"File closure of {', '.join(args.files)}: {len(files)} files")
        totals = defaultdict(int)
        for sf in repo.files.values():
            if sf.kind == "src":
                totals[sf.module] += 1
        for m in sorted(mods, key=s):
            lines.append(f"  {s(m):9s} {mods[m]:4d} of {totals[m]:4d} source files")
        reach = set(mods)
        if stop:
            lines.append("")
            lines.append(f"Includes that would have to be cut to stay out of {', '.join(sorted(s(m) for m in stop))}: "
                         f"{len(blocked)} include lines in {len({i.src for i in blocked})} files")
            for inc in sorted(blocked, key=lambda i: (i.src, i.line)):
                lines.append(f"  {inc.src}:{inc.line}  includes {os.path.basename(inc.name)}  ({s(repo.files[inc.target].module)})")
    else:
        blocked = []
        roots = [by_short[m] for m in args.modules]
        reach = set()
        todo = list(roots)
        while todo:
            m = todo.pop()
            if m in reach:
                continue
            reach.add(m)
            todo.extend(edges.get(m, {}).keys())
        files = {f for f, sf in repo.files.items() if sf.module in reach and sf.kind == "src"}
        lines.append(f"Module closure of {', '.join(args.modules)}: {len(reach)} modules, {len(files)} source files")
        lines.append("  " + ", ".join(sorted(s(m) for m in reach)))
        all_src = {m for m in modules if m not in ("EXA",)}
        lines.append("  not reached: " + (", ".join(sorted(s(m) for m in all_src - reach)) or "none"))
    # third-party libraries used by those files
    tpl = defaultdict(lambda: defaultdict(set))
    for f in files:
        for inc in repo.files[f].includes:
            if inc.target is None:
                lib = classify_external(inc.name)
                if lib:
                    tpl[lib][repo.files[f].module].add(f)
    lines.append("")
    if args.list:
        lines.append("")
        lines.append("Unrecognised external includes: " + ", ".join(sorted(
            {i.name for f in files for i in repo.files[f].includes if i.target is None and classify_external(i.name) == "unrecognised"})))
    lines.append("Third-party libraries included by those files:")
    for lib in sorted(tpl, key=lambda l: -sum(len(v) for v in tpl[l].values())):
        per = ", ".join(f"{s(m)}({len(v)})" for m, v in sorted(tpl[lib].items(), key=lambda kv: s(kv[0])))
        lines.append(f"  {lib:32s} {sum(len(v) for v in tpl[lib].values()):4d} files: {per}")
    if args.list:
        lines.append("")
        lines.extend(sorted(files))
    if args.json:
        data = {
            "modules": sorted(s(m) for m in reach),
            "files": sorted(files),
            "blocked_includes": [{"file": i.src, "line": i.line, "include": i.name,
                                  "module": s(repo.files[i.target].module)} for i in blocked],
            "third_party": {lib: {s(m): sorted(v) for m, v in per.items()} for lib, per in tpl.items()},
        }
        Path(args.json).write_text(json.dumps(data, indent=1) + "\n")
    emit("\n".join(lines), args.output)
    return 0


DEPENDS_RE = re.compile(r"^\s*include\(\$\{MORIS_DEPENDS_DIR\}/(\w+)_Depends\.cmake\)", re.M)


def cmd_cmake(repo, args):
    """Compare *_Depends.cmake with the includes actually present."""
    modules, edges = repo.module_graph()
    by_short = {s(m): m for m in modules}
    dep_dir = repo.root / "share" / "cmake" / "dependencies"
    lines = []
    declared = {}
    for path in sorted(dep_dir.glob("*_Depends.cmake")) + [dep_dir / "main_includes.cmake"]:
        name = "MAIN" if path.name == "main_includes.cmake" else path.name[: -len("_Depends.cmake")]
        text = "\n".join(l for l in path.read_text().split("\n") if not l.lstrip().startswith("#"))
        deps = set(DEPENDS_RE.findall(text))
        m = re.search(r"set\(\s*%s_MORIS_DEPENDENCIES(.*?)\)" % name, text, re.S)
        if m:
            deps |= set(re.findall(r"\$\{(\w+)\}", m.group(1)))
        declared[name] = deps
    lines.append("Declared in *_Depends.cmake but not used by any #include in the module's src (candidates to drop):")
    for name in sorted(declared):
        if name not in by_short:
            continue
        used = {s(b) for b in edges.get(by_short[name], {})}
        # FEM and SOL are umbrella files for their sub-libraries
        extra = sorted(d for d in declared[name] if d in by_short and d not in used)
        if extra:
            lines.append(f"  {name:9s} {', '.join(extra)}")
    lines.append("")
    lines.append("Used by #include but not declared directly (works only through another module's declaration):")
    for name in sorted(declared):
        if name not in by_short:
            continue
        used = {s(b) for b in edges.get(by_short[name], {})}
        missing = sorted(d for d in used if d not in declared[name] and d + "_Depends.cmake" in {p.name for p in dep_dir.glob("*_Depends.cmake")})
        if missing:
            lines.append(f"  {name:9s} {', '.join(missing)}")
    # link graph: ${X}-lib names in each library's CMakeLists.txt
    always = {"ASR", "CHR", "CNT", "COR", "EXC", "IOS"}       # MRS is configured unconditionally
    lib_re = re.compile(r"\$\{(\w+)\}-lib")
    root_of = {s(m): m for m in MODULE_ROOTS}

    def cmake_libs(name, parts):
        found = defaultdict(set)
        root = root_of.get(name)
        if root is None:
            return found
        for part in parts:
            f = repo.projects / root / part / "CMakeLists.txt" if part else repo.projects / root / "CMakeLists.txt"
            if not f.is_file():
                continue
            for line in f.read_text(errors="replace").split("\n"):
                line = line.split("#", 1)[0]
                if "add_library" in line or "target_" in line or "set_target" in line or "install(" in line or "get_target" in line:
                    continue
                for lib in lib_re.findall(line):
                    if lib != name:
                        found[lib].add(part or ".")
        return found

    lines.append("")
    lines.append("Linked in src/CMakeLists.txt (LIB_DEPENDENCIES) but never included by the module's src (candidates to drop):")
    for name in sorted(declared):
        if name not in by_short:
            continue
        used = {s(b) for b in edges.get(by_short[name], {})}
        extra = sorted(l for l in cmake_libs(name, ["src"]) if l not in used)
        if extra:
            lines.append(f"  {name:9s} {', '.join(extra)}")

    def configured(name, decl):
        reach, todo = set(), [name]
        while todo:
            n = todo.pop()
            if n in reach:
                continue
            reach.add(n)
            todo.extend(decl.get(n, ()))
        return reach

    lines.append("")
    lines.append("Libraries a module links (src, test or top CMakeLists.txt) that its BUILD_<X> option does not configure:")
    missing_total = 0
    for name in sorted(declared):
        reach = configured(name, declared)
        for n in sorted(reach):
            for lib, parts in sorted(cmake_libs(n, ["src", "test", ""]).items()):
                if lib not in reach and lib not in always and (lib in declared or lib in root_of):
                    lines.append(f"  BUILD_{name}: {n} links {lib}-lib ({', '.join(sorted(parts))}) but {lib} is not configured")
                    missing_total += 1
    if not missing_total:
        lines.append("  none")
    # what a BUILD_<X> configure pulls in today
    lines.append("")
    lines.append("Modules configured when one BUILD_<X> option is on (transitive closure of *_Depends.cmake):")
    for name in args.targets:
        reach = configured(name, declared)
        lines.append(f"  BUILD_{name}: {len(reach)} modules: {', '.join(sorted(reach))}")
    emit("\n".join(lines), args.output)
    return 1 if (missing_total and args.strict) else 0


def emit(text, output):
    if output:
        Path(output).write_text(text + "\n")
    else:
        print(text)


def main(argv=None):
    here = Path(__file__).resolve().parent
    default_root = here.parent.parent
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default=str(default_root), help="MORIS repository root")
    sub = p.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("map", help="module dependency graph")
    m.add_argument("--format", choices=["text", "json", "dot"], default="text")
    m.add_argument("--with-tests", action="store_true", help="also count test and tutorial sources")
    m.add_argument("-o", "--output")

    c = sub.add_parser("cycles", help="list cycles and the files that cause them")
    c.add_argument("--limit", type=int, default=8, help="files shown per edge (0 = all)")
    c.add_argument("--edge", action="append", help='show every include of one edge, e.g. "MTK -> HMR"')
    c.add_argument("-o", "--output")

    l = sub.add_parser("layers", help="compare with the target layers")
    l.add_argument("--layers", default=str(here / "layers.json"))
    l.add_argument("--limit", type=int, default=6)
    l.add_argument("-o", "--output")

    k = sub.add_parser("check", help="fail on new cycles or layer violations")
    k.add_argument("--layers", default=str(here / "layers.json"))
    k.add_argument("--baseline", default=str(here / "baseline.json"))
    k.add_argument("--update", action="store_true", help="rewrite the baseline from the current tree")
    k.add_argument("--strict", action="store_true", help="also fail when the baseline lists edges that are gone")

    o = sub.add_parser("closure", help="what a module or file pulls in")
    o.add_argument("--modules", nargs="+", default=[], help="short module names, e.g. HMR XTK GEN")
    o.add_argument("--files", nargs="+", default=[], help="root files, e.g. cl_HMR.hpp")
    o.add_argument("--stop", nargs="+", help="with --files: do not enter these modules")
    o.add_argument("--headers-only", action="store_true", help="with --files: do not add the matching .cpp")
    o.add_argument("--list", action="store_true", help="print every file")
    o.add_argument("--json")
    o.add_argument("-o", "--output")

    k2 = sub.add_parser("cmake", help="compare with *_Depends.cmake")
    k2.add_argument("--targets", nargs="+", default=["GEN", "SDF", "HMR", "XTK", "MTK", "WRK"])
    k2.add_argument("--strict", action="store_true", help="exit 1 when a linked library is not configured")
    k2.add_argument("-o", "--output")

    args = p.parse_args(argv)
    repo = Repo(Path(args.root).resolve())
    if args.cmd == "closure" and not (args.modules or args.files):
        p.error("closure needs --modules or --files")
    return {"map": cmd_map, "cycles": cmd_cycles, "layers": cmd_layers, "check": cmd_check,
            "closure": cmd_closure, "cmake": cmd_cmake}[args.cmd](repo, args)


if __name__ == "__main__":
    sys.exit(main())
