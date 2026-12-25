"""Time both strategies for a chain of n spheres: ``PYTHONPATH=tools python tools/moris_cad/csg/bench/measure_compile.py``"""

import time

from moris_cad.csg import Design, compile_design
from moris_cad.csg.compiler import HARD_PHASE_TABLE_MAX


def chain(n: int) -> Design:
    solids = [{"id": f"s{i}", "kind": "sphere", "params": {"center": [0.7 * i, 0, 0], "radius": 1.0},
               "material": "steel" if i % 2 else "alu"} for i in range(n)]
    tree: object = "s0"
    for i in range(1, n):
        tree = {"op": "difference" if i % 3 == 0 else "union", "args": [tree, f"s{i}"]}
    return Design({"dimension": 3, "solids": solids, "csg": tree})


print("solids,strategy,seconds,geometries,helper_fields,table_entries,table_string_bytes")
for n in (2, 4, 6, 8, 10, 12, 14, 16, 18, 50, 200, 499):
    for strategy in ("phase_table", "field_tree"):
        if strategy == "phase_table" and n > HARD_PHASE_TABLE_MAX:
            continue
        d = chain(n)
        t0 = time.perf_counter()
        c = compile_design(d, strategy)
        dt = time.perf_counter() - t0
        print(f"{n},{strategy},{dt:.3f},{len(c.geometries)},{len(c.helpers)},{len(c.phase_table)},{len(c.phase_table_string)}", flush=True)
