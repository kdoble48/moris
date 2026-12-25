"""Phase table and side-set names for painted regions.

Facts from the Moris source that this module encodes (details in NOTES.md):

* ``projects/GEN/src/cl_GEN_Phase_Table.cpp``, ``Phase_Table::get_phase_index``:
  table entry = sum over geometry i of 2^(n-1-i) * bit(i), bit = 1 on the
  positive (outside) side, so geometry 0 is the most significant bit.
* ``projects/XTK/src/cl_XTK_Enriched_Integration_Mesh.cpp``:
  ``get_interface_side_set_name`` returns ``iside_b0_<p0>_b1_<p1>`` and uses
  only the two bulk phases; ``get_dbl_interface_side_set_name`` returns
  ``dbl_iside_p0_<p0>_p1_<p1>`` and is declared for p0 < p1 only.
* Same file, ``split_set_name_by_child_no_child`` and
  ``split_set_name_by_bulk_phase``: a domain side set ``SideSet_<k>`` from HMR
  becomes ``SideSet_<k>_c_p<phase>`` (cut cells) and ``SideSet_<k>_n_p<phase>``
  (uncut cells).
"""

from __future__ import annotations

from typing import Any, Sequence

#: HMR side-set ordinal of each domain face in 3D, as (axis, is_max) -> ordinal.
#: From ``Background_Mesh<3>::collect_coarsest_elements_on_side`` in
#: ``projects/HMR/src/cl_HMR_Background_Mesh_3D.hpp`` (1: j = 0, 2: i = max,
#: 3: j = max, 4: i = 0, 5: k = 0, 6: k = max) and the name
#: ``"SideSet_" + std::to_string(iSet + 1)`` in ``cl_HMR_Database.cpp``.
DOMAIN_SIDE_ORDINAL_3D: dict[tuple[int, bool], int] = {
    (1, False): 1, (0, True): 2, (1, True): 3, (0, False): 4, (2, False): 5, (2, True): 6,
}


def entry_index(outside_bits: Sequence[int]) -> int:
    """Phase-table entry for one sign combination (bit 1 = outside/positive)."""
    n = len(outside_bits)
    return sum((1 << (n - 1 - i)) * int(bool(b)) for i, b in enumerate(outside_bits))


def entry_bits(entry: int, n: int) -> list[int]:
    """Inverse of ``entry_index``."""
    return [(entry >> (n - 1 - i)) & 1 for i in range(n)]


def default_base(solid_ids: Sequence[str]) -> dict[str, Any]:
    """Phase model used when no Boolean tree is given: one geometry per solid.

    A point belongs to the first listed solid that contains it; a point in no
    solid is void. Feature 5 (``moris_cad.csg``) produces the same structure
    for a real Boolean tree and can be passed to ``plan_regions`` instead.
    """
    n = len(solid_ids)
    table = []
    for entry in range(1 << n):
        bits = entry_bits(entry, n)
        table.append(next((i for i, b in enumerate(bits) if b == 0), n))
    return {
        "geometries": list(solid_ids),
        "table": table,
        "solid_phase": {sid: i for i, sid in enumerate(solid_ids)},
        "void_phase": n,
        "phase_names": [*solid_ids, "void"],
    }


def augment_phase_table(base_table: Sequence[int], targets: Sequence[int]) -> tuple[list[int], list[int]]:
    """Append one helper geometry per target and split the targeted phases.

    Helper j is appended after the base geometries, so the helpers are the
    least significant bits. Where a point is inside helper j and its base
    phase is ``targets[j]``, it gets a new bulk phase. If several helpers
    apply, the first one wins. Everywhere else the base phase is kept, so the
    helper's surface inside other phases is not an interface: both sides have
    the same bulk phase, and XTK declares interface sets only for p0 != p1.

    Returns ``(table of length len(base_table) * 2**k, new phase per helper)``.
    """
    k = len(targets)
    first_new = max(base_table) + 1
    new_phases = [first_new + j for j in range(k)]
    table: list[int] = []
    for base_phase in base_table:
        for helper_entry in range(1 << k):
            bits = entry_bits(helper_entry, k)
            phase = base_phase
            for j in range(k):
                if bits[j] == 0 and targets[j] == base_phase:
                    phase = new_phases[j]
                    break
            table.append(phase)
    return table, new_phases


def phase_table_string(table: Sequence[int]) -> str:
    """Value for the GEN parameter ``phase_table`` (``string_to_matrix`` format)."""
    return ",".join(str(p) for p in table)


def phase_map_string(table: Sequence[int]) -> str:
    """Value for the meshgen XML tag ``<PhaseMap>``: ``entry,phase;...``.

    ``Library_IO_Meshgen::load_GEN_parameters_from_xml`` starts from the
    identity table (entry i -> phase i) and overrides the listed entries.
    Every entry is listed here so that the result never depends on that default.
    """
    return ";".join(f"{i},{p}" for i, p in enumerate(table))


def interface_side_set(body_phase: int, other_phase: int) -> str:
    """Side set on the ``body_phase`` cells where they meet ``other_phase``."""
    return f"iside_b0_{body_phase}_b1_{other_phase}"


def double_side_set(phase_a: int, phase_b: int) -> str:
    lo, hi = sorted((phase_a, phase_b))
    return f"dbl_iside_p0_{lo}_p1_{hi}"


def domain_side_sets(ordinal: int, phase: int) -> list[str]:
    """Both halves of a domain side set for one phase: uncut and cut cells."""
    return [f"SideSet_{ordinal}_n_p{phase}", f"SideSet_{ordinal}_c_p{phase}"]


def nonconformal_side_set(leader: str, follower: str) -> str:
    """Contact pair name, as built in ``cl_FEM_Model_Initializer_Phasebased.cpp``."""
    return f"ncss|{leader}|{follower}"


def bulk_sets(phase: int, base: str = "HMR_dummy") -> list[str]:
    return [f"{base}_n_p{phase}", f"{base}_c_p{phase}"]


def ghost_set(phase: int) -> str:
    return f"ghost_p{phase}"
