"""Read and write the one OBJ dialect that the Moris loader understands.

`Object::load_from_object_file` (projects/GEN/SDF/src/cl_SDF_Object.cpp) guesses the
dimension by counting the spaces on the first `v` line and reads faces with
`sscanf("%u %u %u")`. A double space, a trailing space, a slash or a quad is
therefore misread without an error.
"""

from pathlib import Path

import numpy as np


def format_obj(vertices: np.ndarray, triangles: np.ndarray) -> str:
    """Return OBJ text: `v x y z` and one-based `f i j k`, single spaces only."""
    lines = ["v %.12g %.12g %.12g" % tuple(v) for v in np.asarray(vertices).tolist()]
    lines += ["f %d %d %d" % tuple(t) for t in (np.asarray(triangles) + 1).tolist()]
    return "\n".join(lines) + "\n"


def read_obj(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read an OBJ in the Moris dialect. Return vertices and zero-based triangles."""
    vertices, triangles = [], []
    for number, line in enumerate(Path(path).read_text().splitlines(), start=1):
        if not line.startswith(("v ", "f ")):
            continue
        words = line.split()[1:]
        try:
            if len(words) != 3:
                raise ValueError
            if line[0] == "v":
                vertices.append([float(w) for w in words])
            else:
                triangles.append([int(w) for w in words])
        except ValueError:
            raise ValueError(
                f"{path}, line {number}: expected 'v x y z' or 'f i j k', found '{line}'"
            ) from None
    v = np.array(vertices, dtype=float).reshape(-1, 3)
    t = np.array(triangles, dtype=np.int64).reshape(-1, 3) - 1
    if len(t) and (t.min() < 0 or t.max() >= len(v)):
        raise ValueError(f"{path}: a face refers to a vertex that does not exist")
    return v, t
