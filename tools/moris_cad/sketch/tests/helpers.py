import json
from pathlib import Path

from moris_cad.sketch import Sketch

EXAMPLE = Path(__file__).parent.parent / "examples" / "bracket.sketch.json"


def rectangle(width=2.0, height=1.0, x=0.0, y=0.0) -> Sketch:
    """A fully constrained rectangle, drawn slightly wrong."""
    s = Sketch("rectangle")
    s.point("a", x, y)
    s.point("b", x + 1.7, y + 0.1)
    s.point("c", x + 1.8, y + 1.2)
    s.point("d", x - 0.1, y + 1.1)
    s.line("bottom", "a", "b")
    s.line("right", "b", "c")
    s.line("top", "c", "d")
    s.line("left", "d", "a")
    s.constrain("fixed", "a", name="origin")
    s.constrain("horizontal", "bottom", name="flat")
    s.constrain("vertical", "right", name="right_up")
    s.constrain("horizontal", "top", name="top_flat")
    s.constrain("vertical", "left", name="left_up")
    s.constrain("distance", "bottom", value=width, name="width")
    s.constrain("distance", "left", value=height, name="height")
    return s


def read_like_moris(path):
    """Mimic Object::load_from_object_file, including how it guesses the dimension."""
    lines = Path(path).read_text().split("\n")
    vertices = [line for line in lines if line[:2] == "v "]
    dimension = sum(c in " \t" for c in vertices[0])
    points = [[float(w) for w in line[2:].split()[:dimension]] for line in vertices]
    faces = [
        [int(word) - 1 for word in line[2:].split()[:dimension]]
        for line in lines
        if line[:2] == "f "
    ]
    assert all(line[:2] in ("v ", "f ", "") for line in lines)
    assert all(0 <= i < len(points) for face in faces for i in face)
    return dimension, points, faces


def write(path, data):
    path.write_text(json.dumps(data))
    return path
