"""Design tables: several variants of one design from rows of dimension values."""

import csv
import json
import re
from pathlib import Path

from .errors import FeatureError, ParametricError
from .model import Model

_NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\Z")


def read_rows(path):
    """Rows from a CSV file with a `name` column, or a JSON list of objects."""
    path = Path(path)
    if path.suffix.lower() == ".json":
        rows = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
            raise ParametricError("a design table must be a list of rows")
        return rows
    with open(path, newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))
    if any(None in row or None in row.values() for row in rows):
        raise ParametricError("every row of a design table needs one cell per column")
    return [{key.strip(): cell.strip() for key, cell in row.items() if cell.strip()}
            for row in rows]


def build_table(model, rows, folder, as_mesh=False):
    """Build one design per row in `folder/<name>/design.json`.

    An empty cell keeps the value of the base design. A row that fails is
    reported and does not stop the others.
    """
    names = [str(row.get("name") or f"row_{index + 1}") for index, row in enumerate(rows)]
    if len({name.lower() for name in names}) != len(names):
        raise ParametricError("two rows of the design table have the same name")
    for name in names:
        if not _NAME.match(name):
            raise ParametricError(f"row name '{name}' cannot be used as a folder name")

    results = []
    for name, row in zip(names, rows):
        entry = {"name": name, "status": "ok"}
        try:
            variant = Model(model.design, model.folder)
            for key, value in row.items():
                if key == "name":
                    continue
                if key not in variant.parameters.table:
                    raise ParametricError(f"there is no dimension named '{key}'")
                variant.set(key, value)
            variant.design["name"] = f"{model.design.get('name', 'design')}_{name}"
            build = variant.rebuild(as_mesh=as_mesh)
            path = variant.save(Path(folder) / name / "design.json", build)
            entry |= {"path": str(path), "volume": build.volume, "warnings": build.warnings}
        except ParametricError as error:
            entry |= {"status": "failed", "error": str(error)}
            if isinstance(error, FeatureError):
                entry["feature"] = error.feature_id
        results.append(entry)
    return results
