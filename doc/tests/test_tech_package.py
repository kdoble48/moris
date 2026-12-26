"""The run times of the technical package: one source, complete, and in step with the generated table."""

import importlib.util
import json
import re
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")
pytest.importorskip("PIL")

PACKAGE = Path(__file__).resolve().parents[1] / "tech-package"


def load():
    spec = importlib.util.spec_from_file_location("tech_package_figures", PACKAGE / "figures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


figures = load()


def test_table_matches_the_data():
    assert (PACKAGE / "_generated" / "run_times.md").read_text() == figures.table()


def test_every_run_has_time_cores_and_source():
    for name, run in json.loads((PACKAGE / "run_times.json").read_text())["runs"].items():
        assert run["seconds"] > 0 and run["cores"] >= 1, name
        assert run["source"] in {"log", *figures.MARKS}, name


def test_every_picture_states_a_run_time_and_exists():
    for target, head, _ in figures.pictures().values():
        assert head.startswith("Run time"), target.name
        assert target.exists(), target.name


def test_every_picture_on_the_pages_is_drawn_by_the_script():
    drawn = {target.name for target, *_ in figures.pictures().values()} | {"run-times.webp", "scaling.webp", "mesh-pipeline.webp"}
    used = {name for page in PACKAGE.glob("*.md") for name in re.findall(r"img/([\w-]+\.webp)", page.read_text())}
    assert used and used <= drawn


@pytest.mark.parametrize("seconds, text", [(42.4, "42 s"), (152.5, "2.5 min"), (3326.67, "55 min"), (9900, "2 h 45 min"), (7199, "2 h 0 min")])
def test_clock(seconds, text):
    assert figures.clock(seconds) == text
