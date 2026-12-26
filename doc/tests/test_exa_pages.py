"""Every example in projects/EXA has its own page in the documentation."""
import sys
from pathlib import Path

import pytest

pytest.importorskip("sphinx")

DOC = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DOC / "_ext"))

import exa_catalog  # noqa: E402

EXAMPLES = {example["directory"]: example for example in exa_catalog.collect_examples(DOC.parent)}


def test_the_catalog_finds_every_example():
    exa = DOC.parent / "projects" / "EXA"
    on_disk = {path.parent.relative_to(DOC.parent).as_posix() for path in exa.rglob("example_test_case.cpp")}
    assert on_disk - {"projects/EXA/templates"} <= set(EXAMPLES)


@pytest.mark.parametrize("directory", sorted(EXAMPLES))
def test_example_has_a_page(directory):
    page = DOC / f"{exa_catalog.page_docname(EXAMPLES[directory])}.md"
    assert page.exists(), f"add {page.relative_to(DOC.parent)}, see its neighbours for the layout"
    assert f"{{exa-summary}} {directory}\n" in page.read_text()
