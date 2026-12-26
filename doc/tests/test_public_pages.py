"""The pages are written for engineers outside the project: no project history and no computer specs."""
import re
from pathlib import Path

import pytest

DOC = Path(__file__).resolve().parents[1]
PAGES = [page for page in sorted(DOC.rglob("*.md"))
         if page.relative_to(DOC).parts[0] not in ("internal", "tests", "_build", "gallery") and "_generated" not in page.parts]
NOT_FOR_READERS = {
    "a pull request": r"github\.com/\S+/pull/\d+|\bPR \d+",
    "a commit": r"\bcommit `?[0-9a-f]{7,}",
    "a computer": r"\bXeon\b|\bEPYC\b|\bRyzen\b|\d ?GHz\b",
    "an open task": r"\bTODO\b|\bFIXME\b",
    "a defect number": r"\bMB-\d{3}\b",
}


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.relative_to(DOC).as_posix())
def test_page_is_for_outside_readers(page):
    text = page.read_text(encoding="utf-8")
    found = {what: match.group(0) for what, pattern in NOT_FOR_READERS.items() if (match := re.search(pattern, text))}
    assert not found, f"see the section Style of doc/developer/documentation.md: {found}"
