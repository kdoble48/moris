import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_links import broken_links


def test_broken_links(tmp_path):
    (tmp_path / "guide").mkdir()
    (tmp_path / "doxygen").mkdir()
    (tmp_path / "doxygen/index.html").write_text('<a href="not-ours.html">')
    (tmp_path / "picture 1.png").write_text("")
    (tmp_path / "index.html").write_text('<h2 id="setup"></h2><a href="#setup"><a href="https://example.org/x"><a href="guide/"><a href="doxygen/index.html">')
    (tmp_path / "guide/index.html").write_text(
        '<a href="../index.html?v=2#setup"><img src="../picture%201.png">\n'
        '<a href="../index.html#old"><a href="gone.html"><img src="gone.png"><a href="#gone">')
    broken = [(str(page), line, link) for page, line, link in broken_links(tmp_path)]
    assert broken == [("guide/index.html", 2, link) for link in ("../index.html#old", "gone.html", "gone.png", "#gone")]
