"""Check the links inside the built site: every page, file and heading that a page links to must exist.

usage: python doc/check_links.py doc/_build/html
The Sphinx build cannot do this: it does not know the Doxygen pages, nor the anchors that headings get in the built site.
"""

import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.anchors, self.links = {""}, []
        self.feed(path.read_text(encoding="utf-8", errors="replace"))

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.anchors |= {attrs[key] for key in ("id", "name") if attrs.get(key)}
        link = attrs.get("href" if tag in ("a", "link") else "src")
        if link:
            self.links.append((self.getpos()[0], link))


def broken_links(site):
    """(page, line, link) of each link of the site that leads nowhere. The pages that Doxygen writes are targets, not sources."""
    site = site.resolve()
    pages = {path: None for path in site.rglob("*.html")}

    def page(path):
        if pages[path] is None:
            pages[path] = Page(path)
        return pages[path]

    broken = []
    for path in sorted(pages):
        if path.relative_to(site).parts[0] in ("doxygen", "_static"):
            continue
        for line, link in page(path).links:
            url = urlsplit(link)
            if url.scheme or url.netloc:
                continue
            target = (path.parent / unquote(url.path)).resolve() if url.path else path
            if target.is_dir():
                target /= "index.html"
            found = target in pages or target.is_file()
            if found and url.fragment and target in pages:
                found = unquote(url.fragment) in page(target).anchors
            if not found:
                broken.append((path.relative_to(site), line, link))
    return broken


if __name__ == "__main__":
    broken = broken_links(Path(sys.argv[1]))
    for page, line, link in broken:
        print(f"{page}:{line}: {link}")
    sys.exit(f"{len(broken)} broken links" if broken else 0)
