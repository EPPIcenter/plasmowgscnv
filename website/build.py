#!/usr/bin/env python3
"""Build the documentation site into build/website/site.

The Markdown files are written to be read on GitHub, so they link to each other and to files such as
conf/params/pf_cnv.config by relative path. This copies them into one folder, points those links at the
site's pages (or at GitHub, for files that are not pages), and runs Zensical. A link to a missing file or
heading stops the build.

    pip install -r website/requirements.txt
    python website/build.py            # add --serve to preview it in a browser
"""

import os
import re
import shutil
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "build" / "website"
REPO = "https://github.com/EPPIcenter/plasmowgscnv"

# file in the repo -> page on the site. A new page also needs a line in zensical.toml's nav.
PAGES = {
    "README.md": "index.md",
    "docs/README.md": "how-it-works.md",
    "docs/RUNNING_ON_SERVER.md": "running-on-a-server.md",
    "docs/RUN_MODES.md": "run-modes.md",
    "docs/METHODS.md": "methods.md",
    "docs/COVSCAN.md": "covscan.md",
    "docs/HETBLOCK_DETECTION.md": "hetblock.md",
    "docs/strand_bias_artifact_exclusion.md": "strand-bias.md",
    "docs/DELLY.md": "delly.md",
    "docker/README.md": "containers.md",
    "assets/results_README.md": "results.md",
}


def read_version() -> str:
    config = (ROOT / "nextflow.config").read_text()
    return re.search(r"^params\.pipeline_version = '([^']+)'", config, re.M).group(1)


def github_slug(heading: str) -> str:
    """The anchor GitHub gives a heading, so one link works both there and on the site."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading.strip().lower())
    text = re.sub(r"[`*]|(?<!\w)_|_(?!\w)", "", text)
    return re.sub(r"[^\w\- ]", "", text).replace(" ", "-")


def convert(source: str, version: str) -> str:
    def link(match: re.Match) -> str:
        target, _, anchor = match[1].partition("#")
        if not target or "://" in target:
            return match[0]
        path = os.path.normpath(os.path.join(os.path.dirname(source), target))
        if path in PAGES:
            return f"]({PAGES[path]}{'#' + anchor if anchor else ''})"
        if not (ROOT / path).exists():
            sys.exit(f"{source}: link to a missing file: {match[1]}")
        kind = "tree" if (ROOT / path).is_dir() else "blob"
        return f"]({REPO}/{kind}/v{version}/{path})"

    lines, in_code = [], False
    for line in (ROOT / source).read_text().splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
        elif not in_code:
            line = re.sub(r"\]\(([^)\s]+)\)", link, line)
            if heading := re.match(r"#+ (.+)", line):
                line += f" {{ #{github_slug(heading[1])} }}"
        lines.append(line)
    return "\n".join(lines) + "\n"


class Page(HTMLParser):
    def __init__(self, html: str):
        super().__init__()
        self.ids, self.links = set(), []
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.ids.add(attrs.get("id"))
        if tag == "a" and attrs.get("href"):
            self.links.append(attrs["href"])


def check_links(site: Path) -> None:
    pages = {p.resolve(): Page(p.read_text()) for p in site.rglob("*.html") if p.name != "404.html"}
    broken = []
    for path, page in pages.items():
        for href in page.links:
            if re.match(r"[a-z]+:|/", href):
                continue
            target, _, anchor = href.partition("#")
            dest = (path.parent / target).resolve() if target else path
            dest = dest / "index.html" if dest.is_dir() else dest
            if not dest.exists() or (anchor and dest in pages and anchor not in pages[dest].ids):
                broken.append(f"{path.relative_to(site.resolve())}: {href}")
    if len(pages) < len(PAGES):
        broken.append(f"only {len(pages)} of {len(PAGES)} pages were built")
    if broken:
        sys.exit("broken links:\n  " + "\n  ".join(sorted(set(broken))))
    print(f"checked links on {len(pages)} pages")


def main() -> None:
    version = read_version()
    shutil.rmtree(OUT, ignore_errors=True)
    (OUT / "pages").mkdir(parents=True)
    for source, page in PAGES.items():
        (OUT / "pages" / page).write_text(convert(source, version))
    shutil.copy(ROOT / "website" / "extra.css", OUT / "pages")
    config = (ROOT / "website" / "zensical.toml").read_text().replace("@VERSION@", f"v{version}")
    (OUT / "zensical.toml").write_text(config)

    command = "serve" if "--serve" in sys.argv[1:] else "build"
    strict = ["--strict"] if command == "build" else []
    zensical = [sys.executable, "-m", "zensical", command, *strict]
    subprocess.run(zensical, cwd=OUT, check=True)
    if command == "build":
        check_links(OUT / "site")
        print(f"built v{version} in {OUT / 'site'}")


if __name__ == "__main__":
    main()
