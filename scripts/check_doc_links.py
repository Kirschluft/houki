#!/usr/bin/env python3
"""Check that the docs' links to code lines still point at what they name.

A link such as [`Panel`](../src/panel.rs#L12) must lead to an existing file
whose line 12 contains the name (for `Pbwt::update`, the last part,
`update`), as a whole word. Run by `make docs-check`; on a failure, update
the line number in the link.

    python3 -I scripts/check_doc_links.py
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
LINK = re.compile(r"\[`([^`]+)`\]\(([^)#]+\.rs)#L(\d+)\)")


def main() -> int:
    bad = 0
    for md in [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))]:
        for m in LINK.finditer(md.read_text()):
            name, path, line = m.group(1), m.group(2), int(m.group(3))
            target = (md.parent / path).resolve()
            word = name.split("::")[-1]
            lines = target.read_text().splitlines() if target.exists() else []
            if not (0 < line <= len(lines) and re.search(rf"\b{re.escape(word)}\b", lines[line - 1])):
                print(f"{md.relative_to(ROOT)}: [{name}]({path}#L{line}) does not point at `{word}`")
                bad += 1
    if bad:
        print("re-point them with: python3 scripts/fixlinks.py (then review the diff)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
