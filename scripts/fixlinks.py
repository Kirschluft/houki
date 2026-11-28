#!/usr/bin/env python3
"""Re-point code anchors in README.md and docs/: a link [`Name`](../src/x.rs#Lnnn)
whose line no longer holds `Name` is moved to Name's declaration in that file.
`make check` (scripts/check_doc_links.py) fails on stale anchors; run this
after moving code, then review the diff.

    python3 scripts/fixlinks.py [ROOT]
"""
import pathlib, re, sys
ROOT = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
LINK = re.compile(r"\[`([^`]+)`\]\(([^)#]+\.rs)#L(\d+)\)")
DECL = r"^\s*(pub(\([^)]*\))?\s+)?(fn|struct|trait|enum|type|const|static|mod|impl)\b[^\n]*\b{w}\b"
for md in [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))]:
    text = md.read_text()
    def fix(m):
        name, path, line = m.group(1), m.group(2), int(m.group(3))
        target = (md.parent / path).resolve()
        word = name.split("::")[-1]
        lines = target.read_text().splitlines()
        if 0 < line <= len(lines) and re.search(rf"\b{re.escape(word)}\b", lines[line - 1]):
            return m.group(0)
        # Where the name is what is declared, else any declaration naming it.
        strict = rf"^\s*(pub(\([^)]*\))?\s+)?(fn|struct|trait|enum|type|const|static|mod)\s+{re.escape(word)}\b"
        hits = [i + 1 for i, l in enumerate(lines) if re.search(strict, l)]
        hits = hits or [i + 1 for i, l in enumerate(lines) if re.search(DECL.format(w=re.escape(word)), l)]
        if not hits:
            print(f"{md.name}: no declaration of {name} in {path}")
            return m.group(0)
        new = min(hits, key=lambda h: abs(h - line))
        print(f"{md.name}: {name} L{line} -> L{new}")
        return f"[`{name}`]({path}#L{new})"
    out = LINK.sub(fix, text)
    if out != text:
        md.write_text(out)
