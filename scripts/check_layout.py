#!/usr/bin/env python3
"""Check that a build has the grouped scan's carrier loops inside one cache line.

    python3 scripts/check_layout.py target/release/houki

The scan by groups of haplotypes spends its time in a few loops of about 34
bytes that walk a site's carriers (src/incremental/grouped.rs:
count_carriers, count_both, relabel). Where such a loop ends across a 64-byte
line, the scan of a wide panel is up to an eighth slower, and where a loop
lies follows from everything before it in the program. .cargo/config.toml
therefore starts every loop at a multiple of 64 bytes on x86-64, and this
script reads the binary to see that it did: each carrier loop must start at
such a multiple.

It fails when a loop does not, which is what a build that set RUSTFLAGS and so
replaced the file's flags looks like, and also when it finds no such function
or loop, so that a renamed function cannot make it pass. A binary for another
processor is skipped. Needs objdump (binutils) or llvm-objdump.
"""

import re
import shutil
import subprocess
import sys

FUNCTIONS = ("count_carriers", "count_both", "relabel")
# A function's line, as Rust 1.88 names it (`...::relabel`) and as later
# compilers do, with what it is generic over (`...::relabel::<u16>`).
SYMBOL = re.compile(r"^[0-9a-f]+ <(houki::incremental::grouped::(%s)(?:::<[^>]*>)?)>:$"
                    % "|".join(FUNCTIONS))
INSN = re.compile(r"^\s*([0-9a-f]+):\t(\S+)\s*(.*)$")
LINE = 64


def loops(body: list[str]) -> list[tuple[int, int]]:
    """(start, bytes) of each carrier loop of a function's disassembly: a loop
    that begins by finding the next carrier (`tzcnt`) and is closed by a
    conditional jump back to that instruction."""
    ins = [(int(m.group(1), 16), m.group(2), m.group(3)) for m in map(INSN.match, body) if m]
    first = {a: op for a, op, _ in ins}
    out = []
    for i, (a, op, arg) in enumerate(ins):
        target = re.match(r"([0-9a-f]+)\b", arg)
        if not (op.startswith("j") and op != "jmp" and target):
            continue
        top = int(target.group(1), 16)
        if top < a and first.get(top) == "tzcnt":
            end = ins[i + 1][0] if i + 1 < len(ins) else a + 2
            out.append((top, end - top))
    return out


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__.strip().split("\n\n")[0] + "\n\n    python3 scripts/check_layout.py BINARY",
              file=sys.stderr)
        return 2
    binary = sys.argv[1]
    tool = shutil.which("objdump") or shutil.which("llvm-objdump")
    if not tool:
        print("check_layout: no objdump or llvm-objdump on PATH", file=sys.stderr)
        return 2
    head = subprocess.run([tool, "-f", binary], capture_output=True, text=True)
    if head.returncode != 0:
        print(f"check_layout: {tool} cannot read {binary}: {head.stderr.strip()}", file=sys.stderr)
        return 2
    if "x86-64" not in head.stdout and "x86_64" not in head.stdout:
        print(f"check_layout: {binary} is not an x86-64 binary, nothing to check")
        return 0
    text = subprocess.run([tool, "-d", "-C", "--no-show-raw-insn", binary],
                          capture_output=True, text=True, check=True).stdout

    found, bad = [], []
    name, body = None, []
    for line in text.splitlines() + [""]:
        m = SYMBOL.match(line)
        if m or not line.strip():
            if name:
                found.append((name, loops(body)))
            name, body = (m.group(1) if m else None), []
        elif name:
            body.append(line)

    missing = [f for f in FUNCTIONS
               if not any(re.search(rf"::{f}(::<|$)", n) for n, _ in found)]
    if missing:
        print(f"check_layout: no function {', '.join(missing)} of houki::incremental::grouped in "
              f"{binary}. If it was renamed, name it in scripts/check_layout.py.", file=sys.stderr)
        return 1
    count = 0
    for fn, ls in found:
        if not ls:
            print(f"check_layout: no carrier loop found in {fn}. If the loop changed, "
                  f"describe it in scripts/check_layout.py.", file=sys.stderr)
            return 1
        for start, size in ls:
            count += 1
            if start % LINE:
                bad.append(f"  {fn}: a loop of {size} bytes starts {start % LINE} bytes into a line")
    if bad:
        print(f"check_layout: {len(bad)} of {count} carrier loops of {binary} do not start at a "
              f"multiple of {LINE} bytes:", file=sys.stderr)
        print("\n".join(bad), file=sys.stderr)
        print("Was RUSTFLAGS set? It replaces the flags of .cargo/config.toml (README, "
              "\"Build from source\").", file=sys.stderr)
        return 1
    print(f"check_layout: {count} carrier loops in {len(found)} functions, each at a multiple of "
          f"{LINE} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
