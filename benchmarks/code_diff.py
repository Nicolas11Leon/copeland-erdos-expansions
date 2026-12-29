"""Whether two native builds run the same machine code, function by function.

A point of ``ab_telemetry.py`` can get slower though its source did not change. Then either the
compiler wrote other instructions for it, or it wrote the same ones and the linker put them
somewhere else: a loop that crosses a cache line in one build and not in the other. This script
tells the two apart. It disassembles both files and compares the instructions of each function,
without what depends only on where things are: addresses, displacements to data and padding.

    python3 benchmarks/code_diff.py /path/telemetry-4.2.0 /path/telemetry-4.2.1 --show '^ceexp_core::operators::rad'

It lists the functions whose instructions differ and those of one build only, and, for the
names that match a ``--show`` pattern, where each one starts in its 64-byte line. Both files need
their symbols (cargo keeps them in the ``release`` profile). It needs ``objdump`` of binutils
for the architecture of the files, x86-64 or aarch64 (``--objdump aarch64-linux-gnu-objdump``).
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from collections import defaultdict
from typing import NamedTuple, Optional

LINE = 64  # bytes of a cache line

_FUNCTION = re.compile(r"^([0-9a-f]+) <(.*)>:$")
_INSTRUCTION = re.compile(r"^\s+([0-9a-f]+):\t(.*)$")
_TARGET = re.compile(r"\b([0-9a-f]+) <(.*)>(?:\s+//.*)?$")
_HASH = re.compile(r"\.llvm\.\d+|::h[0-9a-f]{16}\b|\[[0-9a-f]{8,}\]")
_PADDING = re.compile(r"(nop|int3|udf|data16|cs nop|xchg\s+%ax,%ax)")


class Function(NamedTuple):
    start: int
    code: tuple[str, ...]


def _name(symbol: str) -> str:
    """A symbol without the hashes that change with every build."""
    return _HASH.sub("", symbol)


def _without_data(code: list[str]) -> list[str]:
    """The instructions of an aarch64 function without the addresses of its data.

    An address is a page, which ``adrp`` or ``adr`` loads in a register, and an offset in the
    next instructions. The page can be loaded far from its use, in another branch, so every
    offset from a register that holds a page somewhere in the function counts as data."""
    loads = [re.match(r"(adrp?) (x\d+),", text) for text in code]
    pages = "|".join(sorted({load[2] for load in loads if load}))
    if not pages:
        return code
    out = []
    for text, load in zip(code, loads):
        if load:
            text = f"adrp {load[2]},DATA"
        else:
            text = re.sub(rf"\[({pages})(,#(0x[0-9a-f]+|\d+))?\]", r"[\1,DATA]", text)
            text = re.sub(rf"^(add x\d+,({pages})),#(0x[0-9a-f]+|\d+)$", r"\1,DATA", text)
        out.append(text)
    # Around erratum 843419 of Cortex-A53 the linker turns an adrp at the end of a page into
    # adr, and leaves a stub that nothing reaches after a function.
    while len(out) > 3 and re.match(r"b <[^@]", out[-3]) and "DATA" in out[-2] and out[-1].startswith("b <@"):
        del out[-3:]
    return out


def functions(disassembly: str) -> dict[str, list[Function]]:
    """The functions of the text of ``objdump -d -C --no-show-raw-insn``, by name. Several
    instances of a generic function can share one."""
    found: dict[str, list[Function]] = defaultdict(list)
    name, start = "", 0
    body: list[tuple[int, str]] = []

    def close() -> None:
        if not name or name.startswith("e843419@"):  # a stub of the linker for that erratum
            return
        index = {address: i for i, (address, _) in enumerate(body)}
        end = body[-1][0] if body else start
        code = []
        for _, text in body:
            text = re.split(r"\s+# [0-9a-f]+ <", text)[0]
            target = _TARGET.search(text)
            if target and not text.startswith("adr"):
                address = int(target[1], 16)
                # A jump inside the function names an instruction by its number, so that
                # padding does not count; one to padding names the next instruction.
                while start <= address <= end and address not in index:
                    address += 1
                place = f"@{index[address]}" if address in index else re.sub(r"\+0x[0-9a-f]+$", "", _name(target[2]))
                text = f"{text[: target.start()]}<{place}>"
            text = re.sub(r"-?0x[0-9a-f]+\(%rip\)", "DATA(%rip)", " ".join(text.split()))
            code.append(re.sub(r",\s+", ",", text.split(" //")[0]))
        found[name].append(Function(start, tuple(_without_data(code))))

    for line in disassembly.splitlines():
        head = _FUNCTION.match(line)
        if head:
            close()
            name, start, body = _name(head[2]), int(head[1], 16), []
            continue
        instruction = _INSTRUCTION.match(line)
        if instruction and not _PADDING.match(instruction[2]):
            body.append((int(instruction[1], 16), instruction[2]))
    close()
    return dict(found)


class Comparison(NamedTuple):
    same: list[tuple[str, Function, Function]]
    changed: list[tuple[str, Function, Function]]
    only_old: list[tuple[str, Function]]
    only_new: list[tuple[str, Function]]


def compare(old: dict[str, list[Function]], new: dict[str, list[Function]]) -> Comparison:
    """Every function of ``old`` with the one of the same name in ``new``; among several with
    one name, first those whose instructions are the same."""
    result = Comparison([], [], [], [])
    for name in sorted(old.keys() | new.keys()):
        left, right = list(old.get(name, [])), list(new.get(name, []))
        for a in list(left):
            twin = next((b for b in right if b.code == a.code), None)
            if twin is not None:
                result.same.append((name, a, twin))
                left.remove(a)
                right.remove(twin)
        result.changed.extend((name, a, b) for a, b in zip(left, right))
        result.only_old.extend((name, a) for a in left[len(right) :])
        result.only_new.extend((name, b) for b in right[len(left) :])
    return result


def _short(name: str) -> str:
    name = name if len(name) <= 110 else f"{name[:60]} … {name[-45:]}"
    return "`" + name.replace("|", "\\|") + "`"


def render(result: Comparison, labels: tuple[str, str], show: Optional[list[str]] = None) -> str:
    old, new = labels
    total = len(result.same) + len(result.changed)
    moved = sum(a.start % LINE != b.start % LINE for _, a, b in result.same)
    lines = [
        f"{len(result.same)} of the {total} functions that both builds have run the same instructions in {old} and "
        f"in {new}, and {moved} of those start at another place of their {LINE}-byte line.",
        "",
        f"| other instructions | in {old} | in {new} |",
        "| :--- | ---: | ---: |",
    ]
    lines += [f"| {_short(name)} | {len(a.code):,} | {len(b.code):,} |" for name, a, b in result.changed]
    lines += [f"| {_short(name)} | {len(a.code):,} | - |" for name, a in result.only_old]
    lines += [f"| {_short(name)} | - | {len(b.code):,} |" for name, b in result.only_new]
    if show:
        lines += ["", f"| function | instructions | starts at, in {old} | in {new} |", "| :--- | ---: | ---: | ---: |"]
        for name, a, b in result.same + result.changed:
            if any(re.search(pattern, name) for pattern in show):
                size = f"{len(a.code):,}" if a.code == b.code else f"{len(a.code):,} → {len(b.code):,}, other ones"
                lines.append(f"| {_short(name)} | {size} | {a.start % LINE} | {b.start % LINE} |")
    return "\n".join(lines)


def disassemble(path: str, objdump: str) -> str:
    argv = [objdump, "-d", "-C", "--no-show-raw-insn", path]
    return subprocess.run(argv, capture_output=True, text=True, check=True).stdout


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("old", help="a binary or a shared library with its symbols")
    parser.add_argument("new", help="the other build of the same crate")
    parser.add_argument("--labels", nargs=2, default=("the first", "the second"), metavar=("OLD", "NEW"))
    parser.add_argument("--show", nargs="+", metavar="PATTERN", help="also list the functions whose name matches it")
    parser.add_argument("--objdump", default="objdump", help="the disassembler (default: objdump)")
    args = parser.parse_args(argv)
    old, new = (functions(disassemble(path, args.objdump)) for path in (args.old, args.new))
    if not old or not new:
        parser.error("one of the files has no function symbols")
    print(render(compare(old, new), (args.labels[0], args.labels[1]), args.show))
    return 0


if __name__ == "__main__":
    sys.exit(main())
