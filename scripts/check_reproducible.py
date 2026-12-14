"""Check that two builds of the same sources gave identical wheels (#264, ADR-0010).

    python scripts/check_reproducible.py FIRST_DIR SECOND_DIR

Both directories must hold wheels with the same file names, and each pair must be
identical byte for byte. The script prints the SHA-256 of every wheel. When a pair
differs, it lists the archive members whose contents, order or zip metadata differ,
which locates the source of the difference (a timestamp, a path, a linker stamp).
"""

from __future__ import annotations

import hashlib
import sys
import zipfile
from pathlib import Path


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _differences(first: Path, second: Path) -> list[str]:
    """Describe how two wheels with different bytes differ, member by member."""
    with zipfile.ZipFile(first) as a, zipfile.ZipFile(second) as b:
        left = {info.filename: info for info in a.infolist()}
        right = {info.filename: info for info in b.infolist()}
        lines = [f"only in the first build: {name}" for name in sorted(left.keys() - right.keys())]
        lines += [f"only in the second build: {name}" for name in sorted(right.keys() - left.keys())]
        for name in sorted(left.keys() & right.keys()):
            x, y = left[name], right[name]
            if a.read(name) != b.read(name):
                lines.append(f"contents differ: {name}")
            elif (x.date_time, x.external_attr, x.compress_type) != (y.date_time, y.external_attr, y.compress_type):
                lines.append(f"zip metadata differ: {name} ({x.date_time} against {y.date_time})")
        if [info.filename for info in a.infolist()] != [info.filename for info in b.infolist()]:
            lines.append("the members are stored in a different order")
    return lines or ["the archives differ outside their members (zip headers or comment)"]


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    first_dir, second_dir = (Path(arg) for arg in argv)
    first = {path.name: path for path in first_dir.glob("*.whl")}
    second = {path.name: path for path in second_dir.glob("*.whl")}
    if not first or first.keys() != second.keys():
        print(f"the builds gave different wheels: {sorted(first)} and {sorted(second)}", file=sys.stderr)
        return 1
    identical = True
    for name in sorted(first):
        digest, other = _digest(first[name]), _digest(second[name])
        print(f"{digest}  {name}")
        if digest != other:
            identical = False
            print(f"{other}  {name} (second build) differs:")
            for line in _differences(first[name], second[name]):
                print(f"  {line}")
    return 0 if identical else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
