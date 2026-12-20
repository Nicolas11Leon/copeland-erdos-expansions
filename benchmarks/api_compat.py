"""Backward compatibility of the public API of ``ceexp`` between two trees (gate G-E2).

Two checks, each a comparison of a release with a candidate:

* **Surface.** ``dump`` prints, as JSON, every name in ``__all__`` of the package and of its
  public submodules, with the signature of each callable and of the public methods of each
  class. ``surface OLD NEW`` then requires every name of the release in the candidate with
  the same signature. Default values that print a memory address (``<function f at
  0x...>``) are compared without it.
* **Values.** ``golden OLD NEW`` compares two versions of ``tests/fixtures/api_golden.json``,
  the corpus of results of the whole public API that ``tests/test_api_golden.py`` checks on
  every backend: every case of the release must be in the candidate with the same value.

Both comparisons list what the candidate adds, and exit with 1 when something of the
release is missing or changed:

    CEEXP_BACKEND=stdlib python3 benchmarks/api_compat.py dump --src /path/to/4.0.0/src > old.json
    CEEXP_BACKEND=stdlib python3 benchmarks/api_compat.py dump --src src > new.json
    python3 benchmarks/api_compat.py surface old.json new.json
    git show v4.0.0:tests/fixtures/api_golden.json > golden-4.0.0.json
    python3 benchmarks/api_compat.py golden golden-4.0.0.json tests/fixtures/api_golden.json
"""

from __future__ import annotations

import argparse
import importlib
import inspect
import json
import pkgutil
import re
import sys
from typing import Any

_ADDRESS = re.compile(r" at 0x[0-9a-fA-F]+")


def surface() -> dict[str, str]:
    """The public names of the importable ``ceexp`` with their signatures."""
    import ceexp

    out: dict[str, str] = {}
    modules = ["ceexp"] + sorted(
        m.name
        for m in pkgutil.walk_packages(ceexp.__path__, "ceexp.")
        if not any(part.startswith("_") for part in m.name.split(".")[1:])
    )
    for name in modules:
        try:
            module = importlib.import_module(name)
        except Exception as exc:  # an optional dependency is missing
            out[name] = f"<import error {type(exc).__name__}>"
            continue
        for attr in getattr(module, "__all__", []):
            obj = getattr(module, attr, None)
            out[f"{name}.{attr}"] = _signature(obj) if callable(obj) else type(obj).__name__
            if inspect.isclass(obj):
                for method, value in vars(obj).items():
                    if not method.startswith("_") and callable(value):
                        out[f"{name}.{attr}.{method}"] = _signature(value)
    return out


def _signature(obj: Any) -> str:
    try:
        return str(inspect.signature(obj))
    except (TypeError, ValueError):
        return "<no signature>"


def compare_surfaces(old: dict[str, str], new: dict[str, str]) -> dict[str, list[str]]:
    """The names of ``old`` missing from ``new``, those whose signature changed (memory
    addresses aside), and those that ``new`` adds."""
    return {
        "missing": sorted(k for k in old if k not in new),
        "changed": sorted(k for k in old if k in new and _ADDRESS.sub("", old[k]) != _ADDRESS.sub("", new[k])),
        "added": sorted(k for k in new if k not in old),
    }


def compare_golden(old: dict[str, Any], new: dict[str, Any]) -> dict[str, list[str]]:
    """The cases of the corpus ``old`` missing from ``new``, those whose value changed,
    and those that ``new`` adds."""
    if old.get("schema_version") != new.get("schema_version"):
        raise ValueError(f"schema versions differ: {old.get('schema_version')} and {new.get('schema_version')}")
    a, b = old["cases"], new["cases"]
    return {
        "missing": sorted(k for k in a if k not in b),
        "changed": sorted(k for k in a if k in b and a[k] != b[k]),
        "added": sorted(k for k in b if k not in a),
    }


def _report(what: str, total: int, result: dict[str, list[str]]) -> int:
    print(
        f"{what}: {total} in the release; missing {len(result['missing'])}, "
        f"changed {len(result['changed'])}, added {len(result['added'])}"
    )
    for kind in ("missing", "changed", "added"):
        for name in result[kind]:
            print(f"  {kind}: {name}")
    return 1 if result["missing"] or result["changed"] else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Backward compatibility of the public API of ceexp.")
    sub = parser.add_subparsers(dest="command", required=True)
    dump = sub.add_parser("dump", help="print the public surface of ceexp as JSON")
    dump.add_argument("--src", help="src folder to import ceexp from, ahead of sys.path")
    for name in ("surface", "golden"):
        p = sub.add_parser(name, help=f"compare two {name} files: release, then candidate")
        p.add_argument("old")
        p.add_argument("new")
    args = parser.parse_args(argv)
    if args.command == "dump":
        if args.src:
            sys.path.insert(0, args.src)
        json.dump(surface(), sys.stdout, indent=0, sort_keys=True)
        print()
        return 0
    with open(args.old, encoding="utf-8") as f:
        old = json.load(f)
    with open(args.new, encoding="utf-8") as f:
        new = json.load(f)
    if args.command == "surface":
        return _report("public names", len(old), compare_surfaces(old, new))
    return _report("golden cases", len(old["cases"]), compare_golden(old, new))


if __name__ == "__main__":
    sys.exit(main())
