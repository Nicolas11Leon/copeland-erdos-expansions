"""Command-line interface for ceexp."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .benchmark import EXPANSIONS, _champernowne_digits, main as bench_main
from .constant import copeland_erdos_digits
from .expansions import certified_interval, greedy_egyptian
from .residue import multiplicative_order
from .verify import verify_bfile

CLI_EXPANSIONS = {**EXPANSIONS, "greedy": greedy_egyptian}


def _load_digits_file(path: Path, limit: int | None) -> str:
    raw = path.read_text(encoding="utf-8").strip()
    if "." in raw:
        raw = raw.split(".", 1)[1]
    digits = re.sub(r"\D", "", raw)
    if not digits:
        raise ValueError(f"No decimal digits found in {path}")
    return digits[:limit] if limit is not None else digits


def _cmd_certify(args: argparse.Namespace) -> int:
    if args.digits_file:
        digits = _load_digits_file(Path(args.digits_file), args.digits)
    elif args.constant == "champernowne-10":
        digits = "".join(str(d) for d in _champernowne_digits(args.digits, 10))
    else:
        digits = copeland_erdos_digits(args.digits)

    exp_fn = CLI_EXPANSIONS[args.expansion]
    terms = certified_interval(exp_fn, digits)
    shown = terms[: args.limit] if args.limit else terms
    print(f"Certified {len(terms)} terms ({args.expansion}, N={len(digits)} digits):")
    print(", ".join(str(t) for t in shown))
    return 0


def _cmd_order(args: argparse.Namespace) -> int:
    val = multiplicative_order(args.a, args.p)
    print(f"ord_{args.p}({args.a}) = {val}")
    return 0


def _cmd_verify(args: argparse.Namespace) -> int:
    if args.digits_file:
        digits = _load_digits_file(Path(args.digits_file), args.digits)
    elif args.constant == "champernowne-10":
        digits = "".join(str(d) for d in _champernowne_digits(args.digits, 10))
    else:
        digits = copeland_erdos_digits(args.digits)

    exp_fn = CLI_EXPANSIONS[args.expansion]
    ok, checked, mismatch = verify_bfile(Path(args.bfile), exp_fn, digits)
    if ok:
        print(f"OK: {checked} terms in {args.bfile} match certified {args.expansion}.")
        return 0
    print(f"FAIL: mismatch at term {mismatch} (checked {checked} terms).")
    return 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ceexp",
        description="Interval-certified expansions and precision benchmarks.",
    )
    parser.add_argument("--version", action="version", version=f"ceexp {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_cert = sub.add_parser("certify", help="Interval-certify an expansion of a constant.")
    p_cert.add_argument(
        "--expansion",
        choices=sorted(CLI_EXPANSIONS.keys()),
        default="engel",
        help="Expansion type (default: engel).",
    )
    p_cert.add_argument(
        "--constant",
        choices=("copeland-erdos", "champernowne-10"),
        default="copeland-erdos",
        help="Built-in constant when --digits-file is omitted.",
    )
    p_cert.add_argument(
        "--digits-file",
        help="Path to a text file containing fractional digits (0.xxxx or xxxx).",
    )
    p_cert.add_argument(
        "--digits",
        type=int,
        default=5000,
        help="Number of decimal digits to use (default: 5000).",
    )
    p_cert.add_argument(
        "--limit",
        type=int,
        default=20,
        help="Maximum number of certified terms to print (0 = all, default: 20).",
    )
    p_cert.set_defaults(func=_cmd_certify)

    p_bench = sub.add_parser("bench", help="Run the precision-failure benchmark.")
    p_bench.add_argument("n_digits", nargs="?", type=int, default=50_000)
    p_bench.add_argument("--memory", action="store_true", help="Measure peak KB separately.")
    p_bench.add_argument("--output", help="Optional path to save the JSON report.")

    p_ord = sub.add_parser("order", help="Compute multiplicative order of a mod prime p.")
    p_ord.add_argument("a", type=int)
    p_ord.add_argument("p", type=int)
    p_ord.set_defaults(func=_cmd_order)

    p_ver = sub.add_parser("verify", help="Verify an OEIS b-file against certified_interval.")
    p_ver.add_argument("--bfile", required=True, help="Path to the OEIS b-file.")
    p_ver.add_argument(
        "--expansion",
        choices=sorted(CLI_EXPANSIONS.keys()),
        default="engel",
    )
    p_ver.add_argument(
        "--constant",
        choices=("copeland-erdos", "champernowne-10"),
        default="copeland-erdos",
    )
    p_ver.add_argument("--digits-file", help="Optional custom digits file.")
    p_ver.add_argument("--digits", type=int, default=5000)
    p_ver.set_defaults(func=_cmd_verify)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    if args.command == "bench":
        bench_argv = ["ceexp-bench", str(args.n_digits)]
        if args.memory:
            bench_argv.append("--memory")
        if args.output:
            bench_argv.extend(["--output", args.output])
        old_argv = sys.argv
        try:
            sys.argv = bench_argv
            bench_main()
        finally:
            sys.argv = old_argv
        return 0
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
