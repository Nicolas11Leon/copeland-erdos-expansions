"""Command-line interface for ceexp."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from collections.abc import Sequence

from . import __version__
from .benchmark import EXPANSIONS, _champernowne_digits, main as bench_main
from .constant import copeland_erdos_digits, int_to_digits
from .expansions import certified_interval, greedy_egyptian
from .residue import multiplicative_order
from .verify import BFileFormatError, verify_bfile

CLI_EXPANSIONS = {**EXPANSIONS, "greedy": greedy_egyptian}


class CLIInputError(ValueError):
    """Raised when CLI user input (e.g. digits file format) is invalid."""


def _load_digits_file(
    path: Path, limit: int | None, *, strip_integer_part: bool = False
) -> str:
    try:
        raw = path.read_text(encoding="utf-8").strip()
    except UnicodeDecodeError as exc:
        raise CLIInputError(f"File {path} is not valid UTF-8: {exc}") from exc
    if not raw:
        raise CLIInputError(f"No decimal digits found in {path}")
    if not re.fullmatch(r"[0-9\s.]+", raw) or raw.count(".") > 1:
        raise CLIInputError(
            f"Invalid characters or unsupported number format in {path}; "
            "expected plain decimal digits (optionally prefixed with '0.' and whitespace)."
        )
    if "." in raw:
        int_part, frac_part = raw.split(".", 1)
        int_digits = re.sub(r"\s+", "", int_part)
        if int_digits and set(int_digits) != {"0"} and not strip_integer_part:
            raise CLIInputError(
                f"Non-zero integer part {int_digits!r} in {path}; "
                "expansions operate on (0, 1). Pass --strip-integer-part to use the fractional part."
            )
        raw = frac_part
    digits = re.sub(r"\s+", "", raw)
    if not digits:
        raise CLIInputError(f"No decimal digits found in {path}")
    if limit is not None and limit > len(digits):
        print(
            f"WARNING: requested {limit} digits, but {path} contains only {len(digits)} digits; "
            f"using N={len(digits)}.",
            file=sys.stderr,
        )
    return digits[:limit] if limit is not None else digits


def _resolve_digits(args: argparse.Namespace) -> str:
    if args.digits is not None and args.digits <= 0:
        raise CLIInputError("--digits must be a positive integer")
    if args.digits_file:
        return _load_digits_file(
            Path(args.digits_file),
            args.digits,
            strip_integer_part=getattr(args, "strip_integer_part", False),
        )
    n_digits = 5000 if args.digits is None else args.digits
    if args.constant == "champernowne-10":
        return "".join(str(d) for d in _champernowne_digits(n_digits, 10))
    return copeland_erdos_digits(n_digits)


def _fmt_int(n: int) -> str:
    return f"-{int_to_digits(-n)}" if n < 0 else int_to_digits(n)


def _cmd_certify(args: argparse.Namespace) -> int:
    if args.limit < 0:
        raise CLIInputError("--limit must be non-negative")
    digits = _resolve_digits(args)
    exp_fn = CLI_EXPANSIONS[args.expansion]
    terms = certified_interval(exp_fn, digits)
    shown = terms[: args.limit] if args.limit else terms
    print(f"Certified {len(terms)} terms ({args.expansion}, N={len(digits)} digits):")
    print(", ".join(_fmt_int(t) for t in shown))
    return 0


def _cmd_order(args: argparse.Namespace) -> int:
    try:
        val = multiplicative_order(args.a, args.p)
    except ValueError as exc:
        raise CLIInputError(str(exc)) from exc
    print(f"ord_{args.p}({args.a}) = {val}")
    return 0


def _cmd_verify(args: argparse.Namespace) -> int:
    digits = _resolve_digits(args)
    exp_fn = CLI_EXPANSIONS[args.expansion]
    res = verify_bfile(
        Path(args.bfile),
        exp_fn,
        digits,
        expected_offset=args.offset,
    )
    print(f"{res.status}: {res.detail}")
    if res.status == "OK":
        return 0
    if res.status == "PARTIAL":
        return 2
    return 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ceexp",
        description="Interval-certified expansions and precision benchmarks.",
        epilog='Tip: install optional GMP acceleration with `pip install "ceexp[fast]"` (gmpy2).',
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
        "--strip-integer-part",
        action="store_true",
        help="Allow and discard a non-zero integer part before '.' in --digits-file.",
    )
    p_cert.add_argument(
        "--digits",
        type=int,
        default=None,
        help="Number of decimal digits to use (default: all digits for --digits-file, 5000 otherwise).",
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
    p_ver.add_argument("--strip-integer-part", action="store_true")
    p_ver.add_argument(
        "--digits",
        type=int,
        default=None,
        help="Number of decimal digits to use (default: all digits for --digits-file, 5000 otherwise).",
    )
    p_ver.add_argument(
        "--offset",
        type=int,
        default=None,
        help="Require consecutive b-file indices starting at OFFSET (default: 0 for continued_fraction, 1 otherwise).",
    )
    p_ver.set_defaults(func=_cmd_verify)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    try:
        if args.command == "bench":
            if args.n_digits <= 0:
                raise CLIInputError("n_digits must be a positive integer")
            bench_argv = [str(args.n_digits)]
            if args.memory:
                bench_argv.append("--memory")
            if args.output:
                bench_argv.extend(["--output", args.output])
            bench_main(bench_argv)
            return 0
        return int(args.func(args))
    except (CLIInputError, BFileFormatError, UnicodeDecodeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
