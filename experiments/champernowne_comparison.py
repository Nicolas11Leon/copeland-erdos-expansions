"""Certified Engel and Pierce comparison of concatenation-normal constants.

Compares Copeland-Erdos (base 10 and base 2), the 1-prefixed variant
C1 = (1 + C)/10, Champernowne (base 10 and base 2), and random controls
using interval-certified expansions from ``ceexp``.
"""

from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import (  # noqa: E402
    certified_interval,
    concatenation_digits,
    copeland_erdos_digits,
    digits_in_base,
    engel,
    pierce,
)

# Guard bits added beyond ceil(n_digits * log2(10)) so binary-to-decimal
# truncation error (< 2^-B) is strictly smaller than 10^-n_digits.
BINARY_GUARD_BITS = 64


def binary_bits_to_decimal_str(bits: list[int], n_digits: int) -> str:
    """Convert binary fractional bits 0.b1 b2 ... into n_digits base-10 digits."""
    sys.set_int_max_str_digits(max(10000, n_digits + 100))
    n_bits = len(bits)
    numerator = 0
    for bit in bits:
        numerator = (numerator << 1) | bit
    scaled = (numerator * (10**n_digits)) >> n_bits
    return str(scaled).zfill(n_digits)


def champernowne_digits(n_digits: int, base: int = 10) -> list[int]:
    """Return the first n_digits digits of the base-`base` Champernowne constant."""
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k, base))
        k += 1
    return out[:n_digits]


def analyze_expansion(terms: list[int]) -> dict[str, object]:
    """Compute run-length, growth rate ln(a_k)/k, and approximation metrics."""
    n = len(terms)
    repetitions = sum(1 for i in range(1, n) if terms[i] == terms[i - 1])

    runs: list[dict[str, int]] = []
    run_start = 0
    for i in range(1, n + 1):
        if i == n or terms[i] != terms[run_start]:
            length = i - run_start
            if length >= 2:
                runs.append(
                    {
                        "start_1based": run_start + 1,
                        "end_1based": i,
                        "length": length,
                        "value": terms[run_start],
                    }
                )
            run_start = i

    max_run = max((r["length"] for r in runs), default=1)

    log_a = [math.log(t) for t in terms]
    checkpoints = [k for k in (50, 100, 200, 300, 500, 600, 800) if k <= n]
    growth = {str(k): round(log_a[k - 1] / k, 4) for k in checkpoints}

    # For Engel: q_k = prod_{j=1}^k a_j, and |x - p_k/q_k| ~ 1/(q_k * a_{k+1}),
    # giving effective step irrationality exponent 1 + ln(a_{k+1}) / ln(q_k).
    cum_log_q = 0.0
    max_step_mu = 0.0
    max_step_mu_k = 0
    for k in range(1, n):
        cum_log_q += log_a[k - 1]
        if cum_log_q > 0:
            mu_k = 1.0 + log_a[k] / cum_log_q
            if mu_k > max_step_mu:
                max_step_mu = mu_k
                max_step_mu_k = k

    return {
        "terms_certified": n,
        "first_10": terms[:10],
        "repetitions": repetitions,
        "max_run_length": max_run,
        "runs_ge_2": runs,
        "ln_ak_over_k": growth,
        "max_step_mu": round(max_step_mu, 4),
        "max_step_mu_k": max_step_mu_k,
    }


def build_constants(n_digits: int) -> dict[str, str]:
    """Build decimal digit strings for all compared constants."""
    c_digits = "".join(str(d) for d in copeland_erdos_digits(n_digits))
    c1_digits = ("1" + c_digits)[:n_digits]
    champ10_digits = "".join(str(d) for d in champernowne_digits(n_digits, 10))

    n_bits = math.ceil(n_digits * math.log2(10)) + BINARY_GUARD_BITS
    champ2_bits = champernowne_digits(n_bits, 2)
    champ2_digits = binary_bits_to_decimal_str(champ2_bits, n_digits)

    ce2_bits = concatenation_digits(n_bits, 2)
    ce2_digits = binary_bits_to_decimal_str(ce2_bits, n_digits)

    constants = {
        "copeland_erdos_10": c_digits,
        "copeland_erdos_10_prefix1": c1_digits,
        "champernowne_10": champ10_digits,
        "champernowne_2": champ2_digits,
        "copeland_erdos_2": ce2_digits,
    }
    for seed in (1, 2, 3):
        rng = random.Random(seed)
        constants[f"random_seed_{seed}"] = "".join(
            str(rng.randrange(10)) for _ in range(n_digits)
        )
    return constants


def main() -> None:
    n_digits = int(sys.argv[1]) if len(sys.argv) > 1 else 200_000
    t0 = time.monotonic()
    constants = build_constants(n_digits)
    print(f"Built {len(constants)} constants at N={n_digits:,} digits in {time.monotonic() - t0:.2f}s")

    results: dict[str, object] = {"n_digits": n_digits, "constants": {}}
    for name, digits in constants.items():
        entry: dict[str, object] = {"prefix_20": f"0.{digits[:20]}"}
        for exp_name, exp_fn in (("engel", engel), ("pierce", pierce)):
            t_start = time.monotonic()
            terms = certified_interval(exp_fn, digits)
            elapsed = round(time.monotonic() - t_start, 2)
            stats = analyze_expansion(terms)
            stats["elapsed_s"] = elapsed
            entry[exp_name] = stats
            print(
                f"[{exp_name:6s}] {name:26s} "
                f"terms={stats['terms_certified']:4d} "
                f"rep={stats['repetitions']:2d} "
                f"max_run={stats['max_run_length']:2d} "
                f"ln_ak/k={stats['ln_ak_over_k']} "
                f"({elapsed:.2f}s)"
            )
        results["constants"][name] = entry

    out_path = ROOT / "experiments" / "results" / "champernowne_comparison.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Saved results to {out_path}")


if __name__ == "__main__":
    main()
