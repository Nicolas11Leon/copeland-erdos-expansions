"""Variants across bases, sequences, and arithmetic profile of denominators.

Tests:
1. Certified Engel and Pierce expansions (N = 200,000 decimal digits) for:
   - Odd-prime concatenation (0.357111317...)
   - Composite-number concatenation (0.4689101214...)
   - Square-number concatenation (0.149162536...)
   - Base-b Copeland-Erdos constants for b in {3, 5, 16}
   - Base-b Champernowne constants for b in {3, 5, 16}
2. Arithmetic profile (primality, divisibility by 2, 3, 5, 7) of Engel and
   Pierce denominators of C vs. a random control.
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
    primes_up_to,
)

# Guard digits in base b so truncation error (< b^-n_b) is strictly < 10^-n_digits.
BASE_GUARD_DIGITS = 64
HORNER_LEAF_SIZE = 64


def digits_to_int_dc(
    digits: list[int], base: int, pow_cache: dict[int, int]
) -> int:
    """Convert big-endian base-`base` digits to int via divide-and-conquer."""
    n = len(digits)
    if n <= HORNER_LEAF_SIZE:
        acc = 0
        for d in digits:
            acc = acc * base + d
        return acc
    mid = n // 2
    right_len = n - mid
    if right_len not in pow_cache:
        pow_cache[right_len] = base**right_len
    left = digits_to_int_dc(digits[:mid], base, pow_cache)
    right = digits_to_int_dc(digits[mid:], base, pow_cache)
    return left * pow_cache[right_len] + right


def base_digits_to_decimal_str(
    digits: list[int], base: int, n_digits: int
) -> str:
    """Convert fractional base-`base` digits into n_digits base-10 digits."""
    sys.set_int_max_str_digits(max(10000, n_digits + 100))
    n_b = len(digits)
    pow_cache: dict[int, int] = {}
    numerator = digits_to_int_dc(digits, base, pow_cache)
    denom = base**n_b
    scaled = (numerator * (10**n_digits)) // denom
    return str(scaled).zfill(n_digits)


def champernowne_digits(n_digits: int, base: int = 10) -> list[int]:
    """Return the first n_digits digits of the base-`base` Champernowne constant."""
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k, base))
        k += 1
    return out[:n_digits]


def composite_digits(n_digits: int, base: int = 10) -> list[int]:
    """Concatenation of composite integers >= 4 in `base`."""
    limit = max(200, int(n_digits * 1.1))
    while True:
        prime_set = set(primes_up_to(limit))
        out: list[int] = []
        for k in range(4, limit + 1):
            if k not in prime_set:
                out.extend(digits_in_base(k, base))
                if len(out) >= n_digits:
                    return out[:n_digits]
        limit *= 2


def square_digits(n_digits: int, base: int = 10) -> list[int]:
    """Concatenation of squares k^2 (k >= 1) in `base`."""
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k * k, base))
        k += 1
    return out[:n_digits]


def analyze_expansion(terms: list[int]) -> dict[str, object]:
    """Compute run-length, growth rate ln(a_k)/k, and step-irrationality metrics."""
    n = len(terms)
    repetitions = sum(1 for i in range(1, n) if terms[i] == terms[i - 1])
    max_run = 1
    cur = 1
    for i in range(1, n):
        if terms[i] == terms[i - 1]:
            cur += 1
            if cur > max_run:
                max_run = cur
        else:
            cur = 1

    log_a = [math.log(t) for t in terms]
    checkpoints = [k for k in (50, 100, 300, 600, 800) if k <= n]
    growth = {str(k): round(log_a[k - 1] / k, 4) for k in checkpoints}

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
        "first_8": terms[:8],
        "repetitions": repetitions,
        "max_run_length": max_run,
        "ln_ak_over_k": growth,
        "max_step_mu": round(max_step_mu, 4),
        "max_step_mu_k": max_step_mu_k,
    }


def is_probable_prime(n: int, rng: random.Random) -> bool:
    """Miller-Rabin primality test (deterministic for small bases, 16 rounds)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(16):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def arithmetic_profile(terms: list[int], max_terms: int = 600) -> dict[str, object]:
    """Measure primality and small-prime divisibility in the first `max_terms` terms."""
    sample = terms[:max_terms]
    n = len(sample)
    rng = random.Random(42)
    primes_count = 0
    expected_primes = 0.0
    for t in sample:
        if t >= 3:
            expected_primes += 1.0 / math.log(t)
        if is_probable_prime(t, rng):
            primes_count += 1

    div_counts = {
        str(p): round(sum(1 for t in sample if t % p == 0) / n, 4)
        for p in (2, 3, 5, 7)
    }
    return {
        "sample_size": n,
        "probable_primes": primes_count,
        "expected_primes_pnt": round(expected_primes, 2),
        "divisibility_fraction": div_counts,
    }


def main() -> None:
    n_digits = int(sys.argv[1]) if len(sys.argv) > 1 else 200_000
    t0 = time.monotonic()

    c_digits = "".join(str(d) for d in copeland_erdos_digits(n_digits))
    odd_primes = c_digits[1:] + str(copeland_erdos_digits(n_digits + 1)[-1])
    comp_digits = "".join(str(d) for d in composite_digits(n_digits, 10))
    sq_digits = "".join(str(d) for d in square_digits(n_digits, 10))

    constants: dict[str, str] = {
        "odd_primes_10": odd_primes[:n_digits],
        "composites_10": comp_digits,
        "squares_10": sq_digits,
    }

    for base in (3, 5, 16):
        n_b = math.ceil(n_digits * math.log(10) / math.log(base)) + BASE_GUARD_DIGITS
        ce_b = concatenation_digits(n_b, base)
        ch_b = champernowne_digits(n_b, base)
        constants[f"copeland_erdos_{base}"] = base_digits_to_decimal_str(
            ce_b, base, n_digits
        )
        constants[f"champernowne_{base}"] = base_digits_to_decimal_str(
            ch_b, base, n_digits
        )

    print(f"Built {len(constants)} variants in {time.monotonic() - t0:.2f}s")

    results: dict[str, object] = {"n_digits": n_digits, "variants": {}, "arithmetic": {}}
    for name, digits in constants.items():
        entry: dict[str, object] = {"prefix_20": f"0.{digits[:20]}"}
        for exp_name, exp_fn in (("engel", engel), ("pierce", pierce)):
            terms = certified_interval(exp_fn, digits)
            stats = analyze_expansion(terms)
            entry[exp_name] = stats
            print(
                f"[{exp_name:6s}] {name:18s} "
                f"terms={stats['terms_certified']:4d} "
                f"rep={stats['repetitions']:2d} "
                f"max_run={stats['max_run_length']:2d} "
                f"mu={stats['max_step_mu']:6.3f} "
                f"ln_ak/k={stats['ln_ak_over_k']}"
            )
        results["variants"][name] = entry

    # Arithmetic profile of C vs random_seed_1
    rng = random.Random(1)
    rand_digits = "".join(str(rng.randrange(10)) for _ in range(n_digits))
    for label, digits in (("copeland_erdos_10", c_digits), ("random_seed_1", rand_digits)):
        results["arithmetic"][label] = {
            "engel": arithmetic_profile(certified_interval(engel, digits)),
            "pierce": arithmetic_profile(certified_interval(pierce, digits)),
        }

    out_path = ROOT / "experiments" / "results" / "variants_and_arithmetic.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Saved results to {out_path}")


if __name__ == "__main__":
    main()
