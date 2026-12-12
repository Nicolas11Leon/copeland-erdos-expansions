"""Big-integer benchmark, Python side: CPython int and gmpy2 (GMP).

Same inputs as the Rust side (splitmix64), same operations, same output format:
    op  digits  library  seconds  sha256(result)
"""

from __future__ import annotations

import hashlib
import math
import sys
import time

import gmpy2

sys.set_int_max_str_digits(0)  # benchmark script only (never library code)
sys.setrecursionlimit(10_000)

MASK = (1 << 64) - 1
SIZES = (10**3, 10**4, 10**5, 10**6, 10**7)
E_SIZES = (10**3, 10**4, 10**5, 10**6)
CAP = 1.0  # seconds: past this, larger sizes are skipped for that library and operation


class SplitMix64:
    def __init__(self, seed: int) -> None:
        self.state = seed & MASK

    def next(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)


def bits_for(digits: int) -> int:
    return math.ceil(digits * math.log2(10))


def rand_int(bits: int, seed: int) -> int:
    """Exactly ``bits`` bits: little-endian words from splitmix64, top bit set."""
    rng = SplitMix64(seed)
    words = (bits + 63) // 64
    raw = b"".join(rng.next().to_bytes(8, "little") for _ in range(words))
    n = int.from_bytes(raw, "little") & ((1 << bits) - 1)
    return n | (1 << (bits - 1))


def rand_dec(digits: int, seed: int) -> str:
    """``digits`` decimal digits, 19 per splitmix64 word, first digit non-zero."""
    rng = SplitMix64(seed)
    chunks = []
    total = 0
    while total < digits:
        chunks.append(f"{rng.next() % 10**19:019d}")
        total += 19
    s = "".join(chunks)[:digits]
    return ("7" + s[1:]) if s[0] == "0" else s


def le_bytes(n: int) -> bytes:
    return int(n).to_bytes((int(n).bit_length() + 7) // 8, "little")


def digest(result: object) -> str:
    h = hashlib.sha256()
    if isinstance(result, str):
        h.update(result.encode("ascii"))
    elif isinstance(result, tuple):
        h.update(le_bytes(result[0]))
        h.update(b"|")
        h.update(le_bytes(result[1]))
    else:
        h.update(le_bytes(result))  # type: ignore[arg-type]
    return h.hexdigest()


def bench(f):
    t0 = time.perf_counter()
    r = f()
    t = time.perf_counter() - t0
    if t >= 0.5:
        return t, r
    reps = max(1, int(0.25 / max(t, 1e-9)))
    best = math.inf
    for _ in range(3):
        t0 = time.perf_counter()
        for _ in range(reps):
            f()
        best = min(best, (time.perf_counter() - t0) / reps)
    return best, r


def split_e(a: int, b: int, one):
    """``(P, Q)`` with ``Q = b!/a!``, ``P/Q = sum_{k=a+1}^{b} a!/k!`` (as in ceexp.intervals)."""
    if b - a == 1:
        return one, one * b
    m = (a + b) // 2
    p1, q1 = split_e(a, m, one)
    p2, q2 = split_e(m, b, one)
    return p1 * q2 + p2, q1 * q2


def e_terms(digits: int) -> int:
    """Smallest N with log10(N!) >= digits + 10."""
    acc, n = 0.0, 1
    while acc < digits + 10:
        n += 1
        acc += math.log10(n)
    return n


def e_digits(digits: int, one, ten_pow, to_str) -> str:
    n = e_terms(digits)
    p, q = split_e(0, n, one)
    return to_str(((q + p) * ten_pow(digits)) // q)


LIBS = {
    "python-int": {
        "conv": lambda b: lambda: int.from_bytes(b.to_bytes((b.bit_length() + 7) // 8, "little"), "little"),
        "wrap": int,
        "mul": lambda a, b: lambda: a * b,
        "divrem": lambda n, d: lambda: divmod(n, d),
        "gcd": lambda a, b: lambda: math.gcd(a, b),
        "isqrt": lambda n: lambda: math.isqrt(n),
        "from_dec": lambda s: lambda: int(s),
        "to_dec": lambda x: lambda: str(x),
        "e": lambda d: lambda: e_digits(d, 1, lambda k: 10**k, str),
    },
    "gmpy2": {
        "conv": lambda b: lambda: int(gmpy2.mpz(b)),
        "wrap": gmpy2.mpz,
        "mul": lambda a, b: lambda: a * b,
        "divrem": lambda n, d: lambda: gmpy2.f_divmod(n, d),
        "gcd": lambda a, b: lambda: gmpy2.gcd(a, b),
        "isqrt": lambda n: lambda: gmpy2.isqrt(n),
        "from_dec": lambda s: lambda: gmpy2.mpz(s),
        "to_dec": lambda x: lambda: x.digits(10),
        "e": lambda d: lambda: e_digits(d, gmpy2.mpz(1), lambda k: gmpy2.mpz(10) ** k, lambda x: x.digits(10)),
    },
}


def main() -> None:
    only = set(sys.argv[1:])
    for lib, ops in LIBS.items():
        if only and lib not in only:
            continue
        w = ops["wrap"]
        skipped: set[str] = set()

        def run(op: str, digits: int, make) -> None:
            if op in skipped:
                print(f"{op}\t{digits}\t{lib}\tskip\t-", flush=True)
                return
            t, r = bench(make())
            print(f"{op}\t{digits}\t{lib}\t{t:.6g}\t{digest(r)}", flush=True)
            if t > CAP:
                skipped.add(op)

        for digits in SIZES:
            bits = bits_for(digits)
            a, b = rand_int(bits, 1), rand_int(bits, 2)
            n2 = rand_int(2 * bits, 3)
            s = rand_dec(digits, 4)
            x = int(s)
            run("conv", digits, lambda: ops["conv"](a))
            run("mul", digits, lambda: ops["mul"](w(a), w(b)))
            run("divrem", digits, lambda: ops["divrem"](w(n2), w(a)))
            run("gcd", digits, lambda: ops["gcd"](w(a), w(b)))
            run("isqrt", digits, lambda: ops["isqrt"](w(n2)))
            run("from_dec", digits, lambda: ops["from_dec"](s))
            run("to_dec", digits, lambda: ops["to_dec"](w(x)))
        for digits in E_SIZES:
            run("e", digits, lambda: ops["e"](digits))


if __name__ == "__main__":
    main()
