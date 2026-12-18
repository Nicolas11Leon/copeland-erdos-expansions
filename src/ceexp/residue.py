"""The prime-concatenation residue r_b(n) = b^{d_b(n)} mod p_n and its algebraic structure.

d_b(n) is the number of base-b digits in the concatenation of the first n primes, so for
b = 10, d(n) is the position of the last digit of p_n in the Copeland-Erdos constant
(A068670) and r(n) = 10^{d(n)} mod p_n is p_n times the fractional part of 10^{d(n)}/p_n.
"""
from __future__ import annotations

import math
import random

from . import _backend
from .constant import cumulative_digit_counts, first_primes

# The Rust kernels of ceexp-core (contract version 10) compute the primality test, the
# prime factors, the multiplicative order, the Legendre symbol and the residues of this
# module when the Rust backend is active and every argument is an exact int. They refuse
# the arguments that this module rejects; the Python code then runs and raises its own
# error. This module does not use gmpy2, so the kernels have no size threshold.


# Prime-concatenation residue r_b(n) = b^{d_b(n)} mod p_n (Nicolian residue / Residuo Nicoliano).
def residues(n_terms: int, base: int = 10) -> tuple[list[int], list[int], list[int]]:
    """(primes, d_b(n), r_b(n)) for n = 1..n_terms."""
    ps = first_primes(n_terms)
    if type(base) is int:
        native = _backend.call_native("concatenation_residues", ps, base)
        if native is not None:
            counts, residues_ = native
            return ps, counts, residues_
    ds = cumulative_digit_counts(ps, base)
    return ps, ds, [pow(base, d, p) for p, d in zip(ps, ds)]


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p) for an odd prime p, by Euler's criterion.

    Primality of p is verified deterministically below 2^64 (12-base Miller-Rabin)
    and via Baillie-PSW (strong probable prime) for p >= 2^64.
    """
    if type(a) is int and type(p) is int:
        native = _backend.call_native("legendre_symbol", a, p)
        if native is not None:
            return int(native)
    if p < 3 or p % 2 == 0 or not _is_prime_mr(p):
        raise ValueError(f"p must be an odd prime, got {p}")
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def ten_is_square_mod(p: int) -> bool:
    """(10/p) = +1  <=>  p = +-1, +-3, +-9, +-13 (mod 40)   (paper: quadratic character)."""
    return p % 40 in (1, 3, 9, 13, 27, 31, 37, 39)


_DET_MR12_LIMIT = 1 << 64  # Below 2^64, 12-base MR is strictly deterministic; above, run BPSW.


def _jacobi(a: int, n: int) -> int:
    """Jacobi symbol (a/n) for odd n >= 3."""
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas_prp(n: int) -> bool:
    """Strong Lucas probable prime test with Selfridge Method A parameters."""
    root = math.isqrt(n)
    if root * root == n:
        return False
    d_param = 5
    while True:
        j = _jacobi(d_param, n)
        if j == -1:
            break
        if j == 0:
            return math.gcd(abs(d_param), n) == n
        d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
    q_param = (1 - d_param) // 4
    d_odd = n + 1
    s = 0
    while d_odd % 2 == 0:
        d_odd //= 2
        s += 1
    u, v, qk = 1, 1, q_param % n
    for bit in bin(d_odd)[3:]:
        u = (u * v) % n
        v = (v * v - 2 * qk) % n
        qk = (qk * qk) % n
        if bit == "1":
            u_next = u + v
            if u_next & 1:
                u_next += n
            v_next = d_param * u + v
            if v_next & 1:
                v_next += n
            u = (u_next >> 1) % n
            v = (v_next >> 1) % n
            qk = (qk * q_param) % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = (qk * qk) % n
        if v == 0:
            return True
    return False


def _is_prime_mr(n: int) -> bool:
    """Deterministic primality below 2^64 (12-base MR) and Baillie-PSW strong probable prime for n >= 2^64."""
    if type(n) is int:
        native = _backend.call_native("is_probable_prime", n)
        if native is not None:
            return bool(native)
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    if n < _DET_MR12_LIMIT:
        return True
    return _strong_lucas_prp(n)


def _pollard_rho(n: int, rng: random.Random) -> int:
    if n % 2 == 0:
        return 2
    while True:
        c = rng.randrange(1, n)
        x = rng.randrange(2, n)
        y = x
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d


def _prime_factors(n: int) -> set[int]:
    if type(n) is int:
        native = _backend.call_native("prime_factors", n)
        if native is not None:
            return set(native)
    factors: set[int] = set()
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        while n % p == 0:
            factors.add(p)
            n //= p
    # Small trial division up to 10^4 before falling back to Pollard's rho.
    q = 41
    while q * q <= n and q <= 10_000:
        while n % q == 0:
            factors.add(q)
            n //= q
        q += 2
    if n == 1:
        return factors
    rng = random.Random(0xC0FFEE)
    stack = [n]
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        if _is_prime_mr(x):
            factors.add(x)
            continue
        d = _pollard_rho(x, rng)
        stack.append(d)
        stack.append(x // d)
    return factors


def multiplicative_order(a: int, p: int) -> int:
    """Order of a modulo the prime p (a not divisible by p), using Pollard's rho.

    Primality of p and of factors of p - 1 is verified deterministically below 2^64
    and via Baillie-PSW (strong probable prime) for integers >= 2^64.
    """
    if type(a) is int and type(p) is int:
        native = _backend.call_native("multiplicative_order", a, p)
        if native is not None:
            return int(native)
    if p < 2 or not _is_prime_mr(p):
        raise ValueError(f"p must be prime, got {p}")
    if a % p == 0:
        raise ValueError(f"a={a} is divisible by p={p}")
    m = p - 1
    for f in _prime_factors(m):
        while m % f == 0 and pow(a, m // f, p) == 1:
            m //= f
    return m


def rounding_identity_holds(p: int, d: int) -> bool:
    """10^d - round(10^d/p) * p equals the centred residue (paper: the residue is the rounding error)."""
    r = pow(10, d, p)
    a = (2 * 10**d + p) // (2 * p)
    return bool(10**d - a * p == (r if 2 * r < p else r - p))
