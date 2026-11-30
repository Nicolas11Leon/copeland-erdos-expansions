"""The prime-concatenation residue r_b(n) = b^{d_b(n)} mod p_n and its algebraic structure.

d_b(n) is the number of base-b digits in the concatenation of the first n primes, so for
b = 10, d(n) is the position of the last digit of p_n in the Copeland-Erdos constant
(A068670) and r(n) = 10^{d(n)} mod p_n is p_n times the fractional part of 10^{d(n)}/p_n.
"""
from __future__ import annotations

from .constant import cumulative_digit_counts, first_primes


def residues(n_terms: int, base: int = 10) -> tuple[list[int], list[int], list[int]]:
    """(primes, d_b(n), r_b(n)) for n = 1..n_terms."""
    ps = first_primes(n_terms)
    ds = cumulative_digit_counts(ps, base)
    return ps, ds, [pow(base, d, p) for p, d in zip(ps, ds)]


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p) for an odd prime p, by Euler's criterion."""
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def ten_is_square_mod(p: int) -> bool:
    """(10/p) = +1  <=>  p = +-1, +-3, +-9, +-13 (mod 40)   (paper: quadratic character)."""
    return p % 40 in (1, 3, 9, 13, 27, 31, 37, 39)


def multiplicative_order(a: int, p: int) -> int:
    """Order of a modulo the prime p (a not divisible by p)."""
    m, x, q = p - 1, p - 1, 2
    factors = set()
    while q * q <= x:
        while x % q == 0:
            factors.add(q)
            x //= q
        q += 1
    if x > 1:
        factors.add(x)
    for f in factors:
        while m % f == 0 and pow(a, m // f, p) == 1:
            m //= f
    return m


def rounding_identity_holds(p: int, d: int) -> bool:
    """10^d - round(10^d/p) * p equals the centred residue (paper: the residue is the rounding error)."""
    r = pow(10, d, p)
    a = (2 * 10**d + p) // (2 * p)
    return 10**d - a * p == (r if 2 * r < p else r - p)
