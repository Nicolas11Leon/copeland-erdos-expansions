"""Boundary gate of the interval certifiers (#308).

Intervals at the edges where a heuristic would certify a wrong cylinder, certified with
each of the five expansions on every backend installed: ``rust`` (at the level of the limb
kernels of ``ceexp-bigint`` that ``CEEXP_ASM_MODE`` allows, so the CI runs it twice, on the
runner's kernels and on the scalar mirror), ``gmpy2`` and ``stdlib``. The backends must give the
same terms and the same hashes, and every certificate must verify with
``strict_maximal=True`` (a rational point stops at ``POINT_TERMS`` terms, since its Lüroth
expansion is periodic, and skips the greedy Egyptian one, whose denominators square). The terms of the continued fraction must also be a prefix of the
continued fraction of each endpoint, in one of its two forms, computed here by Euclid's
algorithm on the endpoint alone.

- **Liouville.** The partial sums ``S_k`` of ``L = sum 10^(-j!)``, with the tail enclosed
  outward: ``[S_k, S_k + 2 * 10^(-(k+1)!)]`` holds ``L``. The trap itself is in
  ``test_liouville_interval_trap.py``.
- **Decimal and dyadic boundaries.** ``1 - 10^-N`` and ``1/2 ± 2^-N`` at the ends of the
  intervals, at and around 64-bit limb lengths.
- **Quadratic units.** The root of ``t^2 - C t + 1 = 0`` in ``(0, 1)``, between bounds from
  an integer square root, for ``C`` of one limb, of two, and of 31 digits.
- **Giant partial quotients.** Rationals whose continued fraction has a quotient of two
  limbs or of 300 digits, for every expansion, and of more than ``10^5`` digits, first or
  inside, for the continued fraction alone; the leaves of the Rust certifier take those
  quotients as exact steps.

``test_boundary_gate_hypothesis`` draws more of the last kind when Hypothesis is installed.
"""

from __future__ import annotations

import math
import unittest
from collections.abc import Iterator
from fractions import Fraction

import ceexp
from ceexp import _backend

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

EXPANSIONS = ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian")
# A rational point has a periodic Lüroth expansion: its certificates stop at this length.
# Its greedy Egyptian expansion is finite, but each term about squares the denominator, so
# points are certified with the other four expansions only.
POINT_TERMS = 200


def _cf(x: Fraction) -> list[int]:
    """The continued fraction of ``x > 0`` by Euclid's algorithm, last quotient > 1."""
    terms = []
    p, q = x.numerator, x.denominator
    while q:
        a, r = divmod(p, q)
        terms.append(a)
        p, q = q, r
    return terms


def _cf_forms(x: Fraction) -> tuple[list[int], list[int]]:
    """Both continued fractions of a rational: ``[..., a]`` and ``[..., a - 1, 1]``."""
    t = _cf(x)
    return t, t[:-1] + [t[-1] - 1, 1]


def _from_cf(terms: list[int]) -> Fraction:
    x = Fraction(terms[-1])
    for a in reversed(terms[:-1]):
        x = a + 1 / x
    return x


def _liouville(k: int) -> tuple[Fraction, Fraction]:
    s = sum(Fraction(1, 10 ** math.factorial(j)) for j in range(1, k + 1))
    return s, s + Fraction(2, 10 ** math.factorial(k + 1))


def _unit(c: int, digits: int) -> tuple[Fraction, Fraction]:
    """Bounds of the root of ``t^2 - c t + 1`` in ``(0, 1)`` within ``10^-digits``."""
    scale = 10**digits
    s = math.isqrt((c * c - 4) * scale * scale)  # s <= sqrt(c^2 - 4) * scale < s + 1
    return Fraction(c * scale - s - 1, 2 * scale), Fraction(c * scale - s, 2 * scale)


def _around(x: Fraction, eps: Fraction) -> Iterator[tuple[Fraction, Fraction]]:
    yield x - eps, x
    yield x, x + eps
    yield x - eps, x + eps
    yield x, x


def _intervals() -> Iterator[tuple[str, Fraction, Fraction]]:
    """Intervals for every expansion."""
    for k in (2, 3, 4, 5):
        yield (f"Liouville S_{k}", *_liouville(k))
    for n in (30, 200):
        for lo, hi in _around(1 - Fraction(1, 10**n), Fraction(1, 10 ** (2 * n + 5))):
            yield f"1 - 10^-{n}", lo, hi
    for n in (63, 64, 65, 128, 129):
        for lo, hi in _around(Fraction(1, 2), Fraction(1, 2**n)):
            yield f"1/2 ± 2^-{n}", lo, hi
    for c in (3, 10, 2**64 + 3, 10**30 + 7):
        for digits in (100, 2000):
            yield (f"unit C={c}", *_unit(c, digits))
    for q in (2**64 + 1, 10**300):
        for terms in ([0, q, 3, 7, 11], [0, 3, q, 5, 2]):
            yield from _giant(terms)


def _giant(terms: list[int]) -> Iterator[tuple[str, Fraction, Fraction]]:
    x = _from_cf(terms)
    for lo, hi in _around(x, Fraction(1, x.denominator**2 * 10**40)):
        yield f"quotient of {max(terms).bit_length()} bits at {terms.index(max(terms))}", lo, hi


class TestBoundaryGate(unittest.TestCase):
    def check(
        self, label: str, lo: Fraction, hi: Fraction, expansions: tuple[str, ...] = EXPANSIONS
    ) -> None:
        backends = _backend.available_backends()
        for algo in expansions:
            if lo == hi and algo == "greedy_egyptian":
                continue
            with self.subTest(label=label, expansion=algo):
                certs = {}
                cap = POINT_TERMS if lo == hi else None
                for name in backends:
                    with _backend.force_backend(name):
                        certs[name] = ceexp.certify_rational_interval(algo, lo, hi, max_terms=cap)
                reference = certs["stdlib"]
                for name, cert in certs.items():
                    self.assertEqual(cert.terms, reference.terms, f"{name} against stdlib")
                    self.assertEqual(cert.terms_sha256, reference.terms_sha256, name)
                    self.assertEqual(cert.interval_sha256, reference.interval_sha256, name)
                report = ceexp.verify_certificate(reference, strict_maximal=True)
                self.assertTrue(report.ok, f"{label}, {algo}: {report}")
                if algo == "continued_fraction":
                    terms = list(reference.terms)
                    for which, end in (("lo", lo), ("hi", hi)):
                        self.assertTrue(
                            any(terms == form[: len(terms)] for form in _cf_forms(end)),
                            f"{label}: the certified quotients are not those of {which}",
                        )

    def test_boundary_intervals(self) -> None:
        for label, lo, hi in _intervals():
            self.check(label, lo, hi)

    def test_quotients_of_more_than_10_5_digits(self) -> None:
        q = 10**100_000
        for terms in ([0, q, 3, 7, 11], [0, 1, 2, 3, q + 1, 4]):
            for label, lo, hi in _giant(terms):
                self.check(label, lo, hi, ("continued_fraction",))

    def test_giant_quotients_are_certified(self) -> None:
        # Inside the cylinder of [0; q, 3, 7], every backend certifies the giant quotient.
        q = 10**100_000
        x = _from_cf([0, q, 3, 7, 11])
        eps = Fraction(1, x.denominator**2 * 10**40)
        for name in _backend.available_backends():
            with _backend.force_backend(name):
                cert = ceexp.certify_rational_interval("continued_fraction", x - eps, x + eps)
            self.assertEqual(list(cert.terms[:4]), [0, q, 3, 7], name)

    @unittest.skipUnless(HAS_HYPOTHESIS, "Hypothesis is not installed")
    def test_boundary_gate_hypothesis(self) -> None:
        @settings(max_examples=25, deadline=None, derandomize=True)
        @given(
            st.lists(st.integers(1, 10**6), min_size=1, max_size=12),
            st.integers(0, 12),
            st.integers(64, 4096),
            st.integers(0, 3),
        )
        def run(terms: list[int], at: int, bits: int, side: int) -> None:
            terms = [0, *terms]
            terms.insert(1 + at % len(terms), (1 << bits) + 1)
            x = _from_cf(terms)
            lo, hi = list(_around(x, Fraction(1, x.denominator**2 << 20)))[side]
            self.check(f"drawn {len(terms)} quotients", lo, hi)

        run()


if __name__ == "__main__":
    unittest.main()
