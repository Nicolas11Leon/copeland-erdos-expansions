"""Rational intervals above 1 for Engel and greedy Egyptian (V421-2.5, #535).

From an interval above 1 both maps take a term 1 and map ``[lo, hi]`` to ``[lo - den, hi - den]``
at each step, so the terms start with about ``lo // den`` ones. 4.2.0 took them one at a time
and kept each in a list, and a certificate whose ``lo_num`` has 30 digits held the verifier
without end. The path of 4.2.0 is kept as ``_certify_builtin_rational_interval_steps``; the
leading ones are now counted, and the verifier compares the certificate with the count and the
rest. These tests check that:

- the terms are those of the path of 4.2.0, on 600 seeded intervals and on directed ones that go
  through every branch: points, exact multiples, pruning after the first step (capped or not),
  the divide and conquer above 4096 bits, an empty nested block, the general path of the
  expansions with a guard, ends with runs of different lengths, and a partial that takes the
  old path;
- ``verify_certificate`` gives the verdict and the detail of the path of 4.2.0 on honest and
  edited certificates above 1;
- certificates far above 1, which 4.2.0 never answered, get the verdict of the definition in
  a few milliseconds, with a count of 5,000 digits written out in full.
"""

from __future__ import annotations

import dataclasses
import functools
import random
import time
import unittest
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import certificate as C
from ceexp.certificate import (
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    certify_rational_interval,
    verify_certificate,
)
from ceexp.constant import int_to_digits
from ceexp.expansions import engel, greedy_egyptian


def _outcome(fn: Any) -> tuple[Any, ...]:
    try:
        return ("ok", fn())
    except Exception as exc:  # the class and the message are the outcome
        return ("error", type(exc).__name__, str(exc))


def _same_terms(test: unittest.TestCase, algo: str, fn: Any, lo: int, hi: int, den: int, mt: Any, guard: Any,
                allow_fast: bool = True) -> None:
    old = _outcome(lambda: C._certify_builtin_rational_interval_steps(algo, fn, lo, hi, den, mt, guard, allow_fast=allow_fast))
    new = _outcome(lambda: C._certify_builtin_rational_interval(algo, fn, lo, hi, den, mt, guard, allow_fast=allow_fast))
    runs = _outcome(lambda: list(C._builtin_rational_interval_runs(algo, fn, lo, hi, den, mt, guard, allow_fast=allow_fast)))
    label = f"{algo} den {den.bit_length()} bits, lo/den {lo // den}, w {(hi - lo).bit_length()}, mt {mt}, guard {guard}"
    test.assertEqual(new, old, label)
    test.assertEqual(runs, old, label)


class TermsAreThoseOf420(unittest.TestCase):
    def test_seeded_intervals(self) -> None:
        rng = random.Random(535)
        for _ in range(600):
            algo = rng.choice(("engel", "engel", "greedy_egyptian", "pierce", "luroth", "continued_fraction"))
            bits = rng.choice((8, 30, 120, 257, 300, 1000, 4096, 4500, 6000))
            den = rng.randrange(1 << (bits - 1), 1 << bits)
            q = rng.choice((0, 1, 1, 2, 3, rng.randrange(4, 60), rng.randrange(60, 600)))
            lo = max(1, q * den + rng.choice((0, rng.randrange(den), den - 1, 1)))
            hi = lo + rng.choice((0, 1, 2, rng.randrange(1, 1000), (1 << 129) + 3, 1 << 200, rng.randrange(1, den), den))
            if hi // den > 2000:
                hi = lo + rng.randrange(0, den)
            if hi == lo and (algo == "greedy_egyptian" and bits > 12 or algo == "luroth"):
                # Exact points of these maps: greedy denominators grow doubly exponentially, and
                # a Luroth point searches its period; neither is what this ticket changes.
                den = rng.randrange(2, 1 << 12)
                lo = hi = q * den + rng.randrange(1, den)
            mt = rng.choice((None, None, 0, 1, 2, max(0, q - 1), q, q + 1, q + 5, rng.randrange(0, 2000)))
            if algo == "luroth" and hi == lo:
                mt = rng.randrange(1, 40)
            guard = rng.choice((None, None, 40, 20, 64, 200, 1))
            fn: Any = C._BUILTIN_ALGORITHMS[algo]
            if algo in ("engel", "greedy_egyptian") and rng.random() < 0.15:
                fn = functools.partial(engel if algo == "engel" else greedy_egyptian, guard=rng.choice((40, 64, 20)))
            _same_terms(self, algo, fn, lo, hi, den, mt, guard, allow_fast=rng.random() < 0.8)

    def test_directed_branches(self) -> None:
        d300 = (1 << 299) + 12345
        d5000 = (1 << 4999) + 12345
        d9000 = (1 << 8999) + 987654321
        d13000 = (1 << 12999) + 4242
        intervals = [
            (12, 3 * 12 + 5, 3 * 12 + 5),                       # a point
            (12, 3 * 12, 3 * 12 + 1),                           # an exact multiple
            (97, 40 * 97, 40 * 97),                             # an exact point multiple
            (d300, 5 * d300 + 7, 5 * d300 + 7 + (1 << 150)),    # pruning after the first term
            (d300, 5 * d300 + 7, 5 * d300 + 7 + (1 << 400)),    # pruning capped by the denominator
            (d300, d300 + 5, 2 * d300),                         # hi capped after the pruning
            (d5000, d5000 + 1, d5000 + 2),                      # an empty nested block
            (d5000, 3 * d5000 + 1, 3 * d5000 + 2),              # divide and conquer
            (d9000, 2 * d9000 + d9000 // 7, 2 * d9000 + d9000 // 7 + 1),
            (d13000, 4 * d13000 + d13000 // 3, 4 * d13000 + d13000 // 3 + 1),
            (1000003, 3 * 1000003 + 1, 5 * 1000003),            # ends with runs of different lengths
        ]
        for den, lo, hi in intervals:
            for algo in ("engel", "greedy_egyptian"):
                if algo == "greedy_egyptian" and lo == hi and den.bit_length() > 12:
                    continue
                fn = C._BUILTIN_ALGORITHMS[algo]
                # With a guard the expansions of both ends run on their own, and 4.2.0 would take
                # the hi // den ones of the upper end: compare only where it can.
                for guard in (None, 64, 1) if hi // den < 10**4 else (None,):
                    for mt in (None, 0, 1, 3, 10**6):
                        _same_terms(self, algo, fn, lo, hi, den, mt, guard)

    def test_a_partial_with_another_keyword_takes_the_old_path(self) -> None:
        for algo in ("engel", "greedy_egyptian"):
            fn = functools.partial(C._BUILTIN_ALGORITHMS[algo], foo=1)
            _same_terms(self, algo, fn, 3 * 97 + 1, 3 * 97 + 2, 97, None, 64, allow_fast=False)


def _old_runs(algo: str, fn: Any, lo: int, hi: int, den: int, max_terms: Any, guard: Any, *,
              allow_fast: bool = True, archived: Any = None) -> C._OnesThenTerms:
    return C._OnesThenTerms(0, C._certify_builtin_rational_interval_steps(
        algo, fn, lo, hi, den, max_terms, guard, allow_fast=allow_fast, archived=archived))


def _verdict(cert: ExpansionCertificate, **kw: Any) -> tuple[Any, ...]:
    res = verify_certificate(cert, **kw)
    return (res.ok, res.status, res.detail, res.expected_terms_sha256, res.expected_interval_sha256)


def _with_terms(cert: ExpansionCertificate, terms: tuple[int, ...]) -> ExpansionCertificate:
    return dataclasses.replace(cert, terms=terms, terms_sha256=_compute_terms_sha256(terms))


class VerdictsAreThoseOf420(unittest.TestCase):
    def test_honest_and_edited_certificates_above_one(self) -> None:
        rng = random.Random(1535)
        for _ in range(60):
            algo = rng.choice(("engel", "greedy_egyptian"))
            den = rng.randrange(2, 1 << rng.choice((8, 40, 300)))
            q = rng.choice((1, 2, 5, rng.randrange(6, 300)))
            lo = q * den + rng.randrange(den)
            hi = lo + rng.choice((1, 2, rng.randrange(1, max(2, den // 2))))
            mt = rng.choice((None, None, q, q + 3))
            guard = rng.choice((None, None, 64))
            try:
                cert = certify_rational_interval(algo, Fraction(lo, den), Fraction(hi, den), max_terms=mt, guard=guard)
            except ValueError:
                continue
            n = len(cert.terms)
            variants = [cert, _with_terms(cert, cert.terms[: max(0, n - 2)]), _with_terms(cert, ())]
            if n:
                variants.append(_with_terms(cert, cert.terms[:-1] + (cert.terms[-1] + 1,)))
            variants.append(_with_terms(cert, cert.terms + (7,)))
            for variant in variants:
                for kw in ({}, {"strict_maximal": True}, {"expansion": C._BUILTIN_ALGORITHMS[algo]}):
                    new = _verdict(variant, **kw)
                    with mock.patch.object(C, "_builtin_rational_interval_runs", _old_runs):
                        old = _verdict(variant, **kw)
                    self.assertEqual(new, old, f"{algo} lo/den {lo / den:.2f} {kw}")

    def test_certify_rational_interval_gives_the_terms_of_420(self) -> None:
        for algo in ("engel", "greedy_egyptian"):
            for lo, hi, den in ((5, 6, 3), (100001, 100002, 7), (10**5 + 3, 10**5 + 3, 11)):
                new = certify_rational_interval(algo, Fraction(lo, den), Fraction(hi, den)).terms
                with mock.patch.object(C, "_builtin_rational_interval_runs", _old_runs):
                    old = certify_rational_interval(algo, Fraction(lo, den), Fraction(hi, den)).terms
                self.assertEqual(new, old)


def _far_above(algo: str, lo: int, hi: int, den: int, guard: int | None = None) -> ExpansionCertificate:
    base = certify_rational_interval(algo, Fraction(1, 3), Fraction(1, 2))
    lo_s, hi_s, den_s = int_to_digits(lo), int_to_digits(hi), str(den)
    return dataclasses.replace(
        base, lo_num=lo_s, hi_num=hi_s, den=den_s, terms=(), terms_sha256=_compute_terms_sha256(()), guard=guard,
        interval_sha256=_compute_interval_sha256(base.algorithm, base.base, lo_s, hi_s, den_s, base.max_terms,
                                                 base.guarantee_level, guard))


class CertificatesFarAboveOne(unittest.TestCase):
    def test_a_verdict_in_milliseconds_with_the_count_of_the_definition(self) -> None:
        # lo/den and hi/den share their integer part, and [5/12, 6/12] has no common first term:
        # the terms are lo // 12 ones.
        for digits in (30, 5000):
            lo = 10**digits + 1
            ones = int_to_digits(lo // 12)
            for algo in ("engel", "greedy_egyptian"):
                cert = _far_above(algo, lo, lo + 1, 12)
                t0 = time.perf_counter()
                res = verify_certificate(cert)
                strict = verify_certificate(cert, strict_maximal=True)
                self.assertLess(time.perf_counter() - t0, 2.0)
                self.assertEqual((res.ok, res.status), (True, "OK_PREFIX_CERTIFIED"))
                self.assertTrue(res.detail.endswith(f"length {ones})"), res.detail[-80:])
                self.assertEqual((strict.ok, strict.status), (False, "NON_MAXIMAL_PREFIX"))
                self.assertIn(f" {ones} maximal terms", strict.detail)
                with self.assertRaises(MemoryError):
                    certify_rational_interval(algo, Fraction(lo, 12), Fraction(lo + 1, 12))

    def test_the_general_path_with_a_guard(self) -> None:
        # With guard 64 the expansions run on their own, with a budget of 80 - 64 digits; both ends
        # take lo // den ones, then the common prefix of the expansions of what remains.
        den = 10**80 + 7
        lo = 10**40 * den + den // 3
        hi = lo + 10**60
        for algo, fn in (("engel", engel), ("greedy_egyptian", greedy_egyptian)):
            k = lo // den
            mt_rest = None if algo == "engel" else 64
            rest_lo = fn(lo - k * den, den, guard=64, **({} if mt_rest is None else {"max_terms": mt_rest}))
            rest_hi = fn(hi - k * den, den, guard=64, **({} if mt_rest is None else {"max_terms": mt_rest}))
            cert = _far_above(algo, lo, hi, den, guard=64)
            res = verify_certificate(cert)
            if algo == "engel":
                common = 0
                while common < min(len(rest_lo), len(rest_hi)) and rest_lo[common] == rest_hi[common]:
                    common += 1
                expected = k + common
            else:
                expected = 64  # the default max_terms of greedy_egyptian caps the run
            self.assertEqual(res.status, "OK_PREFIX_CERTIFIED")
            self.assertTrue(res.detail.endswith(f"length {expected})"), res.detail[-80:])


class OnesThenTerms(unittest.TestCase):
    def test_count_values_and_membership(self) -> None:
        terms = C._OnesThenTerms(3, [4, 9])
        self.assertEqual(list(terms), [1, 1, 1, 4, 9])
        self.assertEqual(len(terms), 5)
        self.assertEqual(C._term_count(terms), 5)
        self.assertIn(1, terms)
        self.assertIn(9, terms)
        self.assertNotIn(2, terms)
        self.assertEqual(terms.materialize("engel"), [1, 1, 1, 4, 9])
        self.assertEqual(C._OnesThenTerms(0, [2]).materialize("engel"), [2])

    def test_more_ones_than_a_list_holds(self) -> None:
        terms = C._OnesThenTerms(10**30, [5])
        self.assertEqual(C._term_count(terms), 10**30 + 1)
        it = iter(terms)
        self.assertEqual([next(it) for _ in range(4)], [1, 1, 1, 1])
        with self.assertRaises(MemoryError):
            terms.materialize("engel")


if __name__ == "__main__":
    unittest.main()
