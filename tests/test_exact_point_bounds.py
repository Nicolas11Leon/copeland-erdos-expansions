"""Exact points of greedy Egyptian and Lüroth (V421-2.6, #537).

The greedy Egyptian expansion of a point p/q ends, but each term at least squares the one before
it, so the bits of the remainder's denominator about double at each term: from q of 128 bits on,
4.2.0 computed for hours. The Lüroth orbit of a point keeps q and ends or repeats, but it can be
as long as q, and 4.2.0 kept it in a set to find the repetition. A greedy point now stops before
a term once the bits of q and of its terms so far pass max(2**23, 4 bits(q)); a Lüroth point
without max_terms keeps its first 2**16 states in the set of 4.2.0 and then watches its orbit
with Brent's algorithm, for at most 2**21 terms, fewer for a denominator of more than 2**10 bits.
These tests check that:

- under the bounds the terms, and the ValueError of a periodic Lüroth point, are those of the
  exact recurrences, computed here by oracles on plain integers, on every backend, and with the
  Rust kernels in rounds, after the first terms in Python, with and without gmpy2;
- past the bounds ``certify_rational_interval`` raises a ValueError that names max_terms, and
  the max_terms it names certifies; every orbit that repeats within half the Lüroth budget is
  found periodic, through the set or through Brent's algorithm;
- ``verify_certificate`` gives the verdict of a strict prefix or of a mismatch, never raises, and
  widens the bounds with the certificate's own terms, so a certificate past the bounds verifies
  as in 4.2.0.

Most tests lower the bounds with ``mock.patch`` so that small points reach them.
"""

from __future__ import annotations

import dataclasses
import random
import unittest
from collections.abc import Iterator
from contextlib import contextmanager
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp import certificate as C
from ceexp import expansions as E
from ceexp.certificate import (
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    certify_rational_interval,
    verify_certificate,
)


def greedy_oracle(p: int, q: int, cap: int, bound: int) -> tuple[str, list[int]]:
    """The greedy Egyptian terms of p/q by the exact recurrence on plain integers: ("end", terms)
    when the expansion ends or reaches ``cap`` terms, ("past", terms) when the next term would
    start with the bits of q and of the terms past ``bound``."""
    out: list[int] = []
    n, d, s = p, q, q.bit_length()
    while n > 0 and len(out) < cap:
        if s > bound:
            return "past", out
        a = -(-d // n)
        out.append(a)
        s += a.bit_length()
        n, d = a * n - d, d * a if s <= bound else d
    return "end", out


def luroth_oracle(p: int, q: int) -> tuple[str, list[int], int, int]:
    """The Lüroth orbit of p/q as 4.2.0 followed it, with a dict of positions: (kind, terms, mu,
    lam), kind "end" or "periodic", mu and lam the tail and the cycle of a periodic orbit."""
    pos: dict[int, int] = {}
    out: list[int] = []
    n = p
    while n > 0:
        if n in pos:
            return "periodic", out, pos[n], len(out) - pos[n]
        pos[n] = len(out)
        a = 2 if n == q else -(-q // n)
        out.append(a)
        n = (a - 1) * (a * n - q)
    return "end", out, 0, 0


def luroth_prefix(p: int, q: int, max_terms: int) -> list[int]:
    """The first ``max_terms`` Lüroth terms of p/q, or all of them when the expansion ends."""
    out: list[int] = []
    n = p
    while n > 0 and len(out) < max_terms:
        a = 2 if n == q else -(-q // n)
        out.append(a)
        n = (a - 1) * (a * n - q)
    return out


def outcome(fn: Any) -> tuple[Any, ...]:
    try:
        return ("terms", list(fn()))
    except E._ExactPointUnresolved as exc:
        return ("unresolved", exc.ones, list(exc.terms), str(exc))
    except ValueError as exc:
        return ("error", str(exc))


def point_certificate(algo: str, x: Fraction, terms: tuple[int, ...], max_terms: int | None = None) -> ExpansionCertificate:
    """A certificate of the point x with the given terms and consistent digests."""
    base = certify_rational_interval(algo, Fraction(1, 3), Fraction(1, 2), max_terms=max_terms)
    lo, den = str(x.numerator), str(x.denominator)
    return dataclasses.replace(
        base, lo_num=lo, hi_num=lo, den=den, terms=terms, terms_sha256=_compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256(
            base.algorithm, base.base, lo, lo, den, base.max_terms, base.guarantee_level, base.guard),
    )


@contextmanager
def greedy_bound(bits: int) -> Iterator[None]:
    with mock.patch.object(E, "_GREEDY_POINT_MAX_BITS", bits):
        yield


@contextmanager
def luroth_budget(steps: int, set_states: int = 1 << 16) -> Iterator[None]:
    with mock.patch.object(E, "_LUROTH_POINT_MAX_STEPS", steps), mock.patch.object(E, "_LUROTH_POINT_MAX_WORK", steps << 11), \
            mock.patch.object(E, "_LUROTH_POINT_SET_STATES", set_states):
        yield


BACKENDS = _backend.available_backends()


def seeded_points(seed: int, count: int, sizes: tuple[int, ...]) -> list[tuple[int, int]]:
    rng = random.Random(seed)
    points = []
    for _ in range(count):
        bits = rng.choice(sizes)
        q = rng.randrange(1 << (bits - 1), 1 << bits) | rng.choice((0, 1))
        q = max(q, 2)
        points.append((rng.randrange(1, q), q))
    return points


class GreedyPoints(unittest.TestCase):
    def test_terms_and_stops_match_the_oracle_on_every_backend(self) -> None:
        points = seeded_points(5371, 160, (2, 5, 8, 16, 33, 64, 100, 128, 200, 300, 1100))
        points += [(q - 1, q) for q in (3, 7, 1 << 40, (1 << 1000) + 7, (1 << 3000) + 3)]  # Sylvester-like
        points += [(1, q) for q in (2, 3, (1 << 2000) + 1)] + [(2, (1 << 1500) + 1), (3, (1 << 1200) + 1)]
        for bound in (1 << 12, 1 << 15):
            for p, q in points:
                for cap in (64, 3, 1000):
                    max_bits = max(bound, 4 * q.bit_length())
                    kind, terms = greedy_oracle(p, q, cap, max_bits)
                    want: tuple[Any, ...] = ("terms", terms) if kind == "end" else ("unresolved", 0, terms)
                    for backend in BACKENDS:
                        with _backend.force_backend(backend), greedy_bound(bound):
                            got = outcome(lambda: E._certify_greedy_interval(p, p, q, None if cap == 64 else cap))
                        self.assertEqual(got[:3], want, (bound, p, q, cap, backend))

    def test_the_kernel_rounds_end_where_the_python_loop_ends(self) -> None:
        # With the Rust kernels a point goes in rounds, each from the point itself; a round that
        # returns all the terms it asks for learns from the numerator modulo a power of two
        # whether the expansion ended with its last term.
        if "rust" not in BACKENDS:
            self.skipTest("ceexp-core is not installed")
        rng = random.Random(53702)
        for i in range(400):
            bits = rng.choice((8, 24, 64, 96, 160, 700, 2500))
            q = rng.randrange(1 << (bits - 1), 1 << bits)
            p = rng.choice((rng.randrange(1, q), q - 1, 1, 2, 3))
            bound = rng.choice((1 << 11, 1 << 13, 1 << 16, 1 << 18))
            cap = rng.choice((64, 5, 20, 200))
            archived = None if i % 3 else tuple(greedy_oracle(p, q, cap, 2 * bound)[1])
            with greedy_bound(bound):
                with _backend.force_backend("stdlib"):
                    python = outcome(lambda: E._certify_greedy_interval(p, p, q, cap, archived=archived))
                with _backend.force_backend("rust"):
                    native = outcome(lambda: E._certify_greedy_interval(p, p, q, cap, archived=archived))
                    with mock.patch.object(_backend, "gmpy2", None):
                        native_int = outcome(lambda: E._certify_greedy_interval(p, p, q, cap, archived=archived))
            self.assertEqual(native, python, (p, q, bound, cap))
            self.assertEqual(native_int, python, (p, q, bound, cap))
        # With gmpy2 and the auto backend the kernel refuses a denominator of more than 2**18
        # bits, and the Python loop takes the point.
        q = (1 << 270000) + 3
        for p in (1, 2, 3, q - 1):
            with greedy_bound(1 << 20):
                with _backend.force_backend("auto"):
                    auto = outcome(lambda: E._certify_greedy_interval(p, p, q, None))
                with _backend.force_backend("stdlib"):
                    python = outcome(lambda: E._certify_greedy_interval(p, p, q, None))
            self.assertEqual(auto, python, p)

    def test_the_numerator_after_the_terms(self) -> None:
        rng = random.Random(53703)
        for _ in range(300):
            bits = rng.choice((3, 17, 64, 130, 900))
            q = rng.randrange(1 << (bits - 1), 1 << bits) | 1
            p = rng.randrange(1, q) if rng.random() < 0.8 else q + rng.randrange(1, 3 * q)
            n, d, terms = p, q, []
            for _ in range(rng.randrange(1, 9)):
                if n == 0:
                    break
                a = -(-d // n)
                terms.append(a)
                n, d = a * n - d, a * d
                self.assertEqual(E._greedy_point_numerator(p, q, terms), n)

    def test_past_the_bound_certify_names_the_max_terms_that_certifies(self) -> None:
        x = Fraction(164423711883070252373636637511082207263, 308181085338712342929907631926888764129)
        with greedy_bound(1 << 12):
            with self.assertRaises(ValueError) as ctx:
                certify_rational_interval("greedy_egyptian", x, x)
            message = str(ctx.exception)
            k = int(message.split("max_terms=")[1].split()[0])
            self.assertIn(f"has more than {k} terms", message)
            cert = certify_rational_interval("greedy_egyptian", x, x, max_terms=k)
            self.assertEqual(list(cert.terms), greedy_oracle(x.numerator, x.denominator, k, 1 << 12)[1])
            self.assertEqual(verify_certificate(cert).status, "OK")
            # Above 1 the count takes the terms 1 in.
            y = x + 3
            with self.assertRaises(ValueError) as ctx:
                certify_rational_interval("greedy_egyptian", y, y)
            self.assertIn(f"max_terms={k + 3} ", str(ctx.exception))
            cert_y = certify_rational_interval("greedy_egyptian", y, y, max_terms=k + 3)
            self.assertEqual(list(cert_y.terms), [1, 1, 1] + list(cert.terms))

    def test_four_times_the_bits_of_q_keep_the_expansion_of_3_over_q(self) -> None:
        # Its last denominator has about four times the bits of q: past the bound of 2**10 bits
        # here, as past 2**23 for q of 2**21 bits, but within four times the bits of q.
        q = (1 << 400) + 3  # 1 mod 3: the first remainder is 2/(q a1), and q a1 is odd
        self.assertEqual(greedy_oracle(3, q, 64, 1 << 10)[0], "past")
        kind, terms = greedy_oracle(3, q, 64, 4 * q.bit_length())
        self.assertEqual(kind, "end")
        for backend in BACKENDS:
            with _backend.force_backend(backend), greedy_bound(1 << 10):
                cert = certify_rational_interval("greedy_egyptian", Fraction(3, q), Fraction(3, q))
                self.assertEqual(list(cert.terms), terms)


class LurothPoints(unittest.TestCase):
    def test_every_point_of_small_denominators_matches_the_oracle(self) -> None:
        for q in range(1, 80):
            for p in range(1, q + 1):
                kind, terms, _, _ = luroth_oracle(p, q)
                got = outcome(lambda: E._luroth_point_terms(p, q, None))
                if kind == "end":
                    self.assertEqual(got, ("terms", terms), (p, q))
                    continue
                self.assertEqual(got, ("error", E._LUROTH_PERIODIC), (p, q))
                for allowance in (0, len(terms) + 5):
                    got = outcome(lambda: E._luroth_point_terms(p, q, None, allowance))
                    self.assertEqual(got[0], "unresolved", (p, q))
                    self.assertEqual(got[3], E._LUROTH_PERIODIC, (p, q))
                    self.assertGreaterEqual(len(got[2]), max(allowance, len(terms)), (p, q))
                    self.assertEqual(got[2], luroth_prefix(p, q, len(got[2])), (p, q))

    def test_orbits_within_half_the_budget_are_decided(self) -> None:
        # The set finds every repetition within its states, as 4.2.0; past them Brent's algorithm,
        # on the schedule it follows from the first state, finds every orbit that repeats within
        # half the budget. A longer one may end the budget; no budget changes the terms of an
        # orbit that ends.
        budget = 128
        rng = random.Random(53704)
        for set_states in (16, 1 << 16):
            seen = {"end": 0, "periodic": 0, "budget": 0, "by Brent": 0}
            for _ in range(3000):
                q = rng.randrange(2, 1 << rng.choice((8, 12, 16)))
                p = rng.randrange(1, q + 1)
                kind, terms, mu, lam = luroth_oracle(p, q)
                with luroth_budget(budget, set_states):
                    got = outcome(lambda: E._luroth_point_terms(p, q, None))
                if got[0] == "terms":
                    seen["end"] += 1
                    self.assertEqual((kind, got[1]), ("end", terms), (p, q))
                elif got[0] == "error":
                    seen["periodic"] += 1
                    seen["by Brent"] += mu + lam > set_states
                    self.assertEqual((kind, got[1]), ("periodic", E._LUROTH_PERIODIC), (p, q))
                else:
                    seen["budget"] += 1
                    self.assertIn("within 128 terms", got[3])
                    self.assertEqual(len(got[2]), budget)
                    self.assertFalse(kind == "end" and len(terms) <= budget, (p, q))
                    self.assertFalse(kind == "periodic" and mu + lam <= min(set_states, budget), (p, q, mu, lam))
                    self.assertFalse(kind == "periodic" and mu + lam <= budget // 2, (p, q, mu, lam))
            wanted = ("end", "periodic", "budget", "by Brent") if set_states < budget else ("end", "periodic", "budget")
            self.assertTrue(all(seen[k] for k in wanted), (set_states, seen))

    def test_certify_keeps_the_answers_of_4_2_0_on_every_backend(self) -> None:
        rng = random.Random(53705)
        for _ in range(40):
            q = rng.randrange(2, 1 << 14)
            x = Fraction(rng.randrange(1, q + 1), q)
            kind, terms, _, _ = luroth_oracle(x.numerator, x.denominator)
            for backend in BACKENDS:
                with _backend.force_backend(backend):
                    if kind == "end":
                        self.assertEqual(list(certify_rational_interval("luroth", x, x).terms), terms)
                    else:
                        with self.assertRaises(ValueError) as ctx:
                            certify_rational_interval("luroth", x, x)
                        self.assertEqual(str(ctx.exception), E._LUROTH_PERIODIC)
                    mt = rng.randrange(1, 300)
                    self.assertEqual(list(certify_rational_interval("luroth", x, x, max_terms=mt).terms),
                                     luroth_prefix(x.numerator, x.denominator, mt))

    def test_the_point_1_repeats_its_term_2(self) -> None:
        for q in (1, 7, (1 << 300) + 1):
            self.assertEqual(E._luroth_point_terms(q, q, 5), [2] * 5)
            self.assertEqual(outcome(lambda: E._luroth_point_terms(q, q, None)), ("error", E._LUROTH_PERIODIC))
            got = outcome(lambda: E._luroth_point_terms(q, q, None, 9))
            self.assertEqual(got, ("unresolved", 0, [2] * 9, E._LUROTH_PERIODIC))
        x = Fraction(1)
        self.assertEqual(list(certify_rational_interval("luroth", x, x, max_terms=4).terms), [2] * 4)
        with self.assertRaises(ValueError) as ctx:
            certify_rational_interval("luroth", x, x)
        self.assertEqual(str(ctx.exception), E._LUROTH_PERIODIC)
        self.assertEqual(verify_certificate(point_certificate("luroth", x, (2,) * 7)).status, "OK_PREFIX_CERTIFIED")
        self.assertEqual(verify_certificate(point_certificate("luroth", x, (2,) * 4, max_terms=4)).status, "OK")

    def test_certify_past_the_set_goes_on_with_brent(self) -> None:
        # With 16 states in the set, certify and verify take the orbits past them to Brent's
        # algorithm, with the answers of the set of 4.2.0 within half the budget.
        rng = random.Random(53708)
        seen = {"end": 0, "periodic": 0, "budget": 0}
        for _ in range(1500):
            q = rng.randrange(2, 1 << 12)
            x = Fraction(rng.randrange(1, q + 1), q)
            kind, terms, mu, lam = luroth_oracle(x.numerator, x.denominator)
            if kind == "periodic" and mu + lam < 16:
                continue
            with luroth_budget(128, 16):
                try:
                    got: tuple[Any, ...] = ("terms", list(certify_rational_interval("luroth", x, x).terms))
                except ValueError as exc:
                    got = ("error", str(exc))
                r = verify_certificate(point_certificate("luroth", x, tuple(terms[:5])))
            if got[0] == "terms":
                seen["end"] += 1
                self.assertEqual(got[1], terms, x)
            elif got[1] == E._LUROTH_PERIODIC:
                seen["periodic"] += 1
                self.assertEqual(kind, "periodic", x)
            else:
                seen["budget"] += 1
                self.assertIn("within 128 terms", got[1])
                self.assertFalse(kind == "periodic" and mu + lam <= 64, (x, mu, lam))
                self.assertFalse(kind == "end" and len(terms) <= 128, x)
            self.assertIn(r.status, ("OK", "OK_PREFIX_CERTIFIED"), x)
        self.assertTrue(all(seen.values()), seen)

    def test_the_budget_shrinks_with_the_bits_of_the_denominator(self) -> None:
        self.assertEqual(E._luroth_point_max_steps(64), 1 << 21)
        self.assertEqual(E._luroth_point_max_steps(1 << 10), 1 << 21)
        self.assertEqual(E._luroth_point_max_steps(1 << 11), 1 << 20)
        self.assertEqual(E._luroth_point_max_steps(1 << 20), 1 << 11)


class Verdicts(unittest.TestCase):
    def verdicts(self, cert: ExpansionCertificate) -> list[tuple[bool, str]]:
        out = []
        for strict in (False, True):
            r = verify_certificate(cert, strict_maximal=strict)
            out.append((r.ok, r.status))
        return out

    def test_greedy_certificates_past_the_bound_verify_as_in_4_2_0(self) -> None:
        # Certificates whose terms pass the bound, as 4.2.0 produced them, verify with their own
        # size as the bound; a prefix, a changed term and a longer list get the verdicts of 4.2.0.
        rng = random.Random(53706)
        checked = 0
        for p, q in seeded_points(53706, 60, (40, 64, 90)):
            kind, terms = greedy_oracle(p, q, 64, 1 << 16)
            if kind != "end" or len(terms) < 3:
                continue
            x = Fraction(p, q)
            for backend in BACKENDS:
                with _backend.force_backend(backend), greedy_bound(1 << 11):
                    full = point_certificate("greedy_egyptian", x, tuple(terms))
                    self.assertEqual(self.verdicts(full), [(True, "OK"), (True, "OK")])
                    prefix = point_certificate("greedy_egyptian", x, tuple(terms[:-1]))
                    self.assertEqual(self.verdicts(prefix), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
                    i = rng.randrange(len(terms))
                    changed = list(terms)
                    changed[i] += rng.choice((-1, 1)) if changed[i] > 2 else 1
                    for bad in (tuple(changed), tuple(terms) + (terms[-1] ** 2,)):
                        self.assertEqual(self.verdicts(point_certificate("greedy_egyptian", x, bad)),
                                         [(False, "TERMS_MISMATCH")] * 2)
            checked += 1
        self.assertGreater(checked, 20)

    def test_greedy_certificates_that_stop_short_of_the_bound_get_a_verdict(self) -> None:
        x = Fraction(164423711883070252373636637511082207263, 308181085338712342929907631926888764129)
        kind, terms = greedy_oracle(x.numerator, x.denominator, 64, 1 << 12)
        self.assertEqual(kind, "past")
        for backend in BACKENDS:
            with _backend.force_backend(backend), greedy_bound(1 << 12):
                for n in (0, 3, len(terms) - 1):
                    cert = point_certificate("greedy_egyptian", x, tuple(terms[:n]))
                    self.assertEqual(self.verdicts(cert), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
                    detail = verify_certificate(cert).detail
                    self.assertIn(f"has more than {len(terms)} terms", detail)
                bad = point_certificate("greedy_egyptian", x, tuple(terms[:2]) + (terms[2] + 1,))
                self.assertEqual(self.verdicts(bad), [(False, "TERMS_MISMATCH")] * 2)
                above = point_certificate("greedy_egyptian", x + 2, (1, 1) + tuple(terms[:4]))
                self.assertEqual(self.verdicts(above), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
                self.assertIn(f"has more than {len(terms) + 2} terms", verify_certificate(above).detail)

    def test_user_assumed_certificates_keep_their_wording(self) -> None:
        x = Fraction(2, 5)
        cert = point_certificate("luroth", x, (3, 3))
        cert = dataclasses.replace(cert, guarantee_level=C.GUARANTEE_USER_ASSUMED, interval_sha256=_compute_interval_sha256(
            cert.algorithm, cert.base, cert.lo_num, cert.hi_num, cert.den, cert.max_terms, C.GUARANTEE_USER_ASSUMED, cert.guard))
        r = verify_certificate(cert, expansion=E.luroth)
        self.assertEqual((r.ok, r.status), (True, "OK_PREFIX_CERTIFIED"))
        self.assertIn("user-assumed interval-cylinder hypothesis", r.detail)
        self.assertIn("is periodic", r.detail)
        r = verify_certificate(cert, expansion=E.luroth, strict_maximal=True)
        self.assertEqual((r.ok, r.status), (False, "NON_MAXIMAL_PREFIX"))
        self.assertIn("strict prefix of the expansion", r.detail)

    def test_luroth_certificates_of_long_orbits_verify_as_in_4_2_0(self) -> None:
        # An orbit that ends after more terms than the budget: its certificate, as 4.2.0 made it,
        # verifies with one term more than its own as the budget.
        found = 0
        rng = random.Random(53707)
        while found < 6:
            q = rng.randrange(1 << 10, 1 << 12)
            p = rng.randrange(1, q)
            kind, terms, _, _ = luroth_oracle(p, q)
            if kind != "end" or len(terms) <= 64:
                continue
            found += 1
            x = Fraction(p, q)
            with luroth_budget(64):
                self.assertRaises(ValueError, certify_rational_interval, "luroth", x, x)
                full = point_certificate("luroth", x, tuple(terms))
                self.assertEqual(self.verdicts(full), [(True, "OK"), (True, "OK")])
                short = point_certificate("luroth", x, tuple(terms[:10]))
                self.assertEqual(self.verdicts(short), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
                self.assertEqual(self.verdicts(point_certificate("luroth", x, tuple(terms) + (2,))),
                                 [(False, "TERMS_MISMATCH")] * 2)

    def test_luroth_certificates_of_periodic_points(self) -> None:
        # 4.2.0's verifier raised the ValueError of certify. A right prefix of the infinite
        # expansion, of any length, is a strict prefix; a wrong one does not match.
        x = Fraction(2, 5)
        for backend in BACKENDS:
            with _backend.force_backend(backend):
                for n in (0, 1, 7, 5000):
                    cert = point_certificate("luroth", x, (3,) * n)
                    self.assertEqual(self.verdicts(cert), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
                    self.assertIn("is periodic", verify_certificate(cert).detail)
                bad = point_certificate("luroth", x, (3, 3, 4))
                self.assertEqual(self.verdicts(bad), [(False, "TERMS_MISMATCH")] * 2)

    def test_luroth_certificates_that_ask_for_too_many_terms(self) -> None:
        # max_terms is part of the certificate: an edited one that asks for 10**12 terms of a
        # periodic point gets its verdict from one term more than it holds, or from the budget.
        x = Fraction(2, 5)
        with luroth_budget(64):
            cert = point_certificate("luroth", x, (3,) * 10, max_terms=10**12)
            self.assertEqual(self.verdicts(cert), [(True, "OK_PREFIX_CERTIFIED"), (False, "NON_MAXIMAL_PREFIX")])
            self.assertEqual(self.verdicts(point_certificate("luroth", x, (3,) * 9 + (2,), max_terms=10**12)),
                             [(False, "TERMS_MISMATCH")] * 2)
            honest = point_certificate("luroth", x, (3,) * 100, max_terms=100)
            self.assertEqual(self.verdicts(honest), [(True, "OK"), (True, "OK")])


if __name__ == "__main__":
    unittest.main()
