"""Reading and verifying certificates without a Python call per term (#509).

Two paths of 4.2.0 spent a Python call on every term. ``from_dict`` and ``from_json`` read
each term through ``_parse_int_term``, and ``verify_certificate`` compared the certified terms
with the recomputed ones in a generator, ``all(a == b for a, b in zip(...))``.

``_parse_int_term`` returns an exact ``int`` unchanged, so a container whose terms are all exact
ints is now taken in one pass over their types; any other container takes the old path, with
its errors. The comparison now makes the generator's calls through ``map(operator.eq, ...)``:
``a == b`` for each pair, in order, until the first false one.

These tests check both against the old paths: the reading with the fast path switched off, and
the comparison by recording every ``__eq__`` that ``verify_certificate`` makes.
"""

from __future__ import annotations

import dataclasses
import enum
import random
import unittest
from typing import Any
from unittest import mock

import ceexp
from ceexp import certificate
from ceexp.certificate import (
    ExpansionCertificate,
    _compute_terms_sha256,
    certify_expansion,
    verify_certificate,
)
from ceexp.expansions import certified_interval


class _SubInt(int):
    pass


class _Colour(enum.IntEnum):
    RED = 3


def _outcome(fn: Any) -> tuple[Any, ...]:
    """What ``fn()`` gives: its value with the type of each term, or its error."""
    try:
        value = fn()
    except Exception as exc:  # the class and the message are the outcome
        return ("error", type(exc).__name__, str(exc))
    if isinstance(value, ExpansionCertificate):
        return ("cert", value.terms, tuple(type(t) for t in value.terms), value)
    return ("value", value)


def _old_path() -> Any:
    """The reading of 4.2.0: every term through ``_parse_int_term``."""
    return mock.patch.object(certificate, "_EXACT_INT_TYPE", frozenset())


class TermsAreReadAsBefore(unittest.TestCase):
    """``from_dict`` gives what it gave in 4.2.0 for every container of terms."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.fields = certify_expansion("luroth", "1415926535897932384626433").to_dict()

    def _same(self, raw_terms: Any) -> None:
        data = dict(self.fields, terms=raw_terms)
        new = _outcome(lambda: ExpansionCertificate.from_dict(data))
        with _old_path():
            old = _outcome(lambda: ExpansionCertificate.from_dict(data))
        self.assertEqual(new, old, repr(raw_terms)[:200])

    def test_containers_of_every_kind(self) -> None:
        huge = 7 ** 5000  # past the limit of str(int) when the limit is set
        corpus: list[Any] = [
            [],
            (),
            [0],
            [1, 2, 3],
            (1, 2, 3),
            [-5, 7, 0],
            [huge, 3],
            [True],
            [1, True],
            [False, 0],
            [1.0],
            [2, 1.5],
            [1, None],
            ["12"],
            ["-3", "4"],
            ["007"],
            ["-"],
            [""],
            ["1e3"],
            ["12a"],
            [_SubInt(5)],
            [1, _SubInt(5)],
            [_Colour.RED],
            [[1]],
            [{"a": 1}],
            [1, "2"],
            [3, -4, "5"],
            "123",
            None,
            7,
            {1: 2},
        ]
        for raw in corpus:
            with self.subTest(raw=repr(raw)[:60]):
                self._same(raw)

    def test_random_containers(self) -> None:
        rng = random.Random(509)
        odd: list[Any] = [True, False, 1.0, None, "8", "-9", "x", _SubInt(2), [3], 2 ** 70]
        for _ in range(400):
            size = rng.choice((0, 1, 2, 5, 40, 300))
            raw: list[Any] = [rng.randrange(-(1 << 40), 1 << 40) for _ in range(size)]
            if raw and rng.random() < 0.6:
                raw[rng.randrange(size)] = rng.choice(odd)
            self._same(tuple(raw) if rng.random() < 0.3 else raw)

    def test_a_tuple_of_ints_is_kept_and_a_list_becomes_a_tuple(self) -> None:
        data = dict(self.fields, terms=[4, 5, 6])
        terms = ExpansionCertificate.from_dict(data).terms
        self.assertEqual(terms, (4, 5, 6))
        self.assertIs(type(terms), tuple)


class JsonPayloadsAreReadAndVerifiedAsBefore(unittest.TestCase):
    """Payloads with one character changed, cut or inserted: the outcome of ``from_json``, and
    of ``verify_certificate`` when it reads, is the one of the old reading."""

    def test_edited_payloads(self) -> None:
        rng = random.Random(1509)
        digits = ceexp.copeland_erdos_digits(160)
        for algo in ("engel", "pierce", "luroth", "continued_fraction"):
            payload = certify_expansion(algo, digits[: rng.randrange(40, 160)]).to_json()
            for _ in range(60):
                pos = rng.randrange(len(payload))
                kind = rng.randrange(3)
                if kind == 0:
                    edited = payload[:pos] + rng.choice('0123456789-.,"[]etfn ') + payload[pos + 1 :]
                elif kind == 1:
                    edited = payload[:pos]
                else:
                    edited = payload[:pos] + rng.choice("0123456789,") + payload[pos:]

                def run(text: str = edited) -> tuple[Any, ...]:
                    try:
                        cert = ExpansionCertificate.from_json(text)
                    except Exception as exc:
                        return ("error", type(exc).__name__, str(exc))
                    res = verify_certificate(cert)
                    return ("verified", res.ok, res.status, res.detail)

                new = run()
                with _old_path():
                    old = run()
                self.assertEqual(new, old, f"{algo} at {pos}, kind {kind}")


class _LoggedInt(int):
    """An exact value that records every ``==`` it takes part in, as the left operand."""

    log: list[tuple[int, Any]] = []

    def __eq__(self, other: object) -> bool:
        _LoggedInt.log.append((int(self), other))
        return int(self) == other

    __hash__ = int.__hash__


class TheComparisonMakesTheCallsOfTheGenerator(unittest.TestCase):
    """``verify_certificate`` calls ``a == b`` on the same pairs, in the same order, and stops
    at the same pair as ``all(a == b for a, b in zip(cert.terms, recomputed))``."""

    def _check(self, cert: ExpansionCertificate, terms: tuple[int, ...], status: str) -> None:
        logged = tuple(_LoggedInt(t) for t in terms)
        edited = dataclasses.replace(
            cert, terms=logged, terms_sha256=_compute_terms_sha256(terms)
        )
        kw: dict[str, Any] = {}
        if cert.max_terms is not None:
            kw["max_terms"] = cert.max_terms
        if cert.guard is not None:
            kw["guard"] = cert.guard
        assert cert.digits is not None
        fn = certificate._BUILTIN_ALGORITHMS[cert.algorithm]
        recomputed = certified_interval(fn, cert.digits, **kw)
        _LoggedInt.log = []
        expected_ok = all(a == b for a, b in zip(logged, recomputed))
        expected_log = _LoggedInt.log
        _LoggedInt.log = []
        res = verify_certificate(edited)
        self.assertEqual(res.status, status)
        if len(terms) <= len(recomputed):
            self.assertEqual(_LoggedInt.log, expected_log)
            self.assertEqual(res.status != "TERMS_MISMATCH", expected_ok)
        else:
            self.assertEqual(_LoggedInt.log, [])

    def test_calls_on_every_verdict(self) -> None:
        digits = ceexp.copeland_erdos_digits(400)
        for algo in ("engel", "pierce", "luroth", "continued_fraction"):
            with self.subTest(algo=algo):
                cert = certify_expansion(algo, digits)
                terms = cert.terms
                n = len(terms)
                self.assertGreater(n, 3)
                self._check(cert, terms, "OK")
                self._check(cert, terms[: n - 2], "OK_PREFIX_CERTIFIED")
                self._check(cert, terms[:0], "OK_PREFIX_CERTIFIED")
                changed = terms[:1] + (terms[1] + 1,) + terms[2:]
                self._check(cert, changed, "TERMS_MISMATCH")
                last = terms[:-1] + (terms[-1] + 1,)
                self._check(cert, last, "TERMS_MISMATCH")
                self._check(cert, terms + (5,), "TERMS_MISMATCH")


if __name__ == "__main__":
    unittest.main()
