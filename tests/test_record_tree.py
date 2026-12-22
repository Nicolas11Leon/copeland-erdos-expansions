"""The canonical tree of the exponent vectors and the scores from the parents (#429).

``iter_multiplicative_records`` walks the non-increasing exponent vectors in increasing order
of ``n`` with a heap. Since 4.2.0 each vector has one parent, itself with its last exponent
lowered by one, so the heap needs no set of the values seen; and the records of tau and tau_r
take each score from that of the parent (``_tau_tree_records``, and the record streams of
``ceexp-core``). The heap of 4.1.0, with its seen set, is copied below as the reference: the
records, and the calls of a custom score function, must be the same and in the same order.
"""

from __future__ import annotations

import heapq
import itertools
import unittest
from collections.abc import Callable, Iterator
from functools import partial
from math import gcd, prod
from typing import Any

from ceexp import _backend
from ceexp.generators import composite as gc
from ceexp.generators.composite import (
    MultiplicativeRecord,
    divisor_count_from_exponents,
    tau_r_from_exponents,
)
from ceexp.generators.primes import iter_primes

Score = Callable[[tuple[int, ...]], int]


def heap_of_4_1_0(
    score_fn: Score,
    *,
    limit: int | None = None,
    max_exp: int | None = None,
    coprime_to: int | None = None,
    include_one: bool = False,
) -> Iterator[MultiplicativeRecord]:
    """``iter_multiplicative_records`` of 4.1.0: every exponent raised, and a seen set."""
    prime_stream = iter_primes()
    allowed: list[int] = []

    def prime_at(idx: int) -> int:
        while len(allowed) <= idx:
            p = next(prime_stream)
            if coprime_to is None or gcd(p, coprime_to) == 1:
                allowed.append(p)
        return allowed[idx]

    best = -1
    if include_one:
        if limit is None or 1 <= limit:
            best = score_fn(())
            yield MultiplicativeRecord(value=1, score=best, exponents=(), primes=())
    else:
        best = score_fn(())
    p0 = prime_at(0)
    if limit is not None and p0 > limit:
        return
    heap = [(p0, (1,))]
    seen = {p0}
    while heap:
        n, exps = heapq.heappop(heap)
        if limit is not None and n > limit:
            return
        sc = score_fn(exps)
        if sc > best:
            best = sc
            yield MultiplicativeRecord(value=n, score=sc, exponents=exps, primes=tuple(allowed[: len(exps)]))
        k = len(exps)
        cand = n * prime_at(k)
        if (limit is None or cand <= limit) and cand not in seen:
            seen.add(cand)
            heapq.heappush(heap, (cand, exps + (1,)))
        for i in range(k):
            e = exps[i]
            if max_exp is not None and e >= max_exp:
                continue
            if i == 0 or e < exps[i - 1]:
                cand = n * allowed[i]
                if (limit is None or cand <= limit) and cand not in seen:
                    seen.add(cand)
                    heapq.heappush(heap, (cand, exps[:i] + (e + 1,) + exps[i + 1 :]))


def recorded(score_fn: Score) -> tuple[Score, list[tuple[int, ...]]]:
    calls: list[tuple[int, ...]] = []

    def fn(exponents: tuple[int, ...]) -> int:
        calls.append(exponents)
        return score_fn(exponents)

    return fn, calls


def tau_score(r: int | None) -> Score:
    return divisor_count_from_exponents if r is None else partial(tau_r_from_exponents, r=r)


SCORES: dict[str, Score] = {
    "tau": divisor_count_from_exponents,
    "tau_3": partial(tau_r_from_exponents, r=3),
    "Omega": sum,
    "tau squared": lambda e: prod(x + 1 for x in e) ** 2,
}


class TestCanonicalTree(unittest.TestCase):
    def test_the_records_and_calls_of_the_heap_of_4_1_0(self) -> None:
        for (name, score), max_exp, coprime_to, include_one in itertools.product(
            SCORES.items(), (None, 2, 3), (None, 6, 7), (False, True)
        ):
            for limit in (1, 10, 10**6, 10**12):
                f_old, c_old = recorded(score)
                f_new, c_new = recorded(score)
                kwargs: dict[str, Any] = {
                    "limit": limit,
                    "max_exp": max_exp,
                    "coprime_to": coprime_to,
                    "include_one": include_one,
                }
                case = (name, max_exp, coprime_to, include_one, limit)
                self.assertEqual(
                    list(gc.iter_multiplicative_records(f_new, **kwargs)),
                    list(heap_of_4_1_0(f_old, **kwargs)),
                    case,
                )
                self.assertEqual(c_new, c_old, case)
            # Unbounded: the first records, the records of Omega being the powers of the least prime.
            count = 12 if name == "Omega" else 25
            f_old, c_old = recorded(score)
            f_new, c_new = recorded(score)
            kwargs = {"max_exp": max_exp, "coprime_to": coprime_to, "include_one": include_one}
            self.assertEqual(
                list(itertools.islice(gc.iter_multiplicative_records(f_new, **kwargs), count)),
                list(itertools.islice(heap_of_4_1_0(f_old, **kwargs), count)),
                (name, max_exp, coprime_to, include_one),
            )
            self.assertEqual(c_new, c_old)

    def test_one_call_of_the_score_per_vector(self) -> None:
        primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]

        def vectors(limit: int, max_exp: int | None, coprime_to: int | None) -> int:
            allowed = [p for p in primes if coprime_to is None or gcd(p, coprime_to) == 1]
            count = 0

            def walk(k: int, value: int, cap: int) -> None:
                nonlocal count
                if k == len(allowed):
                    return
                for e in range(1, (cap if max_exp is None else min(cap, max_exp)) + 1):
                    value *= allowed[k]
                    if value > limit:
                        return
                    count += 1
                    walk(k + 1, value, e)

            walk(0, 1, 64)
            return count

        for limit, max_exp, coprime_to in itertools.product((10**3, 10**8), (None, 2), (None, 10)):
            fn, calls = recorded(divisor_count_from_exponents)
            list(gc.iter_multiplicative_records(fn, limit=limit, max_exp=max_exp, coprime_to=coprime_to))
            # One call per vector up to the limit, and one for the vector of 1.
            self.assertEqual(len(calls), vectors(limit, max_exp, coprime_to) + 1)
            self.assertEqual(len(set(calls)), len(calls))


class TestScoresFromTheParents(unittest.TestCase):
    def test_the_records_of_the_heap_of_4_1_0(self) -> None:
        for r in (None, 0, 1, 2, 3, 4, 7):
            for max_exp, coprime_to, include_one in itertools.product(
                (None, 1, 2, 3, 5), (None, 1, 6, 30), (False, True)
            ):
                limits: tuple[int, ...] = (0, 1, 2, 10, 10**6, 10**12)
                if max_exp is not None and max_exp <= 2:
                    limits += (10**40,)
                for limit in limits:
                    self.assertEqual(
                        list(gc._tau_tree_records(r, limit, max_exp, coprime_to, include_one)),
                        list(
                            heap_of_4_1_0(
                                tau_score(r),
                                limit=limit,
                                max_exp=max_exp,
                                coprime_to=coprime_to,
                                include_one=include_one,
                            )
                        ),
                        (r, max_exp, coprime_to, include_one, limit),
                    )
                # Unbounded: tau_0 has no record past 1, and the records of tau_1 are the primorials,
                # whose walk without max_exp grows too fast for a test.
                if r == 0 or (r == 1 and max_exp is None):
                    continue
                self.assertEqual(
                    list(itertools.islice(gc._tau_tree_records(r, None, max_exp, coprime_to, include_one), 20)),
                    list(
                        itertools.islice(
                            heap_of_4_1_0(
                                tau_score(r), max_exp=max_exp, coprime_to=coprime_to, include_one=include_one
                            ),
                            20,
                        )
                    ),
                    (r, max_exp, coprime_to, include_one),
                )

    def test_other_arguments_take_the_generic_walk(self) -> None:
        # A limit that is not exactly an int, or an r past the bound of the tree, keeps the walk
        # of iter_multiplicative_records, with the same records.
        with _backend.force_stdlib():
            for kwargs in (
                {"limit": 10.0**20, "max_exp": 3},
                {"limit": True, "max_exp": 3},
                {"limit": 10**20, "max_exp": 3.0},
            ):
                got = list(gc._score_records(3, coprime_to=None, include_one=False, **kwargs))  # type: ignore[arg-type]
                want = list(gc.iter_multiplicative_records(tau_score(3), **kwargs))  # type: ignore[arg-type]
                self.assertEqual(got, want, kwargs)
            big = gc._TREE_MAX_R + 1
            self.assertEqual(
                list(gc._score_records(big, limit=2**12, max_exp=big, coprime_to=None, include_one=True)),
                list(gc.iter_multiplicative_records(tau_score(big), limit=2**12, max_exp=big, include_one=True)),
            )

    def test_the_public_generators_on_both_paths(self) -> None:
        calls: list[Callable[[], list[MultiplicativeRecord]]] = [
            lambda: list(gc._score_records(None, limit=10**18, max_exp=None, coprime_to=None, include_one=True)),
            lambda: list(gc._score_records(None, limit=10**15, max_exp=None, coprime_to=10, include_one=True)),
            lambda: list(gc._score_records(3, limit=10**60, max_exp=3, coprime_to=None, include_one=False)),
            lambda: list(gc._score_records(4, limit=10**40, max_exp=4, coprime_to=6, include_one=False)),
            lambda: list(itertools.islice(gc._score_records(5, limit=None, max_exp=5, coprime_to=None, include_one=False), 30)),
        ]
        for call in calls:
            with _backend.force_stdlib():
                python = call()
            self.assertEqual(call(), python)


@unittest.skipUnless(_backend.native() is not None, "requires ceexp-core")
class TestNativeStreams(unittest.TestCase):
    def test_the_streams_give_the_records_of_python(self) -> None:
        native = _backend.native()
        assert native is not None
        for r, max_exp in ((None, None), (None, 2), (None, 4), (3, 3), (4, 4), (5, 5), (7, 7)):
            for coprime_to, include_one in itertools.product((None, 2, 10, 30), (False, True)):
                limits: tuple[int | None, ...] = (1, 10, 10**6, 10**15)
                if max_exp is not None and max_exp <= 4:
                    limits += (10**40,)
                for limit in (*limits, None):
                    stream = native.record_stream(r, limit, max_exp, coprime_to, include_one)
                    got = []
                    while limit is not None or len(got) < 40:
                        record = stream.next_record()
                        if record is None:
                            break
                        value, score, exponents, primes = record
                        got.append(MultiplicativeRecord(value, score, tuple(exponents), tuple(primes)))
                    want = gc._tau_tree_records(r, limit, max_exp, coprime_to, include_one)
                    expected = list(want if limit is not None else itertools.islice(want, 40))
                    self.assertEqual(got, expected, (r, max_exp, coprime_to, include_one, limit))


if __name__ == "__main__":
    unittest.main()
