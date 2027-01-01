"""Answers of NLPReal that do not depend on the precisions asked before (V421-2.2, #503).

A quotient by a tiny divisor and a real power of a tiny positive base asked for few guard bits:
on a fresh object their enclosures held zero, so ``1 / 2**-5000`` raised ``ZeroDivisionError``
and ``(2**-128)**2`` raised ``ValueError`` (``x**y requires x > 0``), while the same calls
answered once a higher precision had been asked of the same object (audit S04). The division
and the real power now refine an operand whose enclosure still holds zero up to a limit that,
for an exact rational known to be nonzero, includes the bits its magnitude needs. Where the
sign is decided at once, each operand is asked once, which these tests check with recording
oracles, and the exceptions are those of 4.2.0.
"""

from __future__ import annotations

import unittest
from collections.abc import Callable
from fractions import Fraction

from ceexp.compute.interval_ops import BinInterval, iv_from_rational
from ceexp.compute.real import NLPReal, _Div, _evaluate, _sign_guard_limit

MODES = ("truncate", "floor", "ceil", "nearest")


def _places(v: Fraction, d: int, mode: str) -> str:
    t = v * 10**d
    k = {"floor": t.__floor__(), "ceil": t.__ceil__(), "nearest": (t + Fraction(1, 2)).__floor__()}.get(mode, int(t))
    raw = str(abs(k)).rjust(d + 1, "0")
    text = f"{raw[:-d]}.{raw[-d:]}" if d else raw
    return f"-{text}" if k < 0 else text


def _oracle(q: Fraction, log: list[int] | None = None) -> Callable[[int], BinInterval]:
    """An oracle for ``q`` that hides that ``q`` is rational, and records the precisions asked."""

    def bound(bits: int) -> BinInterval:
        if log is not None:
            log.append(bits)
        return iv_from_rational(q.numerator, q.denominator, bits)

    return bound


class ProgressAndSignTests(unittest.TestCase):
    def test_fresh_and_warm_objects_give_the_same_digits(self) -> None:
        cases: list[tuple[str, Callable[[], NLPReal], Fraction]] = [
            ("(2^-128)^2", lambda: NLPReal(Fraction(1, 1 << 128)) ** NLPReal(2), Fraction(1, 1 << 256)),
            ("(2^-256)^3", lambda: NLPReal(Fraction(1, 1 << 256)) ** NLPReal(3), Fraction(1, 1 << 768)),
            ("oracle 2^-128 ^2", lambda: NLPReal(_oracle(Fraction(1, 1 << 128))) ** NLPReal(2), Fraction(1, 1 << 256)),
            ("1 / 2^-5000", lambda: NLPReal(_oracle(Fraction(1))) / NLPReal(Fraction(1, 1 << 5000)), Fraction(1 << 5000)),
            ("3 / (7 * 2^-3000)", lambda: NLPReal(_oracle(Fraction(3))) / NLPReal(Fraction(7, 1 << 3000)), Fraction(3 << 3000, 7)),
        ]
        for label, make, exact in cases:
            for d in (0, 10, 80):
                for mode in MODES:
                    with self.subTest(case=label, d=d, mode=mode):
                        expected = _places(exact, d, mode)
                        cold = make().digits(d, rounding=mode, max_digits=d + 2000)
                        warm = make()
                        warm.interval(12000)
                        self.assertEqual(cold, expected)
                        self.assertEqual(warm.digits(d, rounding=mode, max_digits=d + 2000), expected)

    def test_bases_and_divisors_whose_sign_is_not_positive_keep_their_errors(self) -> None:
        one = NLPReal(_oracle(Fraction(1)))
        with self.assertRaisesRegex(ValueError, "requires x > 0"):
            (NLPReal(_oracle(Fraction(-1, 1 << 128))) ** NLPReal(2)).digits(10)
        with self.assertRaisesRegex(ValueError, "requires x > 0"):
            (NLPReal(Fraction(-3, 2)) ** NLPReal(Fraction(1, 2))).digits(10)
        with self.assertRaisesRegex(ValueError, "requires x > 0"):
            (NLPReal(_oracle(Fraction(0))) ** NLPReal(2)).digits(10)
        with self.assertRaisesRegex(ZeroDivisionError, "still contains zero"):
            (one / NLPReal(_oracle(Fraction(0)))).digits(10)
        # A divisor given by an oracle, whose sign nothing proves, smaller than 2**-(bits + 4096):
        # 4.2.0 raised ZeroDivisionError and so does 4.2.1 (the limit of the plan, V421-2.2).
        with self.assertRaisesRegex(ZeroDivisionError, "still contains zero"):
            (one / NLPReal(_oracle(Fraction(1, 1 << 9000)))).digits(0)

    def test_an_operand_whose_sign_is_decided_is_asked_once(self) -> None:
        for evaluate in ("bound", "steps"):
            with self.subTest(evaluate=evaluate):
                base_log: list[int] = []
                exponent_log: list[int] = []
                power = NLPReal(_oracle(Fraction(3, 2), base_log)) ** NLPReal(_oracle(Fraction(5, 7), exponent_log))
                assert power._op is not None
                (power._op.bound(100) if evaluate == "bound" else _evaluate(power._op, 100))
                self.assertEqual((base_log, exponent_log), ([132], [132]))
                num_log: list[int] = []
                den_log: list[int] = []
                quotient = _Div(NLPReal(_oracle(Fraction(5, 3), num_log)), NLPReal(_oracle(Fraction(-7, 4), den_log)))
                (quotient.bound(100) if evaluate == "bound" else _evaluate(quotient, 100))
                # The divisor first, at 80 bits more, and then the dividend at 34.
                self.assertEqual((den_log, num_log), ([180], [134]))

    def test_the_guard_limit(self) -> None:
        self.assertEqual(_sign_guard_limit(NLPReal(_oracle(Fraction(1, 1 << 5000))), 10), 4106)
        self.assertEqual(_sign_guard_limit(NLPReal(0), 10), 4106)
        self.assertEqual(_sign_guard_limit(NLPReal(5), 10), 4106)
        # Numerator and denominator of as many bits: |q| >= 1/2, two bits more.
        self.assertEqual(_sign_guard_limit(NLPReal(Fraction(3, 2)), 10), 4108)
        self.assertEqual(_sign_guard_limit(NLPReal(Fraction(1, 1 << 5000)), 10), 4106 + 5002)
        self.assertEqual(_sign_guard_limit(NLPReal(Fraction(-7, 1 << 3000)), 0), 4096 + 2998 + 2)


if __name__ == "__main__":
    unittest.main()
