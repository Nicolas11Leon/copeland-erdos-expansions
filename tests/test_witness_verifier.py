"""The verifier of prime-purity certificates refuses malformed data (V421-3.5, #510).

``PrimePurityCertificate.verify`` checks the witnesses and both windows of a certificate from
scratch. On 4.2.0 it used the fields as they came: it accepted a base and a lower threshold given
as floats, and raised on a witness over zero, on a window given as a float or ``None`` and on
witnesses given as floats (audit S11). It now answers ``False`` for every field that does not
have its declared type, before any arithmetic, and accepts the certificates of
``certify_prime_purity_thresholds`` as before.
"""

from __future__ import annotations

import dataclasses
import unittest
from collections.abc import Callable
from decimal import Decimal
from fractions import Fraction
from typing import Any

from ceexp.generators.rings import PrimePurityCertificate, certify_prime_purity_thresholds

# Bases with two or more distinct prime factors.
BASES = (6, 10, 12, 14, 15, 18, 20, 21, 22, 24, 26, 28, 30, 33, 35, 36, 42, 60)

Bad = Callable[[Any], Any]


class _Int(int):
    """An ``int`` subclass: its arithmetic is that of ``int``, so a certificate holding it stays
    valid."""


def _bad_integers(n: int) -> list[Any]:
    """Values of the wrong type or range for an ``int`` field worth ``n``."""
    return [float(n), Fraction(n), Decimal(n), complex(n), str(n), None, True, False, (n,), [n]]


def _bad_thresholds(t: Fraction) -> list[Any]:
    """Values of the wrong type for a ``Fraction`` field worth ``t``."""
    return [float(t), Decimal(t.numerator) / Decimal(t.denominator), str(t), None, True, round(t), (t.numerator, t.denominator)]


def _bad_witnesses(w: tuple[int, int]) -> list[Any]:
    """Malformed witnesses next to ``w = (p, u)``."""
    p, u = w
    return [
        (p, 0),
        (0, u),
        (-p, u),
        (p, -u),
        (float(p), u),
        (p, float(u)),
        (float(p), float(u)),
        (Fraction(p), u),
        (p, Decimal(u)),
        (True, u),
        [p, u],
        (p,),
        (p, u, 1),
        f"{p}/{u}",
        None,
    ]


class WitnessVerifierTests(unittest.TestCase):
    certificates: dict[int, PrimePurityCertificate]

    @classmethod
    def setUpClass(cls) -> None:
        cls.certificates = {base: certify_prime_purity_thresholds(base) for base in BASES}

    def test_valid_certificates_are_accepted(self) -> None:
        for base, cert in self.certificates.items():
            with self.subTest(base=base):
                self.assertIs(cert.verify(), True)

    def test_int_subclasses_are_ints(self) -> None:
        cert = self.certificates[10]
        same = dataclasses.replace(
            cert,
            base=_Int(cert.base),
            lower_window=_Int(cert.lower_window),
            upper_witness=(_Int(cert.upper_witness[0]), _Int(cert.upper_witness[1])),
        )
        self.assertIs(same.verify(), True)

    def test_malformed_fields_are_refused_without_raising(self) -> None:
        cases = 0
        for base in (6, 10, 30):
            cert = self.certificates[base]
            fields: dict[str, list[Any]] = {
                "base": _bad_integers(cert.base) + [0, 1, -cert.base],
                "lower_window": _bad_integers(cert.lower_window) + [0, -cert.lower_window],
                "upper_window": _bad_integers(cert.upper_window) + [0, -cert.upper_window],
                "lower_threshold": _bad_thresholds(cert.lower_threshold),
                "upper_threshold": _bad_thresholds(cert.upper_threshold),
                "lower_witness": _bad_witnesses(cert.lower_witness),
                "upper_witness": _bad_witnesses(cert.upper_witness),
            }
            for field, values in fields.items():
                for value in values:
                    with self.subTest(base=base, field=field, value=value):
                        self.assertIs(dataclasses.replace(cert, **{field: value}).verify(), False)
                    cases += 1
        self.assertEqual(cases, 3 * (13 + 12 + 12 + 7 + 7 + 15 + 15))

    def test_well_formed_wrong_values_are_still_refused(self) -> None:
        # The types are right and a value is not: the checks of 4.2.0 refuse these as before.
        cert = self.certificates[10]
        p, u = cert.lower_witness
        wrong: dict[str, Bad] = {
            "another lower threshold": lambda c: dataclasses.replace(c, lower_threshold=Fraction(p + 2, u)),
            "witness not attaining it": lambda c: dataclasses.replace(c, lower_witness=(p + 2, u)),
            "witness of a composite": lambda c: dataclasses.replace(c, lower_witness=(p * 3, u * 3)),
            "window not smooth": lambda c: dataclasses.replace(c, lower_window=c.lower_window + 1),
            "window below the least prime": lambda c: dataclasses.replace(c, upper_window=2),
            "base of one prime": lambda c: dataclasses.replace(c, base=16),
            "thresholds swapped": lambda c: dataclasses.replace(c, lower_threshold=c.upper_threshold, upper_threshold=c.lower_threshold),
        }
        for label, change in wrong.items():
            with self.subTest(label):
                self.assertIs(change(cert).verify(), False)


if __name__ == "__main__":
    unittest.main()
