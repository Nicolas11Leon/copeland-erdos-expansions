"""Differential fuzzing of the streams, operators and analyzers: Rust against Python.

Hypothesis draws arguments for the public functions of ``ceexp.generators``,
``ceexp.operators`` and ``ceexp.analyzers`` that hand their work to the Rust kernels of
``ceexp-core`` (contract versions 8 to 10), and for the certificate helpers of versions 12
and 13 (the digest text of the terms and the codecs of ``.ceexp`` bodies). The draws
straddle every size at which the
dispatch switches between a kernel and the Python code (``RAD_NATIVE_MIN``,
``POW_NATIVE_MIN``, ``FORMAT_NATIVE_MIN_DIGITS``, ``WINDOW_MIN_LENGTH``,
``THERMOMETER_NATIVE_MIN``, ``RADICALS_NATIVE_MIN``), the 64-bit limit of the kernels,
the length at which batches go to the thread pool and the ends of the streams. They mix
in the elements that the kernels refuse (zero, negative numbers, integers past 64 bits,
bools, floats, strings, ``None``) and every kind of input the dispatch tells apart
(list, tuple, list subclass, range and iterator). Each example runs under
``force_backend("rust")``, under ``force_stdlib()`` and, when gmpy2 is installed, under
``force_backend("gmpy2")``, which must all agree exactly: the same items with the same
types all the way down, floats bit for bit, every field and property of the reports,
and, when a call raises, the same items before the same exception with the same message.

The kernels of the other modules have Hypothesis properties in ``test_native_*.py``,
and the kernels themselves property tests against independent oracles in
``rust/ceexp_core/tests/properties.rs``. ``CEEXP_FUZZ_EXAMPLES`` sets the number of
examples of each property (default 40); a deep run is::

    CEEXP_FUZZ_EXAMPLES=2000 PYTHONPATH=src python3 -m unittest discover -s tests -p test_differential_fuzz.py

The module is skipped when ``ceexp-core`` or Hypothesis is not installed.
"""

from __future__ import annotations

import dataclasses
import inspect
import os
import unittest
from collections.abc import Callable, Iterable
from fractions import Fraction
from functools import partial, reduce
from itertools import islice
from operator import mul
from typing import Any

from ceexp import _backend, certificate
from ceexp import operators as op
from ceexp.analyzers import modular_stats as ms
from ceexp.analyzers import pattern_finder as pf
from ceexp.generators import composite as gc
from ceexp.generators import primes as gpr
from ceexp.generators import rings as gr
from ceexp.operators import _batches, arithmetic, modular, positional

try:
    from hypothesis import HealthCheck, given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
U64_MAX = (1 << 64) - 1
# Batches at least this long run on the thread pool of ceexp-core (contract version 10).
PARALLEL_MIN = 1 << 10
SMALL_PRIMES = tuple(p for p in range(2, 200) if all(p % d for d in range(2, p)))


# ---------------------------------------------------------------------------------------
# Outcomes
# ---------------------------------------------------------------------------------------


def _canon(x: Any) -> Any:
    """Exact, type-tagged form of a result: equal forms mean equal values of equal types
    all the way down, floats bit for bit, dicts in their order."""
    t = type(x)
    if x is None or t is bool or t is int or t is str:
        return (t.__name__, x)
    if t is float:
        return ("float", x.hex())
    if t is Fraction:
        return ("Fraction", x.numerator, x.denominator)
    if t is list or t is tuple:
        return (t.__name__, *map(_canon, x))
    if t is dict:
        return ("dict", *((_canon(k), _canon(v)) for k, v in x.items()))
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        fields = tuple((f.name, _canon(getattr(x, f.name))) for f in dataclasses.fields(x))
        properties = tuple(
            (name, _outcome(partial(getattr, x, name)))
            for name, _ in inspect.getmembers(t, lambda a: isinstance(a, property))
            if not name.startswith("_")
        )
        return (t.__qualname__, fields, properties)
    raise TypeError(f"no canonical form for {t.__module__}.{t.__qualname__}")


def _outcome(run: Callable[[], Any]) -> Any:
    """The canonical form of what ``run()`` returns, or of the exception it raises."""
    try:
        return ("returned", _canon(run()))
    except Exception as exc:  # the exception is the outcome
        return ("raised", type(exc).__qualname__, str(exc))


def _drain(make: Callable[[], Iterable[Any]], count: int | None = None) -> Callable[[], Any]:
    """A run that drains ``make()`` (its first ``count`` items when given): the items,
    then the exception, if one ends the iteration."""

    def run() -> Any:
        items: list[Any] = []
        try:
            for item in make() if count is None else islice(make(), count):
                items.append(item)
        except Exception as exc:  # the items before the exception are part of the outcome
            return ("items", _canon(items), "raised", type(exc).__qualname__, str(exc))
        return ("items", _canon(items))

    return run


class _List(list[Any]):
    """A list subclass, which the dispatch reads like any other sequence."""


@dataclasses.dataclass(frozen=True)
class Seq:
    """An input sequence that can be made afresh for each backend (an iterator is spent
    by the first run)."""

    kind: str
    items: tuple[Any, ...] | range

    def make(self) -> Any:
        if self.kind == "range":
            return self.items
        if self.kind == "tuple":
            return tuple(self.items)
        if self.kind == "list subclass":
            return _List(self.items)
        if self.kind == "iterator":
            return iter(self.items)
        return list(self.items)


# ---------------------------------------------------------------------------------------
# Strategies
# ---------------------------------------------------------------------------------------

if HAS_HYPOTHESIS:

    def fuzz(scale: float = 1.0) -> Any:
        """Settings with ``scale * EXAMPLES`` examples and no deadline: the Python
        reference is slow by design."""
        return settings(
            max_examples=max(1, int(EXAMPLES * scale)),
            deadline=None,
            suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large],
        )

    def around(threshold: int, spread: int = 3) -> st.SearchStrategy[int]:
        return st.integers(max(0, threshold - spread), threshold + spread)

    def smooth(max_exp: int) -> st.SearchStrategy[int]:
        """Products of up to five powers of primes below 200."""
        factors = st.lists(st.tuples(st.sampled_from(SMALL_PRIMES), st.integers(1, max_exp)), min_size=1, max_size=5)
        return factors.map(lambda fs: reduce(mul, (p**e for p, e in fs), 1))

    def rad_friendly(cofactor_bits: int, extremes: bool = True) -> st.SearchStrategy[int]:
        """Positive integers whose radical the Python reference finds by trial division
        in at most ``2**(cofactor_bits / 2)`` steps: small values, values around
        ``RAD_NATIVE_MIN``, smooth numbers times a cofactor of ``cofactor_bits`` bits (on
        both sides of 2**64) and, with ``extremes``, the largest 64-bit values, whose
        prime factors are all below 2**23. The product of two extremes is not friendly:
        ``rad((2**64 - 1)**2)`` divides up to 6700417."""
        friendly = [
            st.integers(1, 1 << cofactor_bits),
            around(arithmetic.RAD_NATIVE_MIN),
            st.builds(mul, smooth(12), st.integers(1, 1 << cofactor_bits)),
        ]
        if extremes:
            friendly.append(st.sampled_from((U64_MAX, U64_MAX - 1, 1 << 63, 1 << 64, 3 << 64)))
        return st.one_of(*friendly)

    # Elements that no kernel takes: the dispatch must fall back to Python before them,
    # or raise as Python does.
    refused = st.sampled_from((0, -1, -12, -(1 << 70), True, False, 2.0, 7.5, "7", None))
    # Any 64-bit value or a little past it, with small values and values near 2**64.
    u64ish = st.one_of(
        st.integers(1, 1 << 16),
        st.integers(1, U64_MAX),
        st.integers(U64_MAX - 1_000, U64_MAX + 1_000),
        st.integers(1 << 64, 1 << 72),
    )
    window_sizes = st.one_of(st.integers(0, 40), around(_batches.WINDOW_MIN_LENGTH))
    thermometer_sizes = st.one_of(st.integers(0, 40), around(ms.THERMOMETER_NATIVE_MIN))
    radicals_sizes = st.one_of(st.integers(0, 40), around(pf.RADICALS_NATIVE_MIN))
    pool_sizes = st.one_of(around(PARALLEL_MIN, 2), st.integers(PARALLEL_MIN, 3 * PARALLEL_MIN))
    bases = st.one_of(st.just(10), st.integers(2, 36))
    caps = st.one_of(st.none(), st.integers(0, 400))

    @st.composite
    def seqs(
        draw: Any,
        values: st.SearchStrategy[Any],
        sizes: st.SearchStrategy[int],
        starts: st.SearchStrategy[int] | None = None,
        max_step: int = 1_000,
    ) -> Seq:
        """A list, tuple, list subclass or iterator of ``values``, now and then with one
        refused element, or a range from ``starts`` (when given), of a length from
        ``sizes``."""
        size = draw(sizes)
        kinds = ["list", "tuple", "list subclass", "iterator"] + (["range"] if starts is not None else [])
        kind = draw(st.sampled_from(kinds))
        if kind == "range":
            assert starts is not None
            start = draw(starts)
            step = draw(st.integers(-max_step, max_step).filter(bool))
            return Seq(kind, range(start, start + step * size, step))
        items = draw(st.lists(values, min_size=size, max_size=size))
        if items and draw(st.integers(0, 5)) == 0:
            items[draw(st.integers(0, len(items) - 1))] = draw(refused)
        return Seq(kind, tuple(items))

    def digit_counts(max_zeros: int) -> st.SearchStrategy[int]:
        """Zero counts: small ones, and now and then counts that only a cap can bound."""
        return st.one_of(st.integers(0, max_zeros), st.sampled_from((1 << 32, U64_MAX, 1 << 64)))


# ---------------------------------------------------------------------------------------
# Properties
# ---------------------------------------------------------------------------------------


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
@unittest.skipUnless(HAS_HYPOTHESIS, "hypothesis is not installed")
class TestDifferentialFuzz(unittest.TestCase):
    def assert_agree(self, run: Callable[[], Any]) -> None:
        """``run()`` gives the same outcome on the Rust backend and on the reference, and on
        gmpy2 when it is installed."""
        with _backend.force_backend("rust"):
            fast = _outcome(run)
        with _backend.force_stdlib():
            reference = _outcome(run)
        self.assertEqual(fast, reference)
        if "gmpy2" in _backend.available_backends():
            with _backend.force_backend("gmpy2"):
                self.assertEqual(_outcome(run), reference)

    if HAS_HYPOTHESIS:
        # Operators (contract version 9).

        @fuzz()
        @given(n=st.one_of(rad_friendly(28), refused))
        def test_radicals(self, n: Any) -> None:
            self.assert_agree(lambda: op.rad(n))

        @fuzz()
        @given(seq=seqs(rad_friendly(24), window_sizes, starts=st.integers(1, 1 << 20)))
        def test_radical_sequences(self, seq: Seq) -> None:
            self.assert_agree(_drain(lambda: op.rad_sequence(seq.make())))

        @fuzz()
        @given(
            a=seqs(rad_friendly(14, extremes=False), window_sizes, starts=st.integers(1, 1 << 12), max_step=20),
            b=seqs(rad_friendly(14, extremes=False), window_sizes, starts=st.integers(1, 1 << 12), max_step=20),
        )
        def test_radicals_of_products(self, a: Seq, b: Seq) -> None:
            # rad(a b): the reference divides the product, so both cofactors stay small.
            self.assert_agree(_drain(lambda: op.diag_rad(a.make(), b.make())))

        # The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de residuo
        # modular)).
        @fuzz()
        @given(
            n=st.one_of(u64ish, around(modular.POW_NATIVE_MIN), refused),
            base=st.one_of(st.integers(0, 40), u64ish, refused),
        )
        def test_power_residues(self, n: Any, base: Any) -> None:
            self.assert_agree(lambda: op.modular_power_residue(n, base=base))

        # The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de residuo
        # modular)).
        @fuzz()
        @given(
            seq=seqs(u64ish, st.one_of(window_sizes, pool_sizes), starts=u64ish),
            base=st.one_of(st.integers(0, 40), u64ish, refused),
            mask=st.booleans(),
        )
        def test_residue_sequences(self, seq: Seq, base: Any, mask: bool) -> None:
            operator = op.extinction_mask if mask else op.iter_modular_residue
            self.assert_agree(_drain(lambda: operator(seq.make(), base=base)))

        @fuzz()
        @given(
            n=st.one_of(
                st.integers(-(1 << 70), 1 << 300),
                st.integers(0, 36**positional.FORMAT_NATIVE_MIN_DIGITS),
                st.integers(U64_MAX - 10, U64_MAX + 10),
                refused,
            ),
            base=st.one_of(bases, st.integers(-2, 40)),
        )
        def test_digits_in_a_base(self, n: Any, base: int) -> None:
            self.assert_agree(lambda: op.format_in_base(n, base))

        # The positional zero-padding operators M1 (pad_const) and M2 (pad_linear) (estiramiento).
        @fuzz()
        @given(
            seq=seqs(st.one_of(st.integers(0, 1 << 20), u64ish), window_sizes, starts=st.integers(0, 1 << 40)),
            zeros=digit_counts(6),
            start_zeros=digit_counts(6),
            step=digit_counts(4),
            max_terms=caps,
            max_digits=st.one_of(st.integers(0, 2_000), st.none()),
            base=st.one_of(bases, st.integers(0, 40)),
            which=st.sampled_from(("concat_digits", "pad_const", "pad_linear")),
        )
        def test_padded_concatenations(
            self,
            seq: Seq,
            zeros: int,
            start_zeros: int,
            step: int,
            max_terms: int | None,
            max_digits: int | None,
            base: int,
            which: str,
        ) -> None:
            if max_digits is None and max(zeros, start_zeros, step) > 1_000:
                max_digits = 1_000  # only a cap bounds the zeros
            caps = {"max_terms": max_terms, "max_digits": max_digits, "base": base}
            if which == "concat_digits":
                self.assert_agree(lambda: op.concat_digits(seq.make(), **caps))
            elif which == "pad_const":
                self.assert_agree(lambda: op.pad_const(seq.make(), zeros, **caps))
            else:
                self.assert_agree(lambda: op.pad_linear(seq.make(), start_zeros=start_zeros, step=step, **caps))

        # CrossPad, the cross zero-padding operator (estiramiento).
        @fuzz()
        @given(
            values=seqs(st.one_of(st.integers(0, 1 << 20), u64ish), window_sizes),
            zeros=seqs(digit_counts(5), window_sizes),
            mods=seqs(st.integers(0, 40), window_sizes),
            max_terms=caps,
            max_digits=st.one_of(st.integers(0, 2_000), st.none()),
            cap_zeros=st.one_of(st.none(), st.integers(0, 40), st.just(U64_MAX)),
            base=st.one_of(bases, st.integers(0, 40)),
            hexagonal=st.booleans(),
        )
        def test_cross_padded_concatenations(
            self,
            values: Seq,
            zeros: Seq,
            mods: Seq,
            max_terms: int | None,
            max_digits: int | None,
            cap_zeros: int | None,
            base: int,
            hexagonal: bool,
        ) -> None:
            if max_digits is None and (cap_zeros is None or cap_zeros > 1_000):
                max_digits = 1_000  # only a cap bounds the zeros
            kw = {"max_terms": max_terms, "max_digits": max_digits, "cap_zeros": cap_zeros, "base": base}
            if hexagonal:
                self.assert_agree(lambda: op.hex_combine(values.make(), zeros.make(), mods.make(), **kw))
            else:
                self.assert_agree(lambda: op.cross_pad(values.make(), zeros.make(), **kw))

        @fuzz()
        @given(
            seq=seqs(st.one_of(st.integers(1, 1 << 20), u64ish), window_sizes, starts=st.integers(1, 1 << 40)),
            terms=st.one_of(st.integers(-2, 60), st.just(U64_MAX)),
            base=st.one_of(bases, st.integers(0, 40)),
        )
        def test_staircases(self, seq: Seq, terms: int, base: int) -> None:
            self.assert_agree(lambda: op.staircase_digits(seq.make(), terms=terms, base=base))

        # The carry-free radical embedding Phi_b(n) (escala de Copeland–Erdős radical).
        @fuzz()
        @given(
            # The reference lists every prime up to the largest prime factor of n by trial
            # division, so the factors stay below 2**14 (2**64 - 1 takes it 13 s).
            n=st.one_of(
                st.integers(1, 1 << 14),
                st.builds(mul, smooth(2), st.integers(1, 1 << 12)),
                st.sampled_from((1 << 63, 1 << 64, 3 << 64)),
                refused,
            ),
            base=st.one_of(bases, st.integers(0, 40)),
            min_primes=st.one_of(st.none(), st.integers(-3, 40)),
        )
        def test_radical_embeddings(self, n: Any, base: int, min_primes: int | None) -> None:
            self.assert_agree(lambda: op.radical_embed_digits(n, base=base, min_primes=min_primes))

        # Analyzers (contract version 10).

        # The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de residuo
        # modular)).
        @fuzz()
        @given(
            seq=seqs(u64ish, st.one_of(thermometer_sizes, pool_sizes), starts=u64ish),
            base=st.one_of(st.integers(0, 40), u64ish, refused),
        )
        def test_modular_thermometer(self, seq: Seq, base: Any) -> None:
            self.assert_agree(lambda: ms.analyze_modular_thermometer(seq.make(), base=base))

        @fuzz()
        @given(
            seq=st.one_of(st.none(), seqs(rad_friendly(24), radicals_sizes, starts=st.integers(1, 1 << 20))),
            cf_terms=st.one_of(st.none(), st.lists(st.integers(0, 400), max_size=30)),
            engel_terms=st.one_of(st.none(), st.lists(st.integers(1, 6), max_size=30)),
            cf_peak_threshold=st.integers(0, 300),
            min_plateau_len=st.integers(0, 5),
        )
        def test_patterns(
            self,
            seq: Seq | None,
            cf_terms: list[int] | None,
            engel_terms: list[int] | None,
            cf_peak_threshold: int,
            min_plateau_len: int,
        ) -> None:
            self.assert_agree(
                lambda: pf.detect_patterns(
                    None if seq is None else seq.make(),
                    cf_terms=cf_terms,
                    engel_terms=engel_terms,
                    cf_peak_threshold=cf_peak_threshold,
                    min_plateau_len=min_plateau_len,
                )
            )

        # Generators (contract version 8).

        @fuzz()
        @given(
            limit=st.one_of(st.none(), st.integers(-3, 300_000), around(1 << 17)),
            segment_size=st.sampled_from((None, 1_000, 4_096, 65_536, 100_003)),
            count=st.integers(0, 30_000),
        )
        def test_primes(self, limit: int | None, segment_size: int | None, count: int) -> None:
            kw = {} if segment_size is None else {"segment_size": segment_size}
            self.assert_agree(_drain(lambda: gpr.iter_primes(limit=limit, **kw), count))

        # Irreducibles of Z[1/b] (primos nicolianos, for b = 10), and the semiprimes coprime to b.
        @fuzz()
        @given(
            base=st.one_of(st.integers(-2, 1_000), st.sampled_from((2**61 - 1, U64_MAX, 1 << 64))),
            limit=st.one_of(st.none(), st.integers(-3, 100_000)),
            count=st.integers(0, 5_000),
            semiprimes=st.booleans(),
        )
        def test_primes_and_semiprimes_coprime_to_a_base(
            self, base: int, limit: int | None, count: int, semiprimes: bool
        ) -> None:
            stream = gr.iter_z_inv_b_semiprimes if semiprimes else gr.iter_z_inv_b_primes
            self.assert_agree(_drain(lambda: stream(base, limit=limit), count))

        @fuzz()
        @given(
            k=st.integers(-1, 9),
            limit=st.one_of(st.none(), st.integers(-3, 100_000)),
            segment_size=st.sampled_from((None, 1_000, 32_768, 65_537)),
            count=st.integers(0, 5_000),
        )
        def test_almost_primes(self, k: int, limit: int | None, segment_size: int | None, count: int) -> None:
            kw = {} if segment_size is None else {"segment_size": segment_size}
            self.assert_agree(_drain(lambda: gpr.iter_k_almost_primes(k, limit=limit, **kw), count))

        @fuzz()
        @given(limit=st.one_of(st.none(), st.integers(-3, 300_000)), count=st.integers(0, 10_000))
        def test_semiprimes(self, limit: int | None, count: int) -> None:
            self.assert_agree(_drain(lambda: gpr.iter_semiprimes(limit=limit), count))

        # Certificates (contract version 12): the text of terms_sha256, across the paths that
        # the float value of a term chooses (i64, up to 300 digits, the engine) and the terms
        # that fall back to the Python join (bool).
        @fuzz()
        @given(
            terms=st.lists(
                st.one_of(
                    st.integers(-(1 << 70), 1 << 70),
                    u64ish,
                    st.integers(-(10**340), 10**340),
                    st.sampled_from(
                        (2**63 - 1, 2**63, -(2**63), -(2**63) - 1, 9 * 10**18, 10**300 - 1, 10**300, 2**1024, -(2**1024), True)
                    ),
                ),
                max_size=40,
            ),
            as_list=st.booleans(),
        )
        def test_terms_sha256(self, terms: list[int], as_list: bool) -> None:
            seq = terms if as_list else tuple(terms)
            self.assert_agree(lambda: certificate._compute_terms_sha256(seq))

        # Codecs of .ceexp v3 bodies (contract version 13): the bytes of the terms in each
        # codec, with the terms that a codec refuses and those that fall back to the Python
        # encoder (bool); and the terms, or the error, of bodies with a bit flipped, bytes
        # cut or a term count off by one, which the bridge refuses where Python does.
        @fuzz()
        @given(
            codec=st.sampled_from(certificate.CEEXP_CODECS),
            terms=st.lists(
                st.one_of(
                    st.integers(1, 40),
                    st.integers(-(1 << 70), 1 << 70),
                    u64ish,
                    st.integers(-(10**340), 10**340),
                    st.sampled_from((0, 1, 2, -1, 2**63 - 1, 2**63, -(2**63), -(2**63) - 1, True)),
                ),
                max_size=40,
            ),
            as_list=st.booleans(),
        )
        def test_ceexp_encode(self, codec: str, terms: list[int], as_list: bool) -> None:
            seq = terms if as_list else tuple(terms)
            self.assert_agree(lambda: certificate._encode_ceexp_terms(seq, codec))

        @fuzz()
        @given(
            codec=st.sampled_from(certificate.CEEXP_CODECS),
            terms=st.lists(st.one_of(st.integers(0, 40), st.integers(0, 1 << 70)), max_size=40),
            flip=st.one_of(st.none(), st.integers(0, 1 << 16)),
            cut=st.integers(0, 2),
            off=st.sampled_from((-1, 0, 0, 1)),
        )
        def test_ceexp_decode(self, codec: str, terms: list[int], flip: int | None, cut: int, off: int) -> None:
            valid = [t + 2 for t in terms]  # inside the domain of every codec
            with _backend.force_stdlib():
                body = bytearray(certificate._encode_ceexp_terms(valid, codec))
            if flip is not None and body:
                body[flip % len(body)] ^= 1 << (flip % 8)
            payload = bytes(body[: len(body) - cut])
            self.assert_agree(lambda: certificate._decode_ceexp_terms(payload, len(valid) + off, codec))

        @fuzz()
        @given(
            codec=st.sampled_from(certificate.CEEXP_CODECS),
            body=st.binary(max_size=48),
            count=st.integers(-1, 64),
        )
        def test_ceexp_decode_arbitrary_bytes(self, codec: str, body: bytes, count: int) -> None:
            self.assert_agree(lambda: certificate._decode_ceexp_terms(body, count, codec))

        # Coprime-to-b highly composite numbers, Z[1/b]-HCN (antiprimos decimales, for b = 10),
        # and the records of tau_r; for r = 2, the highly semiprime-divisible numbers
        # (antisemiprimos).
        @fuzz()
        @given(
            which=st.sampled_from(("hcns", "coprime hcns", "tau_r", "records", "custom score")),
            r=st.integers(-1, 7),
            base=st.one_of(st.integers(-1, 300), st.sampled_from((U64_MAX, 1 << 64))),
            limit=st.one_of(st.none(), st.integers(-2, 10**15)),
            max_exp=st.one_of(st.none(), st.integers(-1, 4)),
            coprime_to=st.one_of(st.none(), st.integers(-1, 300), st.just(U64_MAX)),
            include_one=st.one_of(st.booleans(), st.just(1)),
            count=st.integers(0, 60),
        )
        def test_records(
            self,
            which: str,
            r: int,
            base: int,
            limit: int | None,
            max_exp: int | None,
            coprime_to: int | None,
            include_one: bool,
            count: int,
        ) -> None:
            def make() -> Iterable[Any]:
                if which == "hcns":
                    return gc.iter_hcns(limit=limit, include_one=include_one)
                if which == "coprime hcns":
                    return gc.iter_coprime_hcns(base, limit=limit, include_one=include_one)
                if which == "tau_r":
                    return gc.iter_tau_r_records(r, limit=limit, coprime_to=coprime_to)
                score: Callable[[tuple[int, ...]], int] = (
                    gc.divisor_count_from_exponents if which == "records" else lambda exps: sum(exps) + len(exps)
                )
                return gc.iter_multiplicative_records(
                    score, limit=limit, max_exp=max_exp, coprime_to=coprime_to, include_one=include_one
                )

            self.assert_agree(_drain(make, count))

        @fuzz()
        @given(coprime_to=st.one_of(st.none(), st.integers(-1, 1_000), st.just(U64_MAX)), count=st.integers(0, 40))
        def test_primorials(self, coprime_to: int | None, count: int) -> None:
            self.assert_agree(_drain(lambda: gpr.iter_primorials(coprime_to=coprime_to), count))

        # Irreducibles of the bounded decimal level D_k (primos nicolianos, for base 10).
        @fuzz()
        @given(
            k_base=st.one_of(
                st.tuples(st.integers(-1, 4), st.integers(-1, 12)),
                st.tuples(st.integers(1, 3), st.integers(2, 36)),
            ),
            uncovered=st.booleans(),
        )
        def test_decimal_levels(self, k_base: tuple[int, int], uncovered: bool) -> None:
            k, base = k_base
            level = gr.decimal_cross_level_uncovered if uncovered else gr.decimal_level_irreducibles
            self.assert_agree(lambda: level(k, base=base))


if __name__ == "__main__":
    unittest.main()
