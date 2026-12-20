"""Cross-check of the independent verifier `scripts/verify_ceexp.py` against `ceexp` (G-E3).

The verifier implements the `.ceexp` v3 container of ADR-0014 and the JSON certificate from
their specification, with the standard library alone. These tests require it to accept
exactly the files that `from_ceexp` and `ExpansionCertificate.from_json` accept, to read
them as the same certificates, and to report the status of
`verify_certificate(cert, recompute=False)` for them.
"""

from __future__ import annotations

import ast
import hashlib
import json
import random
import struct
import subprocess
import sys
import tempfile
import unittest
from collections.abc import Callable
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "verify_ceexp.py"
if not SCRIPT.exists():
    raise unittest.SkipTest("scripts/verify_ceexp.py is not packaged in sdist")
if str(SCRIPT.parent) not in sys.path:
    sys.path.insert(0, str(SCRIPT.parent))

import ceexp  # noqa: E402
import verify_ceexp  # noqa: E402
from ceexp.certificate import (  # noqa: E402
    CEEXP_CODECS,
    CEEXP_MAGIC,
    GUARANTEE_BUILTIN,
    GUARANTEE_CUSTOM_CERTIFIER,
    GUARANTEE_USER_ASSUMED,
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_merkle_root,
    _compute_terms_sha256,
    _decode_ceexp_terms,
    _decode_interval_section,
    _hash_block_bytes,
    certify_expansion,
    certify_rational_interval,
    from_ceexp,
    to_ceexp,
    verify_certificate,
)

# Certificates written by `ExpansionCertificate.to_json()` of ceexp 4.0.0, the release that
# froze the JSON certificate (schema_version = 2).
GOLDEN_V4_0_0 = ROOT / "tests" / "fixtures" / "certificates_v4_0_0.json"

DIGITS = ceexp.copeland_erdos_digits(40)
HUGE = (1 << 300) + 123456789
FIELDS = (
    "schema_version",
    "algorithm",
    "base",
    "digits",
    "base_digits",
    "lo_num",
    "hi_num",
    "den",
    "max_terms",
    "guard",
    "terms",
    "terms_sha256",
    "interval_sha256",
    "ceexp_version",
    "engine",
    "guarantee_level",
)


def _custom(
    algorithm: str,
    terms: tuple[int, ...],
    *,
    base: int = 10,
    digits: str | None = None,
    base_digits: tuple[int, ...] | None = None,
    lo: str = "0",
    hi: str = "1",
    den: str = "1",
    max_terms: int | None = None,
    guard: int | None = None,
    guarantee_level: str = GUARANTEE_BUILTIN,
    schema_version: int = 2,
    terms_sha256: str | None = None,
) -> ExpansionCertificate:
    """A certificate with these fields and the digests of them, whatever they are."""
    return ExpansionCertificate(
        algorithm=algorithm,
        base=base,
        digits=digits,
        base_digits=base_digits,
        lo_num=lo,
        hi_num=hi,
        den=den,
        max_terms=max_terms,
        terms=terms,
        terms_sha256=terms_sha256 or _compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256(
            algorithm, base, lo, hi, den, max_terms, guarantee_level, guard
        ),
        ceexp_version=ceexp.__version__,
        engine="stdlib",
        guarantee_level=guarantee_level,
        guard=guard,
        schema_version=schema_version,
    )


def _corpus() -> dict[str, ExpansionCertificate]:
    """Certificates for the three codecs and every layout of the interval section, valid
    ones and ones that `verify_certificate` reports as failing."""
    big_base = 10**30
    big_lo = 5 * big_base + 10**29
    return {
        "luroth/decimal": certify_expansion("luroth", DIGITS),
        "cf/38-digits": certify_expansion("continued_fraction", DIGITS[:38]),
        "engel/base3": certify_expansion("engel", [1, 0, 2, 1, 0, 2, 2, 1, 1, 0, 2, 1, 2, 0, 1, 2], base=3),
        "luroth/base2": certify_expansion("luroth", [1, 1, 0, 1] * 20, base=2),
        "pierce/max_terms+guard": certify_expansion("pierce", DIGITS, max_terms=5, guard=3),
        "greedy/402-digit-terms": certify_expansion("greedy_egyptian", ceexp.copeland_erdos_digits(1500)),
        "cf/701-digit-term": certify_rational_interval(
            "continued_fraction", Fraction(2, 2 * 10**700 + 1), Fraction(1, 10**700)
        ),
        "cf/negative-first-term": _custom("continued_fraction", (-3, 1, 2, 7, 1), lo="-17", hi="-16", den="5"),
        "signed/endpoints": _custom("custom_signed", (0, -1, 1, 119, -120, 120, HUGE, -HUGE), lo="-7", hi="5", den="3"),
        "terms/10^600": _custom("custom", (10**600, 1 - 10**600, 7)),
        "endpoints+digits": _custom(
            "custom", (3, 1, 4), base=3, digits="1415", base_digits=(1, 0, 2), lo="1", hi="2", den="7"
        ),
        "digits/mismatch": _custom("luroth", (2,), digits="12", lo="1", hi="2", den="7"),
        "digits/empty": _custom("luroth", (), digits=""),
        "base_digits/base10": _custom("engel", (2, 3), base_digits=(1, 2, 3), lo="123", hi="124", den="1000"),
        "base_digits/huge-base": _custom(
            "custom",
            (1, 2),
            base=big_base,
            base_digits=(5, 10**29),
            lo=str(big_lo),
            hi=str(big_lo + 1),
            den=str(big_base**2),
        ),
        "user-assumed": _custom(
            "my_map", (5, 6, 7), digits="123", lo="123", hi="124", den="1000", guarantee_level=GUARANTEE_USER_ASSUMED
        ),
        "custom-certifier": _custom("my_map", (5,), lo="1", hi="2", den="3", guarantee_level=GUARANTEE_CUSTOM_CERTIFIER),
        "empty": _custom("luroth", ()),
        "legacy-schema-v1": _custom("luroth", (2, 3), schema_version=1),
        "terms_sha256/mismatch": _custom("engel", (2, 3), terms_sha256="0" * 64),
    }


def _ceexp_fields(cert: ExpansionCertificate) -> tuple[Any, ...]:
    values = [getattr(cert, f) for f in FIELDS]
    values[FIELDS.index("terms")] = tuple(cert.terms)
    return tuple(values)


def _verifier_fields(cert: dict[str, Any]) -> tuple[Any, ...]:
    values = [cert[f] for f in FIELDS]
    values[FIELDS.index("terms")] = tuple(cert["terms"])
    return tuple(values)


def _ceexp_reads(blob: bytes, root: str | None = None) -> tuple[Any, ...] | None:
    """What ceexp reads in `blob`: the certificate and its status, or None for a rejection."""
    try:
        cert = from_ceexp(blob, expected_merkle_root=root)
    except ValueError:
        return None
    return _ceexp_fields(cert), verify_certificate(cert, recompute=False).status


def _verifier_reads(blob: bytes, root: str | None = None) -> tuple[Any, ...] | None:
    try:
        cert = verify_ceexp.decode_ceexp(blob, expected_merkle_root=root).certificate
    except verify_ceexp.VerificationError:
        return None
    return _verifier_fields(cert), verify_ceexp.check_certificate(cert)[1]


def _ceexp_reads_json(text: str) -> tuple[Any, ...] | None:
    try:
        cert = ExpansionCertificate.from_json(text)
    except ValueError:
        return None
    return _ceexp_fields(cert), verify_certificate(cert, recompute=False).status


def _verifier_reads_json(text: str) -> tuple[Any, ...] | None:
    try:
        cert = verify_ceexp.decode_json(text)
    except verify_ceexp.VerificationError:
        return None
    return _verifier_fields(cert), verify_ceexp.check_certificate(cert)[1]


def _parts(blob: bytes) -> tuple[dict[str, Any], bytes, bytes]:
    """(header, interval section, body) of a container."""
    (header_len,) = struct.unpack(">I", blob[8:12])
    interval_len, _ = struct.unpack(">QQ", blob[12 + header_len : 28 + header_len])
    start = 12 + header_len + 80
    return json.loads(blob[12 : 12 + header_len]), blob[start : start + interval_len], blob[start + interval_len :]


def _pack(header: dict[str, Any] | bytes, section: bytes, body: bytes) -> bytes:
    """A container of `header`, `section` and `body`, with both of its digests computed here."""
    header_bytes = header if isinstance(header, bytes) else json.dumps(header, sort_keys=True, separators=(",", ":")).encode()
    envelope = (
        CEEXP_MAGIC
        + struct.pack(">I", len(header_bytes))
        + header_bytes
        + struct.pack(">QQ", len(section), len(body))
        + hashlib.sha256(b"ceexp:interval-section:v3:" + section).digest()
    )
    return envelope + hashlib.sha256(b"ceexp:envelope:v3:" + envelope).digest() + section + body


def _refresh(header: dict[str, Any], section: bytes, body: bytes) -> None:
    """Recompute, where ceexp can read the section and the body, the digests that bind them
    to the header, so that a change behind those digests reaches the checks after them."""
    try:
        _, _, lo, hi, den = _decode_interval_section(memoryview(section), header["base"])
        header["interval_sha256"] = _compute_interval_sha256(
            header["algorithm"], header["base"], lo, hi, den, header["max_terms"], header["guarantee_level"], header["guard"]
        )
    except Exception:  # an unreadable section or header stays as it is
        pass
    try:
        if "checkpoints" in header:
            terms: list[int] = []
            blocks = header["checkpoints"]["blocks"]
            for b in blocks:
                chunk = body[b["offset"] : b["offset"] + b["length"]]
                values = _decode_ceexp_terms(chunk, b["term_count"], header["codec"])
                b["min_term"], b["max_term"] = str(min(values)), str(max(values))
                b["sha256"] = _hash_block_bytes(
                    chunk, start_index=b["start_index"], term_count=b["term_count"], min_term=b["min_term"], max_term=b["max_term"]
                )
                terms += values
            header["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root([b["sha256"] for b in blocks])
        else:
            terms = _decode_ceexp_terms(body, header["term_count"], header["codec"])
        header["terms_sha256"] = _compute_terms_sha256(terms)
    except Exception:  # an unreadable body stays as it is
        pass


# Values to put in a field of a header, a checkpoint or a certificate: valid ones of some
# fields, and others of every JSON type.
ODD_VALUES: tuple[Any, ...] = (
    None, True, False, 0, 1, -1, 2, 3, 10, 2**64, 10**30, 1.5, 2.0, "", "0", "1", "-1", "+1", "01", "-0",
    "x", "0" * 64, "a" * 64, "A" * 64, [], {}, [1], {"k": 1},
)
FIELD_VALUES: dict[str, tuple[Any, ...]] = {
    "algorithm": ("luroth", "engel", "continued_fraction", "cf", "my_map"),
    "codec": CEEXP_CODECS,
    "engine": ("gmpy2", "rust", "x" * 300),
    "ceexp_version": ("4.0.0", "é"),
    "guarantee_level": (GUARANTEE_BUILTIN, GUARANTEE_CUSTOM_CERTIFIER, GUARANTEE_USER_ASSUMED),
    "certificate_schema_version": (1, 2, 3),
    "schema_version": (3, 3.0, "3"),
    "term_count": (0, 1, 45, 45.0),
    "max_terms": (None, 0, 7),
    "guard": (None, 0, 5),
}


def _odd_value(rng: random.Random, field: str) -> Any:
    special = FIELD_VALUES.get(field, ())
    if special and rng.random() < 0.5:
        return rng.choice(special)
    return rng.choice(ODD_VALUES)


def _mutate(rng: random.Random, blob: bytes) -> bytes:
    """`blob` with one random change, sealed again, and usually with the digests behind it
    recomputed (see _refresh)."""
    header, section, body = _parts(blob)
    blocks = header.get("checkpoints", {}).get("blocks", [])
    op = rng.choice(("section", "section", "body", "body", "length", "term_count", "header", "header", "key", "checkpoint"))
    if op == "section" and section:
        edit = rng.choice(("flip", "flip", "replace", "insert", "delete"))
        pos = rng.randrange(len(section) + (edit == "insert"))  # an insertion may append
        if edit == "flip":
            section = section[:pos] + bytes([section[pos] ^ (1 << rng.randrange(8))]) + section[pos + 1 :]
        elif edit == "replace":
            section = section[:pos] + bytes([rng.randrange(256)]) + section[pos + 1 :]
        elif edit == "insert":
            section = section[:pos] + bytes([rng.randrange(256)]) + section[pos:]
        else:
            section = section[:pos] + section[pos + 1 :]
    elif op == "body" and body:
        pos = rng.randrange(len(body))
        body = body[:pos] + bytes([body[pos] ^ (1 << rng.randrange(8))]) + body[pos + 1 :]
    elif op == "length":
        grow = rng.random() < 0.5 or not body
        body = body + bytes([rng.choice((0, rng.randrange(256)))]) if grow else body[:-1]
        if blocks and rng.random() < 0.7:
            blocks[-1]["length"] += 1 if grow else -1
    elif op == "term_count":
        step = rng.choice((-1, 1))
        header["term_count"] += step
        if blocks and rng.random() < 0.7:
            blocks[-1]["term_count"] += step
    elif op == "header":
        field = rng.choice(sorted(header))
        header[field] = _odd_value(rng, field)
    elif op == "key":
        if rng.random() < 0.5:
            del header[rng.choice(sorted(header))]
        else:
            header[rng.choice(("extra", "digits", "lo_num", "terms"))] = rng.choice(ODD_VALUES)
    elif op == "checkpoint" and blocks:
        if rng.random() < 0.3:
            cp = header["checkpoints"]
            field = rng.choice(sorted(cp) + ["extra"])
            cp[field] = _odd_value(rng, field)
        else:
            block = rng.choice(blocks)
            field = rng.choice(sorted(block) + ["extra"])
            block[field] = _odd_value(rng, field)
    if rng.random() < 0.8:
        _refresh(header, section, body)
    return _pack(header, section, body)


def _mutate_json(rng: random.Random, cert: dict[str, Any]) -> str:
    """The JSON of `cert` with one random change, and usually with its digests recomputed."""
    data = json.loads(json.dumps(cert))
    op = rng.choice(("field", "field", "drop", "extra", "term", "term"))
    if op == "field":
        field = rng.choice(sorted(data))
        data[field] = _odd_value(rng, field)
    elif op == "drop":
        del data[rng.choice(sorted(data))]
    elif op == "extra":
        data[rng.choice(("extra", "codec", "checkpoints"))] = rng.choice(ODD_VALUES)
    elif op == "term" and data["terms"]:
        i = rng.randrange(len(data["terms"]))
        data["terms"][i] = rng.choice(
            (str(data["terms"][i]), "0" + str(data["terms"][i]), "-0", "+5", " 5", "5 ", "٥", "５", "5_0", "-", "", 5.0, True, None, [5], 10**700)
        )
    if rng.random() < 0.7:
        try:
            cert_obj = ExpansionCertificate.from_dict(data)
            data["terms_sha256"] = _compute_terms_sha256(cert_obj.terms)
            data["interval_sha256"] = _compute_interval_sha256(
                cert_obj.algorithm, cert_obj.base, cert_obj.lo_num, cert_obj.hi_num, cert_obj.den,
                cert_obj.max_terms, cert_obj.guarantee_level, cert_obj.guard,
            )
        except Exception:  # a certificate that ceexp cannot read stays as it is
            pass
    return json.dumps(data)


class TestVerifyCeexpScript(unittest.TestCase):
    def test_imports_only_the_standard_library(self) -> None:
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        modules: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                self.assertEqual(node.level, 0)
                assert node.module is not None
                modules.add(node.module.split(".")[0])
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                self.assertNotIn(node.func.id, {"__import__", "exec", "eval"})
        self.assertIn("hashlib", modules)
        self.assertLessEqual(modules, set(sys.stdlib_module_names))
        self.assertFalse(modules & {"ceexp", "importlib", "runpy"})

    def _run(self, *args: str) -> subprocess.CompletedProcess[str]:
        # -I ignores PYTHONPATH and the user's site-packages, and the None entry makes any
        # import of ceexp fail, wherever ceexp is installed.
        code = (
            "import runpy, sys\n"
            "sys.modules['ceexp'] = None\n"
            f"sys.argv = [{str(SCRIPT)!r}, *sys.argv[1:]]\n"
            f"runpy.run_path({str(SCRIPT)!r}, run_name='__main__')\n"
        )
        return subprocess.run(
            [sys.executable, "-I", "-c", code, *args], capture_output=True, text=True, timeout=300, check=False
        )

    def test_command_line_without_ceexp(self) -> None:
        cert = certify_expansion("luroth", DIGITS)
        blocked = to_ceexp(cert, block_size=8)
        checkpoints = _parts(blocked)[0]["checkpoints"]
        root = checkpoints["merkle_root_sha256"]
        flipped = bytearray(blocked)
        flipped[-1] ^= 0x10
        with tempfile.TemporaryDirectory() as tmp:
            files = {
                "flat.ceexp": to_ceexp(cert),
                "blocks.ceexp": blocked,
                "cert.json": cert.to_json().encode(),
                "flipped.ceexp": bytes(flipped),
                "legacy.json": _custom("luroth", (2, 3), schema_version=1).to_json().encode(),
            }
            path = {}
            for name, data in files.items():
                path[name] = str(Path(tmp, name))
                Path(path[name]).write_bytes(data)

            run = self._run(path["flat.ceexp"], path["blocks.ceexp"], path["cert.json"])
            self.assertEqual((run.returncode, run.stderr), (0, ""))
            lines = run.stdout.splitlines()
            self.assertEqual(len(lines), 3)
            self.assertTrue(all(line.startswith("OK ") and cert.terms_sha256 in line for line in lines), lines)
            self.assertIn(f"{len(checkpoints['blocks'])} blocks, Merkle root {root}", lines[1])

            run = self._run("--json", path["blocks.ceexp"])
            self.assertEqual((run.returncode, run.stdout), (0, cert.to_json() + "\n"))

            self.assertEqual(self._run("--expected-merkle-root", root, path["blocks.ceexp"]).returncode, 0)
            for args in (
                ("--expected-merkle-root", "0" * 64, path["blocks.ceexp"]),
                ("--expected-merkle-root", root, path["flat.ceexp"]),
                ("--expected-merkle-root", root.upper(), path["blocks.ceexp"]),
                ("--expected-merkle-root", root, path["cert.json"]),
                (path["flipped.ceexp"],),
                (path["legacy.json"],),
                (str(Path(tmp, "missing.ceexp")),),
            ):
                run = self._run(*args)
                self.assertEqual(run.returncode, 1, args)
                self.assertTrue(run.stderr.startswith("FAIL "), (args, run.stderr))
            self.assertIn("LEGACY_SCHEMA_V1", self._run(path["legacy.json"]).stderr)

            run = self._run(path["flat.ceexp"], path["flipped.ceexp"])
            self.assertEqual(run.returncode, 1)
            self.assertEqual(len(run.stdout.splitlines()), 1)
            self.assertEqual(self._run().returncode, 2)

    def test_reads_every_valid_container_and_json_as_ceexp_does(self) -> None:
        accepted = 0
        corpus = _corpus()
        for label, cert in corpus.items():
            text = cert.to_json()
            expected_json = _ceexp_reads_json(text)
            self.assertIsNotNone(expected_json, label)
            self.assertEqual(_verifier_reads_json(text), expected_json, label)
            self.assertEqual(_verifier_reads_json(cert.to_json(indent=2)), expected_json, label)
            self.assertEqual(verify_ceexp.certificate_json(verify_ceexp.decode_json(text)), text, label)
            for block_size in (None, 1, 3, 8, 64):
                blob = to_ceexp(cert, block_size=block_size)
                expected = _ceexp_reads(blob)
                self.assertEqual(_verifier_reads(blob), expected, (label, block_size))
                if expected is not None:
                    accepted += 1
                    decoded = verify_ceexp.decode_ceexp(blob)
                    self.assertEqual(
                        verify_ceexp.check_certificate(decoded.certificate, digests_checked=True),
                        verify_ceexp.check_certificate(decoded.certificate),
                        (label, block_size),
                    )
                    self.assertEqual(verify_ceexp.certificate_json(decoded.certificate), text, (label, block_size))
                    self.assertEqual(decoded.blocks is None, block_size is None)
                    if block_size is not None:
                        root = _parts(blob)[0]["checkpoints"]["merkle_root_sha256"]
                        self.assertEqual(decoded.merkle_root_sha256, root)
                        for trusted in (root, "f" * 64, "F" * 64, "xyz"):
                            self.assertEqual(_verifier_reads(blob, trusted), _ceexp_reads(blob, trusted), (label, trusted))
        # Every certificate but the one whose terms do not match terms_sha256, at five block sizes.
        self.assertEqual(accepted, 5 * (len(corpus) - 1))

    def test_rejects_every_single_bit_flip(self) -> None:
        corpus = _corpus()
        for label in ("luroth/decimal", "cf/38-digits", "engel/base3", "signed/endpoints", "endpoints+digits", "empty"):
            for block_size in (None, 4):
                blob = to_ceexp(corpus[label], block_size=block_size)
                for i in range(len(blob) * 8):
                    flipped = bytearray(blob)
                    flipped[i >> 3] ^= 0x80 >> (i & 7)
                    with self.assertRaises(verify_ceexp.VerificationError, msg=(label, block_size, i)):
                        verify_ceexp.decode_ceexp(bytes(flipped))

    def test_agrees_with_ceexp_on_resealed_mutations(self) -> None:
        # Each mutation is sealed again (both digests of the envelope) and usually has the
        # digests behind it recomputed, so that it reaches the checks of the header, the
        # interval section, the body and the checkpoints; some of them are valid containers.
        rng = random.Random(20261220)
        corpus = _corpus()
        blobs = [
            to_ceexp(corpus[label], block_size=block_size)
            for label in ("luroth/decimal", "cf/38-digits", "engel/base3", "luroth/base2", "signed/endpoints", "endpoints+digits", "empty", "digits/empty")
            for block_size in (None, 3)
        ]
        outcomes = {"accepted": 0, "rejected": 0}
        for i in range(3000):
            blob = _mutate(rng, rng.choice(blobs))
            expected = _ceexp_reads(blob)
            self.assertEqual(_verifier_reads(blob), expected, i)
            outcomes["rejected" if expected is None else "accepted"] += 1
        self.assertGreater(outcomes["accepted"], 300, outcomes)
        self.assertGreater(outcomes["rejected"], 1000, outcomes)

    def test_agrees_with_ceexp_on_json_mutations(self) -> None:
        rng = random.Random(4_0_0)
        certs = [cert.to_dict() for cert in _corpus().values()]
        outcomes = {"accepted": 0, "rejected": 0}
        for i in range(3000):
            text = _mutate_json(rng, rng.choice(certs))
            expected = _ceexp_reads_json(text)
            self.assertEqual(_verifier_reads_json(text), expected, (i, text[:200]))
            outcomes["rejected" if expected is None else "accepted"] += 1
        self.assertGreater(outcomes["accepted"], 1000, outcomes)
        self.assertGreater(outcomes["rejected"], 300, outcomes)

    def test_agrees_with_ceexp_on_crafted_containers(self) -> None:
        cert = certify_expansion("luroth", DIGITS)
        blob = to_ceexp(cert, block_size=8)
        header, section, body = _parts(blob)
        compact = json.dumps(header, sort_keys=True, separators=(",", ":")).encode()

        def resealed_block(field: str, value: Any) -> bytes:
            h = json.loads(compact)
            block = h["checkpoints"]["blocks"][0]
            block[field] = value
            # The block digest as a writer would compute it for these fields, whatever they hold.
            meta = f"{block['start_index']}:{block['term_count']}:{block['min_term']}:{block['max_term']}:"
            data = body[block["offset"] : block["offset"] + block["length"]]
            block["sha256"] = hashlib.sha256(b"ceexp:block:v3:" + meta.encode() + data).hexdigest()
            h["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root([b["sha256"] for b in h["checkpoints"]["blocks"]])
            return _pack(h, section, body)

        def resealed_checkpoints(change: Callable[[dict[str, Any]], None], *, merkle: bool = True) -> bytes:
            h = json.loads(compact)
            change(h["checkpoints"])
            if merkle:
                h["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root([b["sha256"] for b in h["checkpoints"]["blocks"]])
            return _pack(h, section, body)

        def set_block_digest(cp: dict[str, Any]) -> None:
            cp["blocks"][1]["sha256"] = cp["blocks"][0]["sha256"]

        def set_root(cp: dict[str, Any]) -> None:
            cp["merkle_root_sha256"] = _compute_merkle_root([b["sha256"] for b in cp["blocks"][:-1]])

        def set_block_size(cp: dict[str, Any]) -> None:
            cp["block_size"] = 9

        def lengths(interval_len: int, body_len: int) -> bytes:
            envelope = (
                CEEXP_MAGIC
                + struct.pack(">I", len(compact))
                + compact
                + struct.pack(">QQ", interval_len, body_len)
                + hashlib.sha256(b"ceexp:interval-section:v3:" + section).digest()
            )
            return envelope + hashlib.sha256(b"ceexp:envelope:v3:" + envelope).digest() + section + body

        # Three equal blocks: the second may point at the bytes of the first, which decode
        # to the same terms and leave both digests as they were.
        equal = to_ceexp(_custom("luroth", (2,) * 24), block_size=8)
        equal_header, equal_section, equal_body = _parts(equal)
        equal_header["checkpoints"]["blocks"][1]["offset"] = 0

        min_term = header["checkpoints"]["blocks"][0]["min_term"]
        cases: dict[str, tuple[bytes, bool]] = {
            "as written": (blob, True),
            "whitespace in the header": (_pack(json.dumps(header, indent=1).encode() + b"\n", section, body), True),
            "keys out of order": (_pack(json.dumps(dict(reversed(list(header.items())))).encode(), section, body), True),
            "duplicate header key": (_pack(compact.replace(b'"engine":', b'"engine":"x","engine":', 1), section, body), False),
            "duplicate checkpoint key": (_pack(compact.replace(b'"block_size":', b'"block_size":8,"block_size":', 1), section, body), False),
            "duplicate block key": (_pack(compact.replace(b'"length":', b'"length":0,"length":', 1), section, body), False),
            "NaN": (_pack(compact.replace(b'"guard":null', b'"guard":NaN', 1), section, body), False),
            "Infinity": (_pack(compact.replace(b'"guard":null', b'"guard":-Infinity', 1), section, body), False),
            "5,000-digit int": (_pack(compact.replace(b'"guard":null', b'"guard":' + b"7" * 5000, 1), section, body), False),
            "float term_count": (_pack(compact.replace(b'"term_count":45', b'"term_count":45.0', 1), section, body), False),
            "nested past the recursion limit": (_pack(b"[" * 200_000 + b"]" * 200_000, section, body), False),
            "header array": (_pack(b"[]", section, body), False),
            "invalid UTF-8": (_pack(compact[:-1] + b"\xff}", section, body), False),
            "byte order mark": (_pack(b"\xef\xbb\xbf" + compact, section, body), False),
            "min_term as written": (resealed_block("min_term", min_term), True),
            "block digest of another block": (resealed_checkpoints(set_block_digest), False),
            "Merkle root of other blocks": (resealed_checkpoints(set_root, merkle=False), False),
            "block_size 9 for blocks of 8": (resealed_checkpoints(set_block_size), False),
            "start_index off by one": (resealed_block("start_index", 1), False),
            "body longer than the blocks": (_pack(header, section, body + b"\x00"), False),
            "body length short by one": (lengths(len(section), len(body) - 1), False),
            "interval length long by one": (lengths(len(section) + 1, len(body) - 1), False),
            "declared lengths as written": (lengths(len(section), len(body)), True),
            "equal blocks as written": (equal, True),
            "block offset at an equal earlier block": (_pack(equal_header, equal_section, equal_body), False),
        }
        for odd in ("+" + min_term, "0" + min_term, " " + min_term, min_term + "\n", "\u0660" + min_term, int(min_term), str(int(min_term) - 1)):
            cases[f"min_term {odd!r}"] = (resealed_block("min_term", odd), False)
        for label, (data, valid) in cases.items():
            expected = _ceexp_reads(data)
            self.assertEqual(expected is not None, valid, label)
            self.assertEqual(_verifier_reads(data), expected, label)

    def test_agrees_with_ceexp_on_crafted_json(self) -> None:
        reference = certify_expansion("continued_fraction", DIGITS[:38]).to_dict()
        drop = object()

        def certificate(**changes: Any) -> dict[str, Any]:
            data = dict(reference)
            for key, value in changes.items():
                if value is drop:
                    del data[key]
                else:
                    data[key] = value
            return data

        def resealed(data: dict[str, Any]) -> dict[str, Any]:
            cert = ExpansionCertificate.from_dict(data)
            return dict(
                data,
                terms_sha256=_compute_terms_sha256(cert.terms),
                interval_sha256=_compute_interval_sha256(
                    cert.algorithm, cert.base, cert.lo_num, cert.hi_num, cert.den,
                    cert.max_terms, cert.guarantee_level, cert.guard,
                ),
            )

        text = json.dumps(reference)
        big = "7" * 5000  # past the 4,300 digits that int() converts by default
        default = sys.get_int_max_str_digits()
        try:
            sys.set_int_max_str_digits(0)
            big_terms_sha256 = _compute_terms_sha256([int(big)] + reference["terms"][1:])
        finally:
            sys.set_int_max_str_digits(default)
        big_terms = json.dumps(dict(reference, terms_sha256=big_terms_sha256))
        big_terms = big_terms.replace('"terms": [' + str(reference["terms"][0]), '"terms": [' + big, 1)
        cases: dict[str, tuple[str, str | None]] = {
            "as written": (text, "OK"),
            "indented": (json.dumps(reference, indent=4), "OK"),
            "alias cf, guarantee_level derived": (json.dumps(resealed(certificate(algorithm="cf", guarantee_level=drop))), "OK"),
            "alias greedy, guarantee_level derived": (json.dumps(resealed(certificate(algorithm="greedy", guarantee_level=drop))), "OK"),
            "custom algorithm, guarantee_level derived": (json.dumps(resealed(certificate(algorithm="my_map", guarantee_level=drop))), "OK"),
            "no schema_version": (json.dumps(certificate(schema_version=drop)), "LEGACY_SCHEMA_V1"),
            "unknown fields": (json.dumps(certificate(codec="varlen_zigzag", checkpoints={})), "OK"),
            "terms with leading zeros and -0": (json.dumps(certificate(terms=["-00", *map(str, reference["terms"][1:])])), "OK"),
            "duplicate key, the last one read": (text.replace('"engine": ', '"engine": "x", "engine": ', 1), "OK"),
            "5,000-digit term": (big_terms, "OK"),
            "NaN": (text.replace('"guard": null', '"guard": NaN', 1), None),
            "float base": (text.replace('"base": 10', '"base": 10.0', 1), None),
            "base 1e400": (text.replace('"base": 10', '"base": 1e400', 1), None),
            "bool in base_digits": (json.dumps(certificate(base_digits=[True])), None),
            "byte order mark": ("\ufeff" + text, None),
            "array": ("[" + text + "]", None),
            "empty object": ("{}", None),
        }
        for label, (data, status) in cases.items():
            expected = _ceexp_reads_json(data)
            self.assertEqual(None if expected is None else expected[1], status, label)
            self.assertEqual(_verifier_reads_json(data), expected, label)

    def test_reads_the_certificates_of_ceexp_4_0_0(self) -> None:
        golden = json.loads(GOLDEN_V4_0_0.read_text(encoding="utf-8"))
        self.assertEqual(golden["ceexp_version"], "4.0.0")
        self.assertGreaterEqual(len(golden["certificates"]), 6)
        for label, text in golden["certificates"].items():
            cert = verify_ceexp.decode_json(text)
            self.assertEqual(verify_ceexp.check_certificate(cert)[:2], (True, "OK"), label)
            self.assertEqual(verify_ceexp.certificate_json(cert), text, label)
            reference = ExpansionCertificate.from_json(text)
            self.assertEqual(_verifier_fields(cert), _ceexp_fields(reference), label)
            self.assertEqual(reference.to_json(), text, label)
            blob = to_ceexp(reference)
            self.assertEqual(verify_ceexp.certificate_json(verify_ceexp.decode_ceexp(blob).certificate), text, label)

    def test_integer_conversions_and_digests_of_any_size(self) -> None:
        values = [0, 1, -1, 9, 10, 10**599, 10**600, -(10**600) - 7, 2**2000 - 1, 2**2000, 10**5000 + 12345, -(3**9000)]
        default = sys.get_int_max_str_digits()
        try:
            sys.set_int_max_str_digits(0)
            decimal = {v: str(v) for v in values}
            terms_digest = _compute_terms_sha256(values)
            interval_digests = {
                args: _compute_interval_sha256(*args)
                for args in (
                    ("luroth", 10, "1", "2", "10", None, GUARANTEE_BUILTIN, None),
                    ("lüroth \"", 2**64, "0", "1", "1", 0, GUARANTEE_USER_ASSUMED, 7),
                    ("x", 10**700, "3", "4", "5", 10**650, GUARANTEE_CUSTOM_CERTIFIER, 2**2500),
                )
            }
        finally:
            sys.set_int_max_str_digits(default)
        # The smallest limit Python allows, and the limit of this interpreter.
        for limit in (640, default):
            sys.set_int_max_str_digits(limit)
            try:
                for v in values:
                    self.assertEqual(verify_ceexp._dec(v), decimal[v])
                    self.assertEqual(verify_ceexp._int(decimal[v]), v)
                self.assertEqual(verify_ceexp.terms_sha256(values), terms_digest)
                for args, digest in interval_digests.items():
                    self.assertEqual(verify_ceexp.interval_sha256(*args), digest)
            finally:
                sys.set_int_max_str_digits(default)
        for n in range(10):
            digests = [hashlib.sha256(bytes([i])).hexdigest() for i in range(n)]
            self.assertEqual(verify_ceexp.merkle_root(digests), _compute_merkle_root(digests))
        self.assertEqual(
            verify_ceexp.block_sha256(b"\x01\x02", 8, 3, "-5", "7"),
            _hash_block_bytes(b"\x01\x02", start_index=8, term_count=3, min_term="-5", max_term="7"),
        )

    def test_decoders_on_inputs_that_break_one_rule(self) -> None:
        def uleb(n: int) -> bytes:
            out = bytearray()
            while True:
                out.append((n & 0x7F) | (0x80 if n >> 7 else 0))
                n >>= 7
                if not n:
                    return bytes(out)

        def run10(digits: str) -> bytes:
            full, rest = divmod(len(digits), 19)
            out = b"".join(struct.pack(">Q", int(digits[i : i + 19])) for i in range(0, 19 * full, 19))
            if rest:
                out += int(digits[19 * full :]).to_bytes(((10**rest - 1).bit_length() + 7) // 8, "big")
            return out

        def endpoint(value: str) -> bytes:
            magnitude = value.lstrip("-")
            return bytes([value != magnitude]) + uleb(len(magnitude)) + run10(magnitude)

        endpoints = endpoint("1") + endpoint("2") + endpoint("3")
        sections: dict[str, tuple[bytes, int, bool]] = {
            "digits": (b"\x01" + uleb(21) + run10("2" * 21), 10, True),
            "digits, a full group at 10**19": (b"\x01" + uleb(19) + struct.pack(">Q", 10**19), 10, False),
            "digits, a full group at 2**64 - 1": (b"\x01" + uleb(19) + b"\xff" * 8, 10, False),
            "digits, the last group at 10**2": (b"\x01" + uleb(2) + bytes([100]), 10, False),
            "digits, none": (b"\x01\x00", 10, True),
            "digits, a count in two bytes": (b"\x01\x82\x00" + bytes([99]), 10, False),
            "digits, a zero count in two bytes": (b"\x01\x80\x00", 10, False),
            "digits, a count of 2**64": (b"\x01" + b"\x80" * 9 + b"\x02", 10, False),
            "digits, a count in eleven bytes": (b"\x01" + b"\x80" * 10 + b"\x01", 10, False),
            "digits, a trailing byte": (b"\x01" + uleb(2) + bytes([99, 0]), 10, False),
            "digits, truncated": (b"\x01" + uleb(21) + run10("2" * 21)[:-1], 10, False),
            "digits in base 3": (b"\x01" + uleb(1) + bytes([1]), 3, False),
            "base 3 digits": (b"\x02" + uleb(41) + (3**40 - 1).to_bytes(8, "big") + bytes([2]), 3, True),
            "base 3 digits, a full group at 3**40": (b"\x02" + uleb(40) + (3**40).to_bytes(8, "big"), 3, False),
            "base 3 digits, the last group at 3": (b"\x02" + uleb(1) + bytes([3]), 3, False),
            "base 2 digits": (b"\x02" + uleb(65) + b"\xff" * 8 + b"\x01", 2, True),
            "endpoints": (b"\x04" + endpoints, 10, True),
            "endpoints, negative": (b"\x04" + endpoint("-1") + endpoint("2") + endpoint("3"), 10, True),
            "endpoints, -0": (b"\x04" + bytes([1]) + uleb(1) + bytes([0]) + endpoint("2") + endpoint("3"), 10, False),
            "endpoints, a leading zero": (b"\x04" + bytes([0]) + uleb(2) + bytes([5]) + endpoint("2") + endpoint("3"), 10, False),
            "endpoints, an empty one": (b"\x04" + bytes([0]) + uleb(0) + endpoint("2") + endpoint("3"), 10, False),
            "endpoints, sign byte 2": (b"\x04" + bytes([2]) + uleb(1) + bytes([1]) + endpoint("2") + endpoint("3"), 10, False),
            "endpoints, a trailing byte": (b"\x04" + endpoints + b"\x00", 10, False),
            "endpoints, two of three": (b"\x04" + endpoint("1") + endpoint("2"), 10, False),
            "endpoints and digits in base 3": (b"\x05" + uleb(1) + bytes([7]) + endpoints, 3, True),
            "endpoints and base 3 digits": (b"\x06" + uleb(1) + bytes([2]) + endpoints, 3, True),
            "flags 0x00": (b"\x00", 10, False),
            "flags 0x03": (b"\x03" + uleb(0) + uleb(0), 10, False),
            "flags 0x0c": (b"\x0c" + endpoints, 10, False),
            "empty": (b"", 10, False),
        }
        for label, (section, base, valid) in sections.items():
            try:
                expected = _decode_interval_section(memoryview(section), base)
            except ValueError:
                expected = None
            self.assertEqual(expected is not None, valid, label)
            try:
                got = verify_ceexp.decode_interval_section(section, base)
            except verify_ceexp.VerificationError:
                got = None
            self.assertEqual(got, expected, label)

        bodies: dict[str, tuple[str, bytes, int, bool]] = {
            "varlen 2 bytes": ("varlen_zigzag", bytes([241, 0xF5, 0x01]), 1, True),
            "varlen 2 bytes, the top one zero": ("varlen_zigzag", bytes([241, 0xF5, 0x00]), 1, False),
            "varlen 239 in 1 byte": ("varlen_zigzag", bytes([240, 239]), 1, False),
            "varlen 240 in 1 byte": ("varlen_zigzag", bytes([240, 240]), 1, True),
            "varlen 15 bytes": ("varlen_zigzag", bytes([254]) + bytes(range(1, 16)), 1, True),
            "varlen 16 bytes": ("varlen_zigzag", bytes([255, 16]) + bytes(range(1, 17)), 1, True),
            "varlen 15 bytes after tag 255": ("varlen_zigzag", bytes([255, 15]) + bytes(range(1, 16)), 1, False),
            "varlen a length in two bytes": ("varlen_zigzag", bytes([255, 0x90, 0x00]) + bytes(range(1, 17)), 1, False),
            "varlen 16 bytes, the top one zero": ("varlen_zigzag", bytes([255, 16]) + bytes(range(1, 16)) + b"\x00", 1, False),
            "varlen a length of 2**64": ("varlen_zigzag", bytes([255]) + b"\x80" * 9 + b"\x02", 1, False),
            "varlen a trailing byte": ("varlen_zigzag", bytes([5, 6]), 1, False),
            "varlen two terms": ("varlen_zigzag", bytes([5, 6]), 2, True),
            "gamma 1": ("elias_gamma_luroth", bytes([0b10000000]), 1, True),
            "gamma a padding bit set": ("elias_gamma_luroth", bytes([0b10000001]), 1, False),
            "gamma a trailing byte": ("elias_gamma_luroth", bytes([0b10000000, 0]), 1, False),
            "gamma truncated": ("elias_gamma_cf", bytes([0b00000001]), 1, False),
            "gamma no term, a byte": ("elias_gamma_cf", bytes([0]), 0, False),
            "gamma no term": ("elias_gamma_cf", b"", 0, True),
        }
        for label, (codec, data, count, valid) in bodies.items():
            try:
                expected_terms = _decode_ceexp_terms(data, count, codec)
            except ValueError:
                expected_terms = None
            self.assertEqual(expected_terms is not None, valid, label)
            try:
                got_terms = verify_ceexp.decode_terms(data, count, codec)
            except verify_ceexp.VerificationError:
                got_terms = None
            self.assertEqual(got_terms, expected_terms, label)

    def test_decoders_reject_like_the_ones_of_ceexp(self) -> None:
        # The codecs and the interval section on their own, over every input of up to two
        # bytes and random longer ones, with the counts around what they hold.
        rng = random.Random(3)
        inputs = [b""] + [bytes([a]) for a in range(256)] + [bytes([a, b]) for a in range(256) for b in range(0, 256, 7)]
        inputs += [bytes(rng.randrange(256) for _ in range(rng.randrange(3, 40))) for _ in range(600)]

        def same(reference: Callable[[], Any], candidate: Callable[[], Any]) -> None:
            try:
                expected = reference()
            except ValueError:
                expected = None
            try:
                got = candidate()
            except verify_ceexp.VerificationError:
                got = None
            self.assertEqual(got, expected)

        for data in inputs:
            for codec in CEEXP_CODECS:
                for count in sorted({0, 1, 2, len(data), 2 * len(data), 8 * len(data)}):
                    same(lambda: _decode_ceexp_terms(data, count, codec), lambda: verify_ceexp.decode_terms(data, count, codec))
            for base in (2, 3, 10, 2**64, 2**64 + 1):
                same(
                    lambda: _decode_interval_section(memoryview(data), base),
                    lambda: verify_ceexp.decode_interval_section(data, base),
                )


if __name__ == "__main__":
    unittest.main()
