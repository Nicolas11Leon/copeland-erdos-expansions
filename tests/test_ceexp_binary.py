"""Tests for the `.ceexp` binary entropic container (ADR-0014, schema_version = 3)."""

from __future__ import annotations

import json
import struct
import unittest

import ceexp
from ceexp.certificate import (
    BINARY_SCHEMA_VERSION,
    CEEXP_MAGIC,
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    _decode_ceexp_terms,
    _encode_ceexp_terms,
    certify_expansion,
    from_ceexp,
    to_ceexp,
    verify_certificate,
)


class TestCeexpBinaryContainer(unittest.TestCase):
    def test_roundtrip_all_builtin_algorithms(self) -> None:
        digits = ceexp.copeland_erdos_digits(800)
        for algo, expected_codec in [
            ("luroth", "elias_gamma_luroth"),
            ("continued_fraction", "elias_gamma_cf"),
            ("engel", "varlen_zigzag"),
            ("pierce", "varlen_zigzag"),
            ("greedy_egyptian", "varlen_zigzag"),
        ]:
            cert = certify_expansion(algo, digits)
            blob = to_ceexp(cert)
            self.assertTrue(blob.startswith(CEEXP_MAGIC))
            # Inspect header codec & schema version.
            (hlen,) = struct.unpack(">I", blob[8:12])
            header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
            self.assertEqual(header["schema_version"], BINARY_SCHEMA_VERSION)
            self.assertEqual(header["codec"], expected_codec)
            self.assertEqual(header["terms_sha256"], cert.terms_sha256)

            restored = from_ceexp(blob)
            self.assertEqual(restored, cert)
            self.assertEqual(cert.to_ceexp(), blob)
            self.assertEqual(ExpansionCertificate.from_ceexp(blob), cert)
            self.assertTrue(verify_certificate(restored).ok)

    def test_compression_targets_luroth_and_cf(self) -> None:
        # 5,000 digits of Copeland-Erdos gives 5,823 Luroth terms and 4,857 CF terms.
        digits = ceexp.copeland_erdos_digits(5000)

        for algo, max_bpt, min_compact_body, min_indent_body in [
            ("luroth", 3.10, 5.5, 13.5),
            ("continued_fraction", 3.65, 4.8, 11.5),
        ]:
            cert = certify_expansion(algo, digits)
            blob = to_ceexp(cert)
            (hlen,) = struct.unpack(">I", blob[8:12])
            header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
            self.assertEqual(header["interval_encoding"], "canonical_decimal_digits")
            self.assertNotIn("lo_num", header)
            (blen,) = struct.unpack(">Q", blob[12 + hlen : 20 + hlen])
            bits_per_term = (blen * 8) / len(cert.terms)

            # Unambiguous JSON references: compact list (`separators=(",", ":")`) & 2-space indented list.
            compact_terms = json.dumps(list(cert.terms), separators=(",", ":")).encode("utf-8")
            indented_terms = json.dumps(list(cert.terms), indent=2).encode("utf-8")
            compact_full = json.dumps(cert.to_dict(), sort_keys=True, separators=(",", ":")).encode("utf-8")
            indented_full = json.dumps(cert.to_dict(), sort_keys=True, indent=2).encode("utf-8")

            self.assertLessEqual(
                bits_per_term,
                max_bpt,
                f"{algo}: expected <= {max_bpt} bits/term, got {bits_per_term:.3f}",
            )
            self.assertGreaterEqual(len(compact_terms) / blen, min_compact_body)
            self.assertGreaterEqual(len(indented_terms) / blen, min_indent_body)
            # Full-container compression with canonical decimal header (>= 4.0x compact, >= 7.0x indented).
            self.assertGreaterEqual(len(compact_full) / len(blob), 4.0)
            self.assertGreaterEqual(len(indented_full) / len(blob), 7.0)
            self.assertEqual(from_ceexp(blob), cert)

            # Backwards compatibility: explicit lo_num/hi_num/den v3 header without interval_encoding decodes identically.
            explicit_hdr = dict(header)
            explicit_hdr.pop("interval_encoding")
            explicit_hdr["lo_num"] = cert.lo_num
            explicit_hdr["hi_num"] = cert.hi_num
            explicit_hdr["den"] = cert.den
            ehb = json.dumps(explicit_hdr, sort_keys=True, separators=(",", ":")).encode("utf-8")
            explicit_blob = CEEXP_MAGIC + struct.pack(">I", len(ehb)) + ehb + blob[12 + hlen :]
            self.assertEqual(from_ceexp(explicit_blob), cert)

    def test_arbitrary_precision_negative_and_empty_terms(self) -> None:
        huge = (1 << 300) + 123456789
        for terms, algo in [
            ((), "luroth"),
            ((), "continued_fraction"),
            ((-3, 1, 2, 1, 1, 4, huge), "continued_fraction"),
            ((0, -1, 1, 119, -120, 120, huge, -huge), "custom_signed"),
        ]:
            cert = ExpansionCertificate(
                algorithm=algo,
                base=10,
                digits=None,
                base_digits=None,
                lo_num="0",
                hi_num="1",
                den="1",
                max_terms=None,
                terms=terms,
                terms_sha256=_compute_terms_sha256(terms),
                interval_sha256=_compute_interval_sha256(algo, 10, "0", "1", "1", None),
                ceexp_version=ceexp.__version__,
                engine="stdlib",
            )
            blob = to_ceexp(cert)
            self.assertEqual(from_ceexp(blob), cert)

    def test_corruption_and_validation_errors(self) -> None:
        cert = certify_expansion("luroth", ceexp.copeland_erdos_digits(200))
        blob = bytearray(to_ceexp(cert))

        # Corrupt magic.
        bad_magic = bytearray(blob)
        bad_magic[0] ^= 0xFF
        with self.assertRaises(ValueError):
            from_ceexp(bad_magic)

        # Flip a bit in the entropic body.
        bad_body = bytearray(blob)
        bad_body[-1] ^= 0x01
        with self.assertRaises(ValueError):
            from_ceexp(bad_body)

        # Truncate payload.
        with self.assertRaises(ValueError):
            from_ceexp(blob[:-1])

        # Trailing garbage byte appended after valid container (kills P5: accepting trailing bytes).
        with self.assertRaisesRegex(ValueError, "body length mismatch"):
            from_ceexp(bytes(blob) + b"\x00")
        with self.assertRaisesRegex(ValueError, "body length mismatch"):
            from_ceexp(bytes(blob) + b"\xff")

        # Exact byte-level parity with Rust codec vector: [2] -> 0b1000_0000.
        self.assertEqual(_encode_ceexp_terms([2], "elias_gamma_luroth"), b"\x80")

    def test_cross_language_golden_vectors_and_canonical_varlen(self) -> None:
        # Shared bit-exact golden vectors verified identically in
        # rust/ceexp_core/src/codec.rs::tests::golden_parity_with_python_all_three_codecs_and_canonical_rejection.
        v_luroth = [2, 3, 2, 5, 17, 1024]
        exp_luroth = bytes.fromhex("a902000ffc")
        self.assertEqual(_encode_ceexp_terms(v_luroth, "elias_gamma_luroth"), exp_luroth)
        self.assertEqual(_decode_ceexp_terms(exp_luroth, len(v_luroth), "elias_gamma_luroth"), v_luroth)

        v_cf = [-3, 1, 2, 1, 1, 4, 257]
        exp_cf = bytes.fromhex("3564008080")
        self.assertEqual(_encode_ceexp_terms(v_cf, "elias_gamma_cf"), exp_cf)
        self.assertEqual(_decode_ceexp_terms(exp_cf, len(v_cf), "elias_gamma_cf"), v_cf)

        # Kills P2 (15-byte boundary tag 254 vs LEB128 tag 255) across 14-, 15-, and 16-byte payloads.
        v_varlen = [0, -1, 1, 119, -120, 120, 1 << 103, 1 << 111, 1 << 119, -(1 << 119)]
        exp_varlen = bytes.fromhex(
            "000102eeeff0f0"
            "fd0000000000000000000000000001"
            "fe000000000000000000000000000001"
            "ff1000000000000000000000000000000001"
            "feffffffffffffffffffffffffffffff"
        )
        self.assertEqual(_encode_ceexp_terms(v_varlen, "varlen_zigzag"), exp_varlen)
        self.assertEqual(_decode_ceexp_terms(exp_varlen, len(v_varlen), "varlen_zigzag"), v_varlen)

        # Reject non-canonical varlen_zigzag representations of [5] (canonical is 0x0a).
        self.assertEqual(_decode_ceexp_terms(b"\x0a", 1, "varlen_zigzag"), [5])
        for bad_hex in ("f00a", "ff010a", "ff81000a", "f10a00"):
            with self.assertRaises(ValueError):
                _decode_ceexp_terms(bytes.fromhex(bad_hex), 1, "varlen_zigzag")
        with self.assertRaises(ValueError):
            _decode_ceexp_terms(b"\xff\x10" + b"\x01" * 15 + b"\x00", 1, "varlen_zigzag")

        # Reject trailing unconsumed bytes inside decoded term payloads for all three codecs.
        with self.assertRaises(ValueError):
            _decode_ceexp_terms(exp_luroth + b"\x00", len(v_luroth), "elias_gamma_luroth")
        with self.assertRaises(ValueError):
            _decode_ceexp_terms(exp_cf + b"\x00", len(v_cf), "elias_gamma_cf")
        with self.assertRaises(ValueError):
            _decode_ceexp_terms(exp_varlen + b"\x00", len(v_varlen), "varlen_zigzag")

    def test_mutation_killer_terms_sha256_and_fuzz_and_boundaries(self) -> None:
        import random

        cert = certify_expansion("luroth", ceexp.copeland_erdos_digits(200))
        blob = to_ceexp(cert)
        (hlen,) = struct.unpack(">I", blob[8:12])
        header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
        body_part = blob[12 + hlen :]

        # 1. Kills disabling `terms_sha256` check: valid body & padding, altered header digest.
        bad_header = dict(header)
        orig_sha = bad_header["terms_sha256"]
        bad_header["terms_sha256"] = ("0" if orig_sha[0] != "0" else "1") + orig_sha[1:]
        bad_hbytes = json.dumps(bad_header, sort_keys=True, separators=(",", ":")).encode("utf-8")
        tampered_sha_blob = CEEXP_MAGIC + struct.pack(">I", len(bad_hbytes)) + bad_hbytes + body_part
        with self.assertRaisesRegex(ValueError, "terms_sha256 mismatch"):
            from_ceexp(tampered_sha_blob)

        # 1b. Kills omitting `interval_sha256` integrity check in header.
        bad_iv_header = dict(header)
        orig_iv = bad_iv_header["interval_sha256"]
        bad_iv_header["interval_sha256"] = ("0" if orig_iv[0] != "0" else "1") + orig_iv[1:]
        bad_iv_hbytes = json.dumps(bad_iv_header, sort_keys=True, separators=(",", ":")).encode("utf-8")
        with self.assertRaisesRegex(ValueError, "interval_sha256 mismatch"):
            from_ceexp(CEEXP_MAGIC + struct.pack(">I", len(bad_iv_hbytes)) + bad_iv_hbytes + body_part)

        # 1c. Kills allowing `bool` as `term_count` in header JSON.
        bool_tc_header = dict(header)
        bool_tc_header["term_count"] = True
        bool_tc_hbytes = json.dumps(bool_tc_header, sort_keys=True, separators=(",", ":")).encode("utf-8")
        with self.assertRaisesRegex(ValueError, "invalid .ceexp v3 term_count"):
            from_ceexp(CEEXP_MAGIC + struct.pack(">I", len(bool_tc_hbytes)) + bool_tc_hbytes + body_part)

        # 1d. Kills accepting float/bool/str/missing as `schema_version` in header JSON.
        for bad_sv in (3.0, True, "3", None):
            bad_sv_header = dict(header)
            if bad_sv is None:
                bad_sv_header.pop("schema_version", None)
            else:
                bad_sv_header["schema_version"] = bad_sv
            bad_sv_hbytes = json.dumps(bad_sv_header, sort_keys=True, separators=(",", ":")).encode("utf-8")
            with self.assertRaisesRegex(ValueError, "unsupported .ceexp binary schema_version"):
                from_ceexp(CEEXP_MAGIC + struct.pack(">I", len(bad_sv_hbytes)) + bad_sv_hbytes + body_part)

        # 2. Extreme integer boundaries including > 4300 digits (sys.get_int_max_str_digits).
        giant = (10**4500) + 7
        boundary_terms = (0, -1, 1, (1 << 63) - 1, -(1 << 63), 1 << 64, giant, -giant)
        bcert = ExpansionCertificate(
            algorithm="custom_boundary",
            base=10,
            digits=None,
            base_digits=None,
            lo_num="0",
            hi_num="1",
            den="1",
            max_terms=None,
            terms=boundary_terms,
            terms_sha256=_compute_terms_sha256(boundary_terms),
            interval_sha256=_compute_interval_sha256("custom_boundary", 10, "0", "1", "1", None),
            ceexp_version=ceexp.__version__,
            engine="stdlib",
        )
        self.assertEqual(from_ceexp(to_ceexp(bcert)), bcert)

        # 3. Deterministic fuzz: random truncated/mutated envelope or body bytes must raise ValueError cleanly.
        rng = random.Random(20261219)
        body_start = 12 + hlen
        for _ in range(50):
            raw = bytearray(blob)
            if rng.random() < 0.5:
                cut = rng.randint(0, len(raw) - 1)
                raw = raw[:cut]
            else:
                idx = rng.choice(list(range(0, 12)) + list(range(body_start, len(raw))))
                raw[idx] ^= rng.randint(1, 255)
            with self.assertRaises(ValueError):
                from_ceexp(raw)


if __name__ == "__main__":
    unittest.main()
