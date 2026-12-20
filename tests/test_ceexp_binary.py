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

    def test_checkpointed_merkle_blocks_and_random_access(self) -> None:
        import time

        digits = ceexp.copeland_erdos_digits(5000)
        for algo in ("luroth", "continued_fraction", "engel"):
            cert = certify_expansion(algo, digits)
            blob = to_ceexp(cert, block_size=500)
            self.assertEqual(from_ceexp(blob), cert)

            (hlen,) = struct.unpack(">I", blob[8:12])
            header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
            cp = header["checkpoints"]
            self.assertEqual(cp["block_size"], 500)
            self.assertEqual(len(cp["merkle_root_sha256"]), 64)
            n_blocks = len(cp["blocks"])
            self.assertGreaterEqual(n_blocks, 1)

            # Verify random block and check timing (< 50 ms even in pure stdlib).
            target_idx = n_blocks // 2
            t0 = time.perf_counter()
            res = ceexp.verify_ceexp_block(blob, target_idx)
            elapsed_ms = (time.perf_counter() - t0) * 1e3
            self.assertTrue(res.ok)
            self.assertEqual(res.block_index, target_idx)
            self.assertEqual(
                res.terms,
                cert.terms[res.start_index : res.start_index + res.term_count],
            )
            self.assertLess(elapsed_ms, 50.0)

            # Corrupt a single byte inside target block -> block verification fails cleanly.
            body_start = 20 + hlen
            blk_meta = cp["blocks"][target_idx]
            corrupt = bytearray(blob)
            corrupt[body_start + blk_meta["offset"]] ^= 0x01
            bad_res = ceexp.verify_ceexp_block(corrupt, target_idx)
            self.assertFalse(bad_res.ok)
            self.assertIn("SHA-256 mismatch", bad_res.detail)
            with self.assertRaises(ValueError):
                from_ceexp(corrupt)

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

    def test_mutation_killers_merkle_root_and_minmax(self) -> None:
        import copy

        cert = certify_expansion("luroth", ceexp.copeland_erdos_digits(800))
        blob = to_ceexp(cert, block_size=100)
        (hlen,) = struct.unpack(">I", blob[8:12])
        header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
        body_part = blob[12 + hlen :]

        def _repack(hdr: dict[str, object]) -> bytes:
            hb = json.dumps(hdr, sort_keys=True, separators=(",", ":")).encode("utf-8")
            return CEEXP_MAGIC + struct.pack(">I", len(hb)) + hb + body_part

        # 1. Kills disabling Merkle root check: intact block bytes & sha256, altered merkle_root_sha256.
        h_root = copy.deepcopy(header)
        orig_root = h_root["checkpoints"]["merkle_root_sha256"]
        h_root["checkpoints"]["merkle_root_sha256"] = (
            "0" if orig_root[0] != "0" else "1"
        ) + orig_root[1:]
        bad_root_blob = _repack(h_root)
        res_root = ceexp.verify_ceexp_block(bad_root_blob, 0)
        self.assertFalse(res_root.ok)
        self.assertIn("Merkle root SHA-256 mismatch", res_root.detail)
        with self.assertRaisesRegex(ValueError, "Merkle root SHA-256 mismatch"):
            from_ceexp(bad_root_blob)

        # 2. Kills disabling min_term/max_term check: intact body, altered min_term or max_term.
        h_mm = copy.deepcopy(header)
        h_mm["checkpoints"]["blocks"][0]["min_term"] = "999999999"
        bad_mm_blob = _repack(h_mm)
        res_mm = ceexp.verify_ceexp_block(bad_mm_blob, 0)
        self.assertFalse(res_mm.ok)

        # 2b. Kills removing ONLY `max_term` or ONLY `min_term` check (re-hashing leaf/root coherently).
        body_mv = memoryview(body_part)[8:]
        from ceexp.certificate import _compute_merkle_root, _hash_block_bytes

        for field in ("min_term", "max_term"):
            h_stat = copy.deepcopy(header)
            blk0 = h_stat["checkpoints"]["blocks"][0]
            blk0[field] = "999999999"
            blk0["sha256"] = _hash_block_bytes(
                body_mv[blk0["offset"] : blk0["offset"] + blk0["length"]],
                start_index=blk0["start_index"],
                term_count=blk0["term_count"],
                min_term=blk0["min_term"],
                max_term=blk0["max_term"],
            )
            h_stat["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root(
                [b["sha256"] for b in h_stat["checkpoints"]["blocks"]]
            )
            res_stat = ceexp.verify_ceexp_block(_repack(h_stat), 0)
            self.assertFalse(res_stat.ok)
            self.assertIn("min_term/max_term", res_stat.detail)

        # 2c. Non-int metadata types (bool / float) MUST be rejected by both CeexpReader and from_ceexp.
        for bad_field, bad_val in (
            ("start_index", False),
            ("start_index", 0.9),
            ("offset", False),
            ("term_count", 100.9),
        ):
            h_bad = copy.deepcopy(header)
            h_bad["checkpoints"]["blocks"][0][bad_field] = bad_val
            bad_type_blob = _repack(h_bad)
            with self.assertRaises(ValueError):
                ceexp.CeexpReader(bad_type_blob)
            with self.assertRaises(ValueError):
                from_ceexp(bad_type_blob)

        # 3. Kills omitting mathematical position (`start_index`) protection:
        #    Alter block 1's start_index from 100 to 0 -> rejected by CeexpReader.__init__,
        #    verify_ceexp_block, and from_ceexp.
        h_pos = copy.deepcopy(header)
        h_pos["checkpoints"]["blocks"][1]["start_index"] = 0
        bad_pos_blob = _repack(h_pos)
        with self.assertRaises(ValueError):
            ceexp.CeexpReader(bad_pos_blob)
        res_pos = ceexp.verify_ceexp_block(bad_pos_blob, 1)
        self.assertFalse(res_pos.ok)
        self.assertIn("start_index", res_pos.detail)
        with self.assertRaisesRegex(ValueError, "start_index"):
            from_ceexp(bad_pos_blob)

        # 3b. CeexpReader.__init__ rejects tampered Merkle root immediately.
        with self.assertRaisesRegex(ValueError, "Merkle root SHA-256 mismatch"):
            ceexp.CeexpReader(bad_root_blob)

        # 4. Reusable CeexpReader verifies multiple blocks without re-parsing header.
        reader = ceexp.CeexpReader(blob)
        self.assertEqual(reader.block_count, len(header["checkpoints"]["blocks"]))
        for idx in (0, reader.block_count - 1):
            r = reader.verify_block(idx)
            self.assertTrue(r.ok)
            self.assertEqual(r.terms, cert.terms[r.start_index : r.start_index + r.term_count])

    def test_three_route_structural_consistency_matrix_and_empty_checkpoints(self) -> None:
        import copy

        digits = ceexp.copeland_erdos_digits(2500)
        for algo in ("luroth", "continued_fraction"):
            cert = certify_expansion(algo, digits)
            blob = to_ceexp(cert, block_size=500)
            (hlen,) = struct.unpack(">I", blob[8:12])
            header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
            body_part = blob[12 + hlen :]
            self.assertGreaterEqual(len(header["checkpoints"]["blocks"]), 3)

            def _repack(hdr: dict[str, object]) -> bytes:
                hb = json.dumps(hdr, sort_keys=True, separators=(",", ":")).encode("utf-8")
                return CEEXP_MAGIC + struct.pack(">I", len(hb)) + hb + body_part

            # Structural corruptions: CeexpReader & from_ceexp raise ValueError;
            # verify_ceexp_block returns ok=False even when querying intact block 0.
            structural_mutations = []

            h_idx = copy.deepcopy(header)
            h_idx["checkpoints"]["blocks"][1]["start_index"] = 0
            structural_mutations.append(("block1_start_index=0", h_idx))

            h_off = copy.deepcopy(header)
            h_off["checkpoints"]["blocks"][1]["offset"] = 0
            structural_mutations.append(("block1_offset=0", h_off))

            h_len = copy.deepcopy(header)
            h_len["checkpoints"]["blocks"][1]["length"] = 0
            structural_mutations.append(("block1_length=0", h_len))

            h_bs1 = copy.deepcopy(header)
            h_bs1["checkpoints"]["block_size"] = 1
            structural_mutations.append(("block_size=1", h_bs1))

            h_root = copy.deepcopy(header)
            orig_root = h_root["checkpoints"]["merkle_root_sha256"]
            h_root["checkpoints"]["merkle_root_sha256"] = (
                "0" if orig_root[0] != "0" else "1"
            ) + orig_root[1:]
            structural_mutations.append(("tampered_merkle_root", h_root))

            for label, bad_hdr in structural_mutations:
                bad_blob = _repack(bad_hdr)
                with self.subTest(algo=algo, mutation=label):
                    with self.assertRaises(ValueError):
                        ceexp.CeexpReader(bad_blob)
                    with self.assertRaises(ValueError):
                        from_ceexp(bad_blob)
                    for target_block in (0, 1):
                        res = ceexp.verify_ceexp_block(bad_blob, target_block)
                        self.assertFalse(res.ok, f"expected ok=False on block {target_block}")

            # Type/presence corruptions on block_size: all three routes raise ValueError.
            for label, mut in (
                ("block_size=False", lambda cp: cp.__setitem__("block_size", False)),
                ("block_size_missing", lambda cp: cp.pop("block_size", None)),
            ):
                h_type = copy.deepcopy(header)
                mut(h_type["checkpoints"])
                bad_blob = _repack(h_type)
                with self.subTest(algo=algo, mutation=label):
                    with self.assertRaises(ValueError):
                        ceexp.CeexpReader(bad_blob)
                    with self.assertRaises(ValueError):
                        from_ceexp(bad_blob)
                    for target_block in (0, 1):
                        with self.assertRaises(ValueError):
                            ceexp.verify_ceexp_block(bad_blob, target_block)

        # Valid empty checkpointed certificate round-trips cleanly across all routes.
        empty_cert = ExpansionCertificate(
            algorithm="luroth",
            base=10,
            digits=None,
            base_digits=None,
            lo_num="0",
            hi_num="1",
            den="1",
            max_terms=None,
            terms=(),
            terms_sha256=_compute_terms_sha256(()),
            interval_sha256=_compute_interval_sha256("luroth", 10, "0", "1", "1", None),
            ceexp_version=ceexp.__version__,
            engine="stdlib",
        )
        empty_blob = to_ceexp(empty_cert, block_size=100)
        self.assertEqual(from_ceexp(empty_blob), empty_cert)
        empty_reader = ceexp.CeexpReader(empty_blob)
        self.assertEqual(empty_reader.block_count, 0)
        with self.assertRaises(IndexError):
            empty_reader.verify_block(0)

    def test_verify_ceexp_block_three_error_classes(self) -> None:
        import copy

        digits = ceexp.copeland_erdos_digits(2500)
        cert = certify_expansion("continued_fraction", digits)
        blob = to_ceexp(cert, block_size=500)
        (hlen,) = struct.unpack(">I", blob[8:12])
        header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
        body_part = blob[12 + hlen :]
        n_blocks = len(header["checkpoints"]["blocks"])
        self.assertGreaterEqual(n_blocks, 3)

        def _repack(hdr: dict[str, object]) -> bytes:
            hb = json.dumps(hdr, sort_keys=True, separators=(",", ":")).encode("utf-8")
            return CEEXP_MAGIC + struct.pack(">I", len(hb)) + hb + body_part

        # Class 1: malformed format, metadata types, or hex digests -> ValueError on all 3 routes
        # (including when block 1 carries invalid hex and the caller queries intact block 0).
        class1_cases: list[tuple[str, bytes]] = [("bad_magic", b"NOTCEEXP" + blob[8:])]
        for label, bad_hex in (
            ("block1_nonhex_sha256", "z" * 64),
            ("block1_short_hex_sha256", "abcd"),
            ("block1_upper_hex_sha256", header["checkpoints"]["blocks"][1]["sha256"].upper()),
        ):
            h = copy.deepcopy(header)
            h["checkpoints"]["blocks"][1]["sha256"] = bad_hex
            class1_cases.append((label, _repack(h)))

        h_bad_root = copy.deepcopy(header)
        h_bad_root["checkpoints"]["merkle_root_sha256"] = "not-a-valid-hex-digest"
        class1_cases.append(("malformed_merkle_root_hex", _repack(h_bad_root)))

        for label, bad_blob in class1_cases:
            with self.subTest(error_class=1, case=label):
                with self.assertRaises(ValueError):
                    from_ceexp(bad_blob)
                with self.assertRaises(ValueError):
                    ceexp.CeexpReader(bad_blob)
                with self.assertRaises(ValueError):
                    ceexp.verify_ceexp_block(bad_blob, 0)

        # Class 2: well-formed metadata & hex digests with structural/integrity mismatch ->
        # BlockVerification(ok=False) in verify_ceexp_block, ValueError in CeexpReader/from_ceexp.
        h_noncontig = copy.deepcopy(header)
        h_noncontig["checkpoints"]["blocks"][1]["start_index"] = 999
        h_wrong_root = copy.deepcopy(header)
        orig_root = h_wrong_root["checkpoints"]["merkle_root_sha256"]
        h_wrong_root["checkpoints"]["merkle_root_sha256"] = (
            "0" if orig_root[0] != "0" else "1"
        ) + orig_root[1:]
        for label, bad_hdr in (
            ("block1_noncontiguous_start_index", h_noncontig),
            ("well_formed_merkle_root_mismatch", h_wrong_root),
        ):
            bad_blob = _repack(bad_hdr)
            with self.subTest(error_class=2, case=label):
                with self.assertRaises(ValueError):
                    from_ceexp(bad_blob)
                with self.assertRaises(ValueError):
                    ceexp.CeexpReader(bad_blob)
                res0 = ceexp.verify_ceexp_block(bad_blob, 0)
                self.assertFalse(res0.ok)
                self.assertNotEqual(res0.detail, "OK")

        # Class 3: invalid or out-of-range block_index -> IndexError on both block-query APIs.
        reader = ceexp.CeexpReader(blob)
        for bad_idx in (-1, n_blocks, True, False, "0"):
            with self.subTest(error_class=3, block_index=bad_idx):
                with self.assertRaises(IndexError):
                    reader.verify_block(bad_idx)  # type: ignore[arg-type]
                with self.assertRaises(IndexError):
                    ceexp.verify_ceexp_block(blob, bad_idx)  # type: ignore[arg-type]

    def test_trusted_merkle_root_pinning_and_empty_trailing_block(self) -> None:
        import copy
        from ceexp.certificate import (
            _compute_merkle_root,
            _encode_ceexp_terms,
            _hash_block_bytes,
        )

        digits = ceexp.copeland_erdos_digits(2500)
        cert = certify_expansion("continued_fraction", digits)
        blob = to_ceexp(cert, block_size=500)
        trusted_root = ceexp.CeexpReader(blob).merkle_root_sha256

        # 1. Valid container passes all three routes with trusted expected_merkle_root.
        self.assertEqual(from_ceexp(blob, expected_merkle_root=trusted_root), cert)
        pinned_reader = ceexp.CeexpReader(blob, expected_merkle_root=trusted_root)
        self.assertTrue(pinned_reader.verify_block(0).ok)
        self.assertTrue(ceexp.verify_ceexp_block(blob, 0, expected_merkle_root=trusted_root).ok)

        # 2. Forged container attack: attacker replaces block 0's terms AND recomputes block 0's
        #    sha256 and the header's merkle_root_sha256 so the container is self-consistent.
        (hlen,) = struct.unpack(">I", blob[8:12])
        header = json.loads(blob[12 : 12 + hlen].decode("utf-8"))
        body_len_off = 12 + hlen
        body_raw = bytearray(blob[body_len_off + 8 :])
        forged_terms = list(cert.terms[:500])
        forged_terms[0] = forged_terms[0] + 1
        forged_blk0_bytes = _encode_ceexp_terms(forged_terms, header["codec"])
        old_len0 = header["checkpoints"]["blocks"][0]["length"]
        delta = len(forged_blk0_bytes) - old_len0
        forged_body = bytes(forged_blk0_bytes) + bytes(body_raw[old_len0:])

        h_forged = copy.deepcopy(header)
        blk0 = h_forged["checkpoints"]["blocks"][0]
        blk0["length"] = len(forged_blk0_bytes)
        blk0["min_term"] = str(min(forged_terms))
        blk0["max_term"] = str(max(forged_terms))
        blk0["sha256"] = _hash_block_bytes(
            forged_blk0_bytes,
            start_index=0,
            term_count=500,
            min_term=blk0["min_term"],
            max_term=blk0["max_term"],
        )
        for blk in h_forged["checkpoints"]["blocks"][1:]:
            blk["offset"] += delta
        h_forged["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root(
            [b["sha256"] for b in h_forged["checkpoints"]["blocks"]]
        )
        hb = json.dumps(h_forged, sort_keys=True, separators=(",", ":")).encode("utf-8")
        forged_blob = (
            CEEXP_MAGIC + struct.pack(">I", len(hb)) + hb + struct.pack(">Q", len(forged_body)) + forged_body
        )

        # Without pinning, self-consistent forgery passes block 0; WITH pinning, all 3 routes reject it.
        self.assertTrue(ceexp.verify_ceexp_block(forged_blob, 0).ok)
        with self.assertRaisesRegex(ValueError, "expected Merkle root SHA-256 mismatch"):
            ceexp.CeexpReader(forged_blob, expected_merkle_root=trusted_root)
        with self.assertRaisesRegex(ValueError, "expected Merkle root SHA-256 mismatch"):
            from_ceexp(forged_blob, expected_merkle_root=trusted_root)
        pinned_res = ceexp.verify_ceexp_block(forged_blob, 0, expected_merkle_root=trusted_root)
        self.assertFalse(pinned_res.ok)
        self.assertEqual(pinned_res.detail, "expected Merkle root SHA-256 mismatch")

        # Malformed expected_merkle_root -> ValueError; pinning on flat container -> ValueError.
        for bad_root in ("not-hex", "abcd", trusted_root.upper(), 123):
            with self.assertRaises(ValueError):
                ceexp.CeexpReader(blob, expected_merkle_root=bad_root)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                ceexp.verify_ceexp_block(blob, 0, expected_merkle_root=bad_root)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                from_ceexp(blob, expected_merkle_root=bad_root)  # type: ignore[arg-type]
        flat_blob = to_ceexp(cert)
        with self.assertRaisesRegex(ValueError, "requires a checkpointed container"):
            from_ceexp(flat_blob, expected_merkle_root=trusted_root)

        # 3. Empty trailing block appended to an ALL-FULL-BLOCKS checkpointed container (exact
        #    multiple of block_size so every prior block stays full and ONLY `1 <= count` decides;
        #    kills F1 mutation `0 <= count` cleanly across all 3 routes).
        full_cert = certify_expansion("continued_fraction", digits, max_terms=2000)
        self.assertEqual(len(full_cert.terms), 2000)
        full_blob = to_ceexp(full_cert, block_size=500)
        (full_hlen,) = struct.unpack(">I", full_blob[8:12])
        full_header = json.loads(full_blob[12 : 12 + full_hlen].decode("utf-8"))
        full_body_off = 12 + full_hlen
        full_body_raw = full_blob[full_body_off + 8 :]
        self.assertEqual(
            [b["term_count"] for b in full_header["checkpoints"]["blocks"]],
            [500, 500, 500, 500],
        )

        h_trail = copy.deepcopy(full_header)
        empty_sha = _hash_block_bytes(
            b"",
            start_index=len(full_cert.terms),
            term_count=0,
            min_term="0",
            max_term="0",
        )
        h_trail["checkpoints"]["blocks"].append(
            {
                "offset": len(full_body_raw),
                "length": 0,
                "start_index": len(full_cert.terms),
                "term_count": 0,
                "min_term": "0",
                "max_term": "0",
                "sha256": empty_sha,
            }
        )
        h_trail["checkpoints"]["merkle_root_sha256"] = _compute_merkle_root(
            [b["sha256"] for b in h_trail["checkpoints"]["blocks"]]
        )
        hb_trail = json.dumps(h_trail, sort_keys=True, separators=(",", ":")).encode("utf-8")
        trail_blob = CEEXP_MAGIC + struct.pack(">I", len(hb_trail)) + hb_trail + full_blob[full_body_off:]
        last_idx = len(h_trail["checkpoints"]["blocks"]) - 1
        with self.assertRaisesRegex(ValueError, "block_size/term_count mismatch"):
            ceexp.CeexpReader(trail_blob)
        with self.assertRaisesRegex(ValueError, "block_size/term_count mismatch"):
            from_ceexp(trail_blob)
        for q_idx in (0, last_idx):
            res = ceexp.verify_ceexp_block(trail_blob, q_idx)
            self.assertFalse(res.ok)
            self.assertEqual(res.detail, "checkpoint block_size/term_count mismatch")

    def test_elias_gamma_table12_differential_parity_and_giants(self) -> None:
        import random
        from ceexp.certificate import (
            _decode_elias_gamma_stream,
            _decode_elias_gamma_stream_reference,
            _encode_elias_gamma_stream,
        )

        # Edge cases: empty, single-bit values, exact byte boundaries, and giant >4300-digit ints.
        giant = (10**4500) + 7
        edge_cases = [
            [],
            [1],
            [1] * 12,
            [1] * 13,
            [2, 3, 4, 7, 8, 15, 16, 63, 64, 4095, 4096, (1 << 64) + 3, giant],
            [giant, 1, 2, giant + 99, 1],
        ]
        for seq in edge_cases:
            raw = _encode_elias_gamma_stream(seq)
            self.assertEqual(_decode_elias_gamma_stream(raw, len(seq)), seq)
            self.assertEqual(_decode_elias_gamma_stream_reference(raw, len(seq)), seq)

        # 2,500 deterministic differential cases covering valid, truncated, padded, and random noise.
        rng = random.Random(20261219)
        for case_idx in range(2500):
            if case_idx < 1000:
                n = rng.randint(0, 40)
                vals = [
                    1
                    if rng.random() < 0.45
                    else (
                        rng.randint(2, 64)
                        if rng.random() < 0.85
                        else rng.randint(65, 1 << 40)
                    )
                    for _ in range(n)
                ]
                payload = _encode_elias_gamma_stream(vals)
                count = n
                if case_idx % 5 == 1 and payload:
                    payload = payload[:-1]  # truncated
                elif case_idx % 5 == 2:
                    payload = payload + b"\x00"  # trailing byte
                elif case_idx % 5 == 3 and payload:
                    ba = bytearray(payload)
                    ba[-1] ^= 0x01  # padding bit or value flip
                    payload = bytes(ba)
                elif case_idx % 5 == 4:
                    count = max(0, n + rng.choice((-2, -1, 1, 2)))
            else:
                blen = rng.randint(0, 12)
                payload = rng.randbytes(blen)
                count = rng.randint(0, 20)

            try:
                ref_out = _decode_elias_gamma_stream_reference(payload, count)
                ref_err = None
            except ValueError as exc:
                ref_out = None
                ref_err = str(exc)

            try:
                fast_out = _decode_elias_gamma_stream(payload, count)
                fast_err = None
            except ValueError as exc:
                fast_out = None
                fast_err = str(exc)

            self.assertEqual(fast_err, ref_err, f"error mismatch at case {case_idx}")
            self.assertEqual(fast_out, ref_out, f"value mismatch at case {case_idx}")


if __name__ == "__main__":
    unittest.main()
