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
        # 5,000 digits of Copeland-Erdos gives ~6,900 Luroth terms and ~4,800 CF terms.
        digits = ceexp.copeland_erdos_digits(5000)

        for algo, max_bpt in [("luroth", 3.35), ("continued_fraction", 3.90)]:
            cert = certify_expansion(algo, digits)
            blob = to_ceexp(cert)
            (hlen,) = struct.unpack(">I", blob[8:12])
            (blen,) = struct.unpack(">Q", blob[12 + hlen : 20 + hlen])
            bits_per_term = (blen * 8) / len(cert.terms)

            default_json = json.dumps(cert.to_dict()["terms"]).encode()
            indented_json = json.dumps({"terms": cert.to_dict()["terms"]}, indent=2).encode()

            self.assertLessEqual(
                bits_per_term,
                max_bpt,
                f"{algo}: expected <= {max_bpt} bits/term, got {bits_per_term:.3f}",
            )
            self.assertGreaterEqual(len(default_json) / blen, 6.0)
            self.assertGreaterEqual(len(indented_json) / blen, 15.0)
            self.assertEqual(from_ceexp(blob), cert)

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


if __name__ == "__main__":
    unittest.main()
