"""Tests for the two-phase exact-rational FDR/Bonferroni anti-mirage sieve (B5.1, #363)."""

from __future__ import annotations

import json
import math
import random
import sys
import unittest
from collections.abc import Sequence
from dataclasses import asdict
from fractions import Fraction
from pathlib import Path
from typing import TypeVar

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "fdr_sieve.py").exists():
    raise unittest.SkipTest("scripts/fdr_sieve.py is not packaged in sdist")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from fdr_sieve import (  # noqa: E402
    HypothesisRecord,
    SieveVerdict,
    benjamini_hochberg_qvalues,
    run_two_phase_sieve,
    two_sided_z_pvalue,
    verify_serialized_verdicts,
)


_P = TypeVar("_P")


class TestFdrSieve(unittest.TestCase):
    def test_bh_qvalues_monotone_and_bounded(self) -> None:
        qs = benjamini_hochberg_qvalues([0.001, 0.02, 0.04, 0.50, 0.90])
        self.assertAlmostEqual(qs[0], 0.005, places=12)
        self.assertAlmostEqual(qs[1], 0.05, places=12)
        self.assertAlmostEqual(qs[2], 0.06666666666666667, places=12)
        self.assertTrue(all(0.0 <= q <= 1.0 for q in qs))

    def test_two_phase_separates_theorems_signals_pending_and_mirages(self) -> None:
        records = [
            HypothesisRecord(
                "T1", "Proved algebraic identity", 0.0, 0.0, deterministic_proof=True, proof_ref="Thm 1.1"
            ),
            HypothesisRecord("S1", "True bias replicating on holdout", 1e-8, 1e-9),
            HypothesisRecord("P1", "Passes Phase 1, holdout missing", 1e-5, None),
            HypothesisRecord("M1", "Phase-1 mirage failing holdout", 0.002, 0.42),
            HypothesisRecord("N1", "Pure noise", 0.71, 0.63),
        ]
        verdicts, digest1 = run_two_phase_sieve(records, fdr_alpha=0.05, holdout_alpha=0.01)
        by_id = {v.hypothesis_id: v for v in verdicts}
        self.assertEqual(by_id["T1"].classification, "PROVED_THEOREM")
        self.assertEqual(by_id["S1"].classification, "CONFIRMED_SIGNAL")
        self.assertEqual(by_id["P1"].classification, "PENDING_HOLDOUT")
        self.assertTrue(by_id["P1"].passed_phase1_fdr)
        self.assertFalse(by_id["P1"].passed_phase2_bonferroni)
        self.assertEqual(by_id["M1"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_id["N1"].classification, "STATISTICAL_NOISE")

        # Deterministic digest.
        _, digest2 = run_two_phase_sieve(records, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertEqual(digest1, digest2)
        self.assertEqual(len(digest1), 64)

        # Sanity on z -> p.
        self.assertAlmostEqual(two_sided_z_pvalue(0.0), 1.0, places=12)
        self.assertLess(two_sided_z_pvalue(5.0), 1e-6)

    def test_mutation_killers_boundary_equality_and_bonferroni(self) -> None:
        # 1. Exact threshold match passes both phases.
        exact_boundary = [
            HypothesisRecord("B1", "Exact threshold match", 0.05, 0.01),
        ]
        verdicts, _ = run_two_phase_sieve(exact_boundary, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(verdicts[0].passed_phase1_fdr)
        self.assertTrue(verdicts[0].passed_phase2_bonferroni)
        self.assertEqual(verdicts[0].classification, "CONFIRMED_SIGNAL")

        # 2. Bonferroni division by phase1_survivors.
        multi = [
            HypothesisRecord("H1", "Strong survivor", 1e-5, 1e-6),
            HypothesisRecord("H2", "Passes naive 0.01, fails Bonferroni 0.01/3", 1e-4, 0.005),
            HypothesisRecord("H3", "Strong survivor 2", 2e-4, 1e-6),
        ]
        v_multi, _ = run_two_phase_sieve(multi, fdr_alpha=0.05, holdout_alpha=0.01)
        by_id = {v.hypothesis_id: v for v in v_multi}
        self.assertEqual(by_id["H1"].classification, "CONFIRMED_SIGNAL")
        self.assertTrue(by_id["H2"].passed_phase1_fdr)
        self.assertFalse(by_id["H2"].passed_phase2_bonferroni)
        self.assertEqual(by_id["H2"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_id["H3"].classification, "CONFIRMED_SIGNAL")

        # 2b. Kills G5 (dividing Bonferroni by total empirical m instead of phase1_survivors s):
        #     m = 3 empirical hypotheses, only s = 1 survives Phase 1 (q = 3/1000 <= 1/20).
        #     With denominator s = 1: 1 * (1/200) <= 1/100 -> CONFIRMED_SIGNAL;
        #     with wrong denominator m = 3: 3 * (1/200) > 1/100 -> STATISTICAL_NOISE.
        m_gt_s = [
            HypothesisRecord("H1", "Sole Phase-1 survivor", Fraction(1, 1000), Fraction(1, 200)),
            HypothesisRecord("H2", "Noise 1", Fraction(1, 2), Fraction(1, 2)),
            HypothesisRecord("H3", "Noise 2", Fraction(9, 10), Fraction(9, 10)),
        ]
        v_ms, _ = run_two_phase_sieve(m_gt_s, fdr_alpha=Fraction(1, 20), holdout_alpha=Fraction(1, 100))
        by_ms = {v.hypothesis_id: v for v in v_ms}
        self.assertEqual(by_ms["H1"].classification, "CONFIRMED_SIGNAL")
        self.assertTrue(by_ms["H1"].passed_phase2_bonferroni)
        self.assertEqual(by_ms["H2"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_ms["H3"].classification, "STATISTICAL_NOISE")

        # 3. Kills changing `<=` to `<` in `phase1_survivors` counter.
        tie_counter = [
            HypothesisRecord("H1", "Fails when H2 is counted at q == 0.05", 0.01, 0.0075),
            HypothesisRecord("H2", "Exact boundary q == 0.05", 0.05, 0.001),
        ]
        v_tie, _ = run_two_phase_sieve(tie_counter, fdr_alpha=0.05, holdout_alpha=0.01)
        by_tie = {v.hypothesis_id: v for v in v_tie}
        self.assertEqual(by_tie["H1"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_tie["H2"].classification, "CONFIRMED_SIGNAL")

        # 4. Deterministic theorems MUST NOT contaminate empirical BH q-values.
        emp_only = [
            HypothesisRecord("E1", "emp 1", 0.04, 0.001),
            HypothesisRecord("E2", "emp 2", 0.50, 0.001),
        ]
        with_theorems = emp_only + [
            HypothesisRecord(f"T{i}", f"thm {i}", 0.0, 0.0, deterministic_proof=True, proof_ref=f"Thm {i}")
            for i in range(4)
        ]
        v_emp, _ = run_two_phase_sieve(emp_only, fdr_alpha=0.05, holdout_alpha=0.01)
        v_mix, _ = run_two_phase_sieve(with_theorems, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertEqual(v_emp[0].bh_q_exact, v_mix[0].bh_q_exact)
        self.assertEqual(v_mix[0].classification, "STATISTICAL_NOISE")

        # 5. Strict validation of probabilities, alphas, bools, and proof_ref.
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD", "neg holdout", 0.001, -1.0)])
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD2", "gt1 holdout", 0.001, 1.5)])
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD3", "str proof", 1.0, 1.0, deterministic_proof="false")])  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD4", "missing ref", 0.0, 0.0, deterministic_proof=True)])
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("OK", "ok", 0.01, 0.001)], fdr_alpha=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("OK", "ok", 0.01, 0.001)], holdout_alpha=True)  # type: ignore[arg-type]

    def test_exact_rational_comparisons_and_serialized_traceability(self) -> None:
        # 1. Three tied p=0.05 at alpha=0.05 -> exact q == 0.05.
        tied3 = [HypothesisRecord(f"T{i}", "tied", 0.05, 0.0001) for i in range(3)]
        v_tied, _ = run_two_phase_sieve(tied3, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "CONFIRMED_SIGNAL" for v in v_tied))

        # 2. Five p=0.04166666666666667 + one p=1.0: exact 6*p - 5*0.05 > 0 -> MUST NOT pass BH.
        fp_case = [HypothesisRecord(f"F{i}", "above 5/120", 0.04166666666666667, 1e-6) for i in range(5)]
        fp_case.append(HypothesisRecord("F5", "null", 1.0, 1.0))
        v_fp, _ = run_two_phase_sieve(fp_case, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "STATISTICAL_NOISE" for v in v_fp))

        # 3. Bonferroni: 3 survivors, p_h = 0.0033333333333333335 => 3*p_h > 0.01 -> MUST NOT pass.
        bonf_case = [
            HypothesisRecord(f"B{i}", "above 0.01/3", 1e-5, 0.0033333333333333335)
            for i in range(3)
        ]
        v_bonf, _ = run_two_phase_sieve(bonf_case, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "STATISTICAL_NOISE" for v in v_bonf))

        # 4. Exact rational traceability after JSON serialization for 1/20 vs 1/20 + 10^-19:
        #    Both round to float 0.05, yet exact serialized rationals preserve the distinct decisions.
        alpha = Fraction(1, 20)
        hold_a = Fraction(1, 100)
        v_in, _ = run_two_phase_sieve(
            [HypothesisRecord("EXACT_IN", "p == 1/20", Fraction(1, 20), Fraction(1, 10**5))],
            fdr_alpha=alpha,
            holdout_alpha=hold_a,
        )
        v_out, _ = run_two_phase_sieve(
            [
                HypothesisRecord(
                    "EXACT_OUT",
                    "p == 1/20 + 10^-19",
                    Fraction(1, 20) + Fraction(1, 10**19),
                    Fraction(1, 10**5),
                )
            ],
            fdr_alpha=alpha,
            holdout_alpha=hold_a,
        )
        self.assertEqual(v_in[0].classification, "CONFIRMED_SIGNAL")
        self.assertEqual(v_out[0].classification, "STATISTICAL_NOISE")
        ser_in = json.loads(json.dumps([asdict(v_in[0])]))
        ser_out = json.loads(json.dumps([asdict(v_out[0])]))
        self.assertEqual(ser_in[0]["discovery_p"], ser_out[0]["discovery_p"])  # both 0.05 as float
        self.assertNotEqual(ser_in[0]["discovery_p_exact"], ser_out[0]["discovery_p_exact"])
        self.assertTrue(
            verify_serialized_verdicts(ser_in, fdr_alpha_exact="1/20", holdout_alpha_exact="1/100")
        )
        self.assertTrue(
            verify_serialized_verdicts(ser_out, fdr_alpha_exact="1/20", holdout_alpha_exact="1/100")
        )

        # 5. Strict type, duplicate-ID, digest, and external-registry checks in verify_serialized_verdicts.
        bad_bool_row = json.loads(json.dumps([asdict(v_in[0])]))
        bad_bool_row[0]["passed_phase1_fdr"] = 1  # int 1 must NOT pass for bool True
        self.assertFalse(
            verify_serialized_verdicts(bad_bool_row, fdr_alpha_exact="1/20", holdout_alpha_exact="1/100")
        )
        dup_rows = ser_in + ser_in
        self.assertFalse(
            verify_serialized_verdicts(dup_rows, fdr_alpha_exact="1/20", holdout_alpha_exact="1/100")
        )
        with self.assertRaises(ValueError):
            run_two_phase_sieve(
                [
                    HypothesisRecord("DUP", "first", 0.01, 0.001),
                    HypothesisRecord("DUP", "second", 0.02, 0.002),
                ]
            )
        _, good_digest = run_two_phase_sieve(
            [HypothesisRecord("EXACT_IN", "p == 1/20", Fraction(1, 20), Fraction(1, 10**5))],
            fdr_alpha=alpha,
            holdout_alpha=hold_a,
        )
        self.assertTrue(
            verify_serialized_verdicts(
                ser_in,
                fdr_alpha_exact="1/20",
                holdout_alpha_exact="1/100",
                expected_digest=good_digest,
            )
        )
        self.assertFalse(
            verify_serialized_verdicts(
                ser_in,
                fdr_alpha_exact="1/20",
                holdout_alpha_exact="1/100",
                expected_digest="0" * 64,
            )
        )
        # External hypothesis registry rejects forged PROVED_THEOREM AND forged probabilities
        # (even if a forged digest is recomputed from the tampered payload).
        forged = json.loads(json.dumps(ser_in))
        forged[0]["classification"] = "PROVED_THEOREM"
        forged[0]["proof_ref"] = "forged"
        self.assertFalse(
            verify_serialized_verdicts(
                forged,
                fdr_alpha_exact="1/20",
                holdout_alpha_exact="1/100",
                expected_records=[
                    HypothesisRecord("EXACT_IN", "p == 1/20", Fraction(1, 20), Fraction(1, 10**5))
                ],
            )
        )
        orig_rec = [HypothesisRecord("H_REG", "noise hypothesis", Fraction(1, 2), Fraction(1, 2))]
        orig_v, orig_d = run_two_phase_sieve(orig_rec, fdr_alpha=alpha, holdout_alpha=hold_a)
        orig_ser = json.loads(json.dumps([asdict(orig_v[0])]))
        self.assertTrue(
            verify_serialized_verdicts(
                orig_ser,
                fdr_alpha_exact="1/20",
                holdout_alpha_exact="1/100",
                expected_digest=orig_d,
                expected_records=orig_rec,
            )
        )
        for fake_dp, fake_hp in (
            (Fraction(1, 1000), Fraction(1, 1000)),
            (Fraction(1, 1000), None),
            (Fraction(1, 2), Fraction(1, 1000)),
        ):
            fake_v, fake_d = run_two_phase_sieve(
                [HypothesisRecord("H_REG", "noise hypothesis", fake_dp, fake_hp)],
                fdr_alpha=alpha,
                holdout_alpha=hold_a,
            )
            fake_ser = json.loads(json.dumps([asdict(fake_v[0])]))
            self.assertFalse(
                verify_serialized_verdicts(
                    fake_ser,
                    fdr_alpha_exact="1/20",
                    holdout_alpha_exact="1/100",
                    expected_records=orig_rec,
                )
            )
            self.assertFalse(
                verify_serialized_verdicts(
                    fake_ser,
                    fdr_alpha_exact="1/20",
                    holdout_alpha_exact="1/100",
                    expected_digest=fake_d,
                    expected_records=orig_rec,
                )
            )

        # Zero denominators ("1/0") and non-str thresholds must return False cleanly (never ZeroDivisionError).
        self.assertFalse(
            verify_serialized_verdicts(ser_in, fdr_alpha_exact="1/0", holdout_alpha_exact="1/100")
        )
        self.assertFalse(
            verify_serialized_verdicts(ser_in, fdr_alpha_exact="1/20", holdout_alpha_exact="1/0")
        )
        for field in ("discovery_p_exact", "holdout_p_exact"):
            zero_den = json.loads(json.dumps(ser_in))
            zero_den[0][field] = "1/0"
            self.assertFalse(
                verify_serialized_verdicts(zero_den, fdr_alpha_exact="1/20", holdout_alpha_exact="1/100")
            )
        # Kills removing `type(fdr_alpha_exact) is not str or type(holdout_alpha_exact) is not str`.
        for bad_fdr, bad_hold in (
            (0.05, "1/100"),
            ("1/20", 0.01),
            (Fraction(1, 20), "1/100"),
            ("1/20", Fraction(1, 100)),
        ):
            self.assertFalse(
                verify_serialized_verdicts(
                    ser_in,
                    fdr_alpha_exact=bad_fdr,  # type: ignore[arg-type]
                    holdout_alpha_exact=bad_hold,  # type: ignore[arg-type]
                )
            )

        # 6. Exact integer verification of Paper 21 Theorem 3.1 (thm:mobius-m01) counterexample:
        #    alpha = [0; 2, 5, 1, 1, ...], beta = 2*alpha (b=2, r=0, s=1, p/q=1/2 -> g=2, A=5 > 1, B=11).
        #    Ratio 11/5 != g^2/(b*s^2) = 2 (asymptotic law, not exact), while integer bound holds:
        #    -2*b*s^2 < b*s^2*B - g^2*A < 2*g^2 (-4 < 2 < 8).
        b, s, g, A, B = 2, 1, 2, 5, 11
        self.assertGreater(A, (2 * b * s * s) // (g * g))
        self.assertNotEqual(Fraction(B, A), Fraction(g * g, b * s * s))
        self.assertLess(-2 * b * s * s, b * s * s * B - g * g * A)
        self.assertLess(b * s * s * B - g * g * A, 2 * g * g)

        # 7. Saved Campaign §6 certificate passes exact digest verification, every proof_ref
        #    resolves to an existing .tex file and declared \label{...}, and Markdown table
        #    rows have exactly 6 columns preserving B/A and thm:mobius-m01 without pipe truncation.
        s6_path = ROOT / "docs/auditorias/campaign_s6_certificate.json"
        if s6_path.is_file():
            s6 = json.loads(s6_path.read_text(encoding="utf-8"))
            self.assertTrue(
                verify_serialized_verdicts(
                    s6["verdicts"],
                    fdr_alpha_exact=s6["fdr_alpha_exact"],
                    holdout_alpha_exact=s6["holdout_alpha_exact"],
                    expected_digest=s6["sieve_sha256"],
                )
            )
            for row in s6["verdicts"]:
                if row["classification"] == "PROVED_THEOREM":
                    ref = row["proof_ref"]
                    self.assertIsInstance(ref, str)
                    target = ref.split(" ", 1)[0]
                    rel_tex, anchor = target.split("#", 1)
                    tex_path = ROOT / rel_tex
                    self.assertTrue(tex_path.is_file(), f"missing TeX ref: {rel_tex}")
                    tex_body = tex_path.read_text(encoding="utf-8")
                    self.assertIn(f"\\label{{{anchor}}}", tex_body)

        s6_md_path = ROOT / "docs/auditorias/campaign_s6_report.md"
        if s6_md_path.is_file():
            md_lines = s6_md_path.read_text(encoding="utf-8").splitlines()
            s2_idx = md_lines.index("## 2. Two-Phase Sieve Classification (Proved vs. Confirmed vs. Pending vs. Noise)")
            table_rows = [ln for ln in md_lines[s2_idx + 1 :] if ln.startswith("|")]
            self.assertEqual(len(table_rows), 7)  # header + separator + 5 verdicts
            for ln in table_rows:
                # Split only on unescaped pipes; header & every data row must have exactly 6 cells.
                stripped = ln.strip()[1:-1]
                cells = [c for c in stripped.replace("\\|", "\x00").split("|")]
                self.assertEqual(len(cells), 6, f"broken Markdown row: {ln}")
            mobius_row = [ln for ln in table_rows if "P21-THM-MOBIUS-ASYMPTOTIC" in ln][0]
            last_cell = mobius_row.strip()[1:-1].replace("\\|", "|").split("|")[-1]
            self.assertIn("B/A = g^2/(b*s^2) + O(1/A)", last_cell)
            self.assertIn("thm:mobius-m01", last_cell)

    def test_committed_s6_certificate_and_report_are_not_stale(self) -> None:
        import contextlib
        import io
        import tempfile

        cert_path = ROOT / "docs/auditorias/campaign_s6_certificate.json"
        report_path = ROOT / "docs/auditorias/campaign_s6_report.md"
        p19_path = ROOT / "papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py"
        if not (cert_path.is_file() and report_path.is_file() and p19_path.is_file()):
            self.skipTest("campaign artifacts or paper verifiers are not packaged in sdist")
        import consolidate_campaign_s6 as cs6  # noqa: E402

        # Execute the real CLI `--check` path directly against the committed artifacts.
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cs6.main(["--check"])
        self.assertIn("OK:", buf.getvalue())

        # Kills S4 (inverting `!=` to `==` in `--check`): a stale file MUST raise SystemExit.
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            (td_path / "campaign_s6_certificate.json").write_text("{}\n", encoding="utf-8")
            (td_path / "campaign_s6_report.md").write_text(
                report_path.read_text(encoding="utf-8"), encoding="utf-8"
            )
            with self.assertRaises(SystemExit) as cm:
                cs6.main(["--check"], out_dir=td_path)
            self.assertIn("STALE ARTIFACT", str(cm.exception))


# The parity of #447 with 4.1.0, whose scripts/fdr_sieve.py the tables below were computed with.
_PARITY_POOL = (
    0.0,
    1.0,
    5e-324,
    2.2250738585072014e-308,
    0.05,
    0.049999999999999996,
    float.fromhex("0x1.fffffffffffffp-1"),
    Fraction(1, 3),
    Fraction(1, 3) + Fraction(1, 10**30),
    Fraction(1, 20),
    Fraction(7, 1000),
    Fraction(1, 10**400),
    Fraction(3, 10**400),
    0,
    1,
)
_PARITY_ALPHAS = ((0.05, 0.01), (Fraction(1, 10), Fraction(1, 100)), (1, 1), (5e-324, 0.5))


def _parity_batch(seed: int, n: int) -> list[HypothesisRecord]:
    """n records with ties, 0 and 1, subnormals, ints, non-dyadic fractions, pairs of fractions
    that round to one float, theorems and missing holdouts. Random.random() alone draws them,
    with products in place of powers (pow comes from the C library), so that the batch is the
    same on every Python and platform."""
    rng = random.Random(seed)

    def pick(seq: Sequence[_P]) -> _P:
        return seq[int(rng.random() * len(seq))]

    out: list[HypothesisRecord] = []
    for i in range(n):
        r = rng.random()
        p: float | Fraction
        if r < 0.15:
            p = pick(_PARITY_POOL)
        elif r < 0.25 and out:
            p = pick(out).discovery_p  # a tie
        elif r < 0.35:
            p = Fraction(int(rng.random() * 10**6), 10**6 + int(rng.random() * 9 * 10**6))
        else:
            x = rng.random()
            k = pick((1, 3, 8))
            p = x if k == 1 else x * x * x if k == 3 else ((x * x) * (x * x)) * ((x * x) * (x * x))
        hold: float | Fraction | None
        if rng.random() < 0.3:
            hold = None
        elif rng.random() < 0.1:
            hold = pick(_PARITY_POOL)
        else:
            x = rng.random()
            hold = x * x
        thm = rng.random() < 0.03
        out.append(
            HypothesisRecord(f"h{seed}-{i}", f"hypothesis {i}", p, hold, thm, "ref" if thm else None)
        )
    return out


# run_two_phase_sieve of 4.1.0 on _parity_batch(seed, n), for each pair of _PARITY_ALPHAS.
_PARITY_DIGESTS = {
    (1, 0): (
        "c20f3b8a673869a0ee0e697a27445103d3378978923b15931000ebccc7d3002e",
        "9e42b9ceccd94e4b4ae14aec99acfbb5f78c6f5b5925c4cd3180815b2bb405a9",
        "0813661ea45e64a6adfe7bb03fcf50ced8432ca8091072676621f0720b83dd8f",
        "b6f652c98924bf316bd5be74ac44a345348f61addad13e1b80698e0e93aebea7",
    ),
    (2, 1): (
        "dbf5d1267ff244b9fb2d827841c152a91de379d28bf8d72e8d75801658439a17",
        "ca5a980c0ec72490cca7ed8e62f52b26c1d1ede9e480bbc7164a80bc2a7534c6",
        "7b4b59dd7b101fd647c54070ee919e03950e3be986ef3d165a5e10318921ed11",
        "24395af0466a0212cc3789e1acb65a691ebac01e71e07f8ab13bff590054335c",
    ),
    (3, 7): (
        "615ea828d4666387e51e66908b20faf70b58521ee856566a16eda5ff376d360e",
        "2f9763304ec6af767aeee2fda07fc4e18913ac564c04cc46f18ffd088bb9315c",
        "6c8206f3096b82774a3bbc0016894ca9c5078575b6f0f87b319b1d2d184443f1",
        "55e4e68fbbd7cf9df0d2e7b24edcb290dd5bf77c39095c78a1704ba164b0ad3a",
    ),
    (4, 200): (
        "df83da1b5bbe41378c2b37002bb35a016d4893b22e59f28beb08f570bdf67cb8",
        "000feabd2755c7c5ed52dbdab3babdc79e540e8fdde4ffada11fe84e2ebd9cca",
        "8fb26ceda76aa6a272bc33e2f69d7f17f4808cf75135a77dc2e2aa5d6474fe2c",
        "71f253f17c97bdafb75bbe43f47dfdf3db45df088622cddfbffa8d50b7003bcf",
    ),
    (5, 4000): (
        "44fa9aa42e4755baa6e63437b22820792dc5e686cbab197396dd543953c141d9",
        "c607525ed53324ebbb1df7eea0006b002697a805030c268bfd5264664b5f2990",
        "cff032a8de459fac4b68de0b35d83c002bed3c2a0673849a67711dfe7d75f43b",
        "d7dcafe211ae5aece6b10681695a9e35301bf42bad6f82d607b0e73f77a5dd95",
    ),
}
# Values that 4.1.0 rejects, with its message, in a record "x" or as a threshold.
_REJECTED = (
    ("discovery_p", math.nan, "x.discovery_p must be finite, got nan"),
    ("discovery_p", math.inf, "x.discovery_p must be finite, got inf"),
    ("discovery_p", -math.inf, "x.discovery_p must be finite, got -inf"),
    ("discovery_p", -1.0, "x.discovery_p out of [0, 1]: -1.0"),
    ("discovery_p", 1.5, "x.discovery_p out of [0, 1]: 1.5"),
    ("discovery_p", 1.0000000000000002, "x.discovery_p out of [0, 1]: 1.0000000000000002"),
    ("discovery_p", -5e-324, "x.discovery_p out of [0, 1]: -5e-324"),
    ("discovery_p", Fraction(-1, 3), "x.discovery_p out of [0, 1]: Fraction(-1, 3)"),
    ("discovery_p", Fraction(4, 3), "x.discovery_p out of [0, 1]: Fraction(4, 3)"),
    ("discovery_p", Fraction(2**60 + 1, 2**60), f"x.discovery_p out of [0, 1]: {Fraction(2**60 + 1, 2**60)!r}"),
    ("discovery_p", Fraction(-1, 2**1100), f"x.discovery_p out of [0, 1]: {Fraction(-1, 2**1100)!r}"),
    ("discovery_p", True, "x.discovery_p must not be a bool, got True"),
    ("discovery_p", "0.5", "x.discovery_p must be a real number or Fraction, got '0.5'"),
    ("discovery_p", 2, "x.discovery_p out of [0, 1]: 2"),
    ("discovery_p", -1, "x.discovery_p out of [0, 1]: -1"),
    ("holdout_p", -1e-300, "x.holdout_p out of [0, 1]: -1e-300"),
    ("holdout_p", Fraction(5, 4), "x.holdout_p out of [0, 1]: Fraction(5, 4)"),
    ("fdr_alpha", 0.0, "fdr_alpha out of (0, 1]: 0.0"),
    ("fdr_alpha", -0.0, "fdr_alpha out of (0, 1]: -0.0"),
    ("fdr_alpha", Fraction(0), "fdr_alpha out of (0, 1]: Fraction(0, 1)"),
    ("fdr_alpha", 0, "fdr_alpha out of (0, 1]: 0"),
    ("fdr_alpha", 1.0000000000000002, "fdr_alpha out of (0, 1]: 1.0000000000000002"),
    ("holdout_alpha", Fraction(-1, 2), "holdout_alpha out of (0, 1]: Fraction(-1, 2)"),
    ("holdout_alpha", math.nan, "holdout_alpha must be finite, got nan"),
    ("holdout_alpha", False, "holdout_alpha must not be a bool, got False"),
)
# Edge values that 4.1.0 accepts, with its digest of the one record "x".
_ACCEPTED = (
    ("discovery_p", -0.0, "21ee8ae409a15ed11ec90e8eadec3d116abfb8c77daa4a306ee095afb064359f"),
    ("discovery_p", Fraction(0), "21ee8ae409a15ed11ec90e8eadec3d116abfb8c77daa4a306ee095afb064359f"),
    ("discovery_p", 0, "21ee8ae409a15ed11ec90e8eadec3d116abfb8c77daa4a306ee095afb064359f"),
    ("discovery_p", 1, "85198bc16a782bbdfb7ba3f4e7131b030bfd50d209ae835174aee72dbbafb25a"),
    ("fdr_alpha", Fraction(1, 2**1100), "a41e3f8b32290a1a518e0f0f482611913785182a9751f7dca176350e7c2e748d"),
    ("fdr_alpha", 5e-324, "ebc5bb387ce0cfdbf1f2b6ce31f8d5830f749fefe80bff758b10839d317dceb8"),
)


def _exact(value: float | Fraction | int) -> str:
    frac = Fraction(value)
    return f"{frac.numerator}/{frac.denominator}"


def _sieve_with(where: str, value: object) -> tuple[list[SieveVerdict], str]:
    if where == "discovery_p":
        return run_two_phase_sieve([HypothesisRecord("x", "x", value, 0.5)])  # type: ignore[arg-type]
    if where == "holdout_p":
        return run_two_phase_sieve([HypothesisRecord("x", "x", 0.5, value)])  # type: ignore[arg-type]
    return run_two_phase_sieve([HypothesisRecord("x", "x", 0.5, 0.5)], **{where: value})  # type: ignore[arg-type]


class TestFdrSieveParity(unittest.TestCase):
    """#447 builds fewer intermediate objects and keeps the verdicts, digests and errors of 4.1.0."""

    def test_digests_of_4_1_0_on_seeded_batches(self) -> None:
        for (seed, n), digests in _PARITY_DIGESTS.items():
            records = _parity_batch(seed, n)
            for (fdr_alpha, holdout_alpha), expected in zip(_PARITY_ALPHAS, digests, strict=True):
                with self.subTest(seed=seed, n=n, fdr_alpha=fdr_alpha, holdout_alpha=holdout_alpha):
                    verdicts, digest = run_two_phase_sieve(
                        records, fdr_alpha=fdr_alpha, holdout_alpha=holdout_alpha
                    )
                    self.assertEqual(digest, expected)
                    self.assertTrue(
                        verify_serialized_verdicts(
                            [asdict(v) for v in verdicts],
                            fdr_alpha_exact=_exact(fdr_alpha),
                            holdout_alpha_exact=_exact(holdout_alpha),
                            expected_digest=expected,
                            expected_records=records,
                        )
                    )

    def test_answers_of_4_1_0_to_edge_values(self) -> None:
        for where, value, message in _REJECTED:
            with self.subTest(where=where, value=value):
                with self.assertRaises(ValueError) as cm:
                    _sieve_with(where, value)
                self.assertEqual(str(cm.exception), message)
        for where, value, expected in _ACCEPTED:
            with self.subTest(where=where, value=value):
                self.assertEqual(_sieve_with(where, value)[1], expected)

    def test_equal_floats_are_ordered_by_their_exact_values(self) -> None:
        a, b = Fraction(1, 3) + Fraction(1, 10**30), Fraction(1, 3)
        self.assertEqual(float(a), float(b))
        verdicts, _ = run_two_phase_sieve([HypothesisRecord("a", "a", a), HypothesisRecord("b", "b", b)])
        # In the exact order b has rank 1 and a rank 2, so q(a) = a and q(b) = min(a, 2b) = a; an
        # order on the floats alone keeps a first and gives b to both.
        self.assertEqual([v.bh_q_exact for v in verdicts], [_exact(a), _exact(a)])

    def test_verifier_rejects_every_tampered_field(self) -> None:
        records = _parity_batch(9, 40)
        verdicts, digest = run_two_phase_sieve(records)
        self.assertEqual(
            {v.classification for v in verdicts},
            {"PROVED_THEOREM", "CONFIRMED_SIGNAL", "PENDING_HOLDOUT", "STATISTICAL_NOISE"},
        )
        rows = [asdict(v) for v in verdicts]
        alphas = {"fdr_alpha_exact": _exact(0.05), "holdout_alpha_exact": _exact(0.01)}
        self.assertTrue(verify_serialized_verdicts(rows, expected_digest=digest, **alphas))
        instead_of_none = {"holdout_p": 0.5, "holdout_p_exact": "1/2", "proof_ref": "forged"}
        for index, row in enumerate(rows):
            for key, value in row.items():
                forged: object
                if value is None:
                    forged = instead_of_none[key]
                elif type(value) is bool:
                    forged = not value
                elif type(value) is float:
                    forged = math.nextafter(value, -1.0 if value == 1.0 else 2.0)
                elif "/" in value:
                    num, den = value.split("/")
                    forged = f"{int(num) + 1}/{den}"
                else:
                    forged = value + "x"
                with self.subTest(index=index, key=key):
                    tampered = [dict(r) for r in rows]
                    tampered[index][key] = forged
                    self.assertFalse(verify_serialized_verdicts(tampered, expected_digest=digest, **alphas))
        # A proof_ref on an empirical row breaks the recomputation even without the digest.
        tampered = [dict(r) for r in rows]
        empirical = next(i for i, v in enumerate(verdicts) if v.classification != "PROVED_THEOREM")
        tampered[empirical]["proof_ref"] = "forged"
        self.assertFalse(verify_serialized_verdicts(tampered, **alphas))

    def test_q_values_are_those_of_the_step_up_rule(self) -> None:
        # q(p) = min(1, min of m t / #{p' <= t} over the values t >= p), which orders no ties.
        for seed, n in ((6, 60), (7, 300)):
            with self.subTest(seed=seed, n=n):
                records = [r for r in _parity_batch(seed, n) if not r.deterministic_proof]
                ps = [Fraction(r.discovery_p) for r in records]
                m = len(ps)
                at_most = {t: sum(1 for x in ps if x <= t) for t in set(ps)}
                expected = [
                    min([Fraction(1)] + [m * t / k for t, k in at_most.items() if t >= p])
                    for p in ps
                ]
                verdicts, _ = run_two_phase_sieve(records)
                self.assertEqual([v.bh_q_exact for v in verdicts], [_exact(q) for q in expected])


if __name__ == "__main__":
    unittest.main()
