"""Reproducible consolidation of Scientific Campaign §6 (fast verifier scope, B5.1 part 1, #363).

Verifies Paper 19 (fast verifier up to 10^7: Wieferich & semiprime zeros g_b(pq) = 0) and
Paper 21 (power towers S_A = sum n^{-n}, Liouville transcendence, and Mobius scaling),
executes the two-phase exact-rational anti-mirage sieve with explicit sample sizes, and
seals all results with deterministic SHA-256 digests.

Note: The full partitioned 10^{10}+ semiprime census referenced in #363 is outside this
fast verifier consolidation and remains tracked for Phase 2.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import asdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from cross_validate_verifiers import mask as mask_volatile_timings  # noqa: E402
from fdr_sieve import (  # noqa: E402
    SIEVE_SCHEMA_VERSION,
    HypothesisRecord,
    run_two_phase_sieve,
    two_sided_z_pvalue,
    verify_serialized_verdicts,
)

FDR_ALPHA = Fraction(1, 20)
HOLDOUT_ALPHA = Fraction(1, 100)


def _run_verifier(rel_path: str, scope: str) -> dict[str, object]:
    p = ROOT / rel_path
    env = os.environ.copy()
    src_dir = str(ROOT / "src")
    existing = env.get("PYTHONPATH", "")
    parts = [x for x in existing.split(os.pathsep) if x] if existing else []
    if src_dir not in parts:
        env["PYTHONPATH"] = os.pathsep.join([src_dir, *parts])
    proc = subprocess.run(
        [sys.executable, str(p)],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    canonical_out = mask_volatile_timings(proc.stdout.strip())
    digest = hashlib.sha256(canonical_out.encode("utf-8")).hexdigest()
    return {
        "script": rel_path,
        "scope": scope,
        "returncode": proc.returncode,
        "stdout_sha256": digest,
        "stdout_lines": len(canonical_out.splitlines()),
    }


def _prime_mod4_bias_pvalue(primes: list[int]) -> tuple[float, int, int]:
    # Two-sided normal approximation to odd prime mod-4 excess (empirical check).
    odd = [p for p in primes if p > 2]
    c3 = sum(1 for p in odd if (p & 3) == 3)
    n = len(odd)
    z = (c3 - 0.5 * n) / (0.5 * (n**0.5))
    return two_sided_z_pvalue(z), n, c3


def _md_cell(text: str) -> str:
    """Escape pipe characters and newlines so a cell never breaks Markdown table columns."""
    return text.replace("|", "\\|").replace("\n", " ")


def build_s6_artifacts() -> tuple[dict[str, object], str]:
    v19 = _run_verifier(
        "papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py",
        "fast verifier sweep up to 10^7 (full 10^10+ census tracked separately for Phase 2)",
    )
    v21 = _run_verifier(
        "papers/power-towers-mobius-scaling/verify_paper21.py",
        "exact verification of Paper 21 power-tower & Mobius theorems",
    )

    # Disjoint two-phase sample: discovery (odd primes <= 200,000) vs holdout (200,000 < p <= 400,000)
    all_p = ceexp.primes_up_to(400_000)
    disc_p = [p for p in all_p if p <= 200_000]
    hold_p = [p for p in all_p if p > 200_000]
    disc_pval, disc_n, disc_c3 = _prime_mod4_bias_pvalue(disc_p)
    hold_pval, hold_n, hold_c3 = _prime_mod4_bias_pvalue(hold_p)

    records = [
        HypothesisRecord(
            "P19-INTRO-WIEFERICH",
            "For integer base b >= 2 and prime p > b, `g_b(p^2) = 0` iff `b^(p-1) == 1 (mod p^2)` (p is base-b Wieferich)",
            Fraction(0, 1),
            Fraction(0, 1),
            deterministic_proof=True,
            proof_ref="papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex#L60 (Introduction; p > b essential)",
        ),
        HypothesisRecord(
            "P19-COR-COPRIME-ORD",
            "For distinct odd primes p != q and `d = gcd(p-1, q-1)`: `g_b(pq) = 0` with `b < min(p, q)` implies `2^((p-1)/d) == 1 (mod p)`, `2^((q-1)/d) == 1 (mod q)`, and `gcd(ord_p(2), ord_q(2)) = 1`; across all residue classes `b mod pq`, the reciprocal CRT system has exactly `d^2` solutions iff both congruences `2^((p-1)/d) == 1 (mod p)` and `2^((q-1)/d) == 1 (mod q)` hold simultaneously (0 otherwise), and each representative in `2 <= b < min(p, q)` gives `g_b(pq) = 0`",
            Fraction(0, 1),
            Fraction(0, 1),
            deterministic_proof=True,
            proof_ref="papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex#cor:coprime-order (Corollary 2.3)",
        ),
        HypothesisRecord(
            "P21-THM-LIOUVILLE",
            "Under the divisibility-chain and super-exponential growth hypothesis `Lambda = infinity` of Paper 21 Theorem 2.1 (and Corollary 2.2 for primorials and factorials), `S_A = sum_{n in A} n^(-n)` has exact Engel representation and is a Liouville transcendental number",
            Fraction(0, 1),
            Fraction(0, 1),
            deterministic_proof=True,
            proof_ref="papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex#thm:power-tower (Theorem 2.1; Corollary 2.2 cor:liouville)",
        ),
        HypothesisRecord(
            "P21-THM-MOBIUS-ASYMPTOTIC",
            "Under the hypotheses of Paper 21, Theorem 3.1, if `beta = b*alpha - r/s` (`gcd(r,s) = 1`, `s >= 1`), `g = gcd(b*s*p - r*q, s*q)` divides `b*s^2`, and the next partial quotient `A` of `alpha` satisfies `A > 2*b*s^2/g^2`, then the reduced transformed convergent has next partial quotient `B` with `B/A = g^2/(b*s^2) + O(1/A)` and exact integer bound `-2*b*s^2 < b*s^2*B - g^2*A < 2*g^2`",
            Fraction(0, 1),
            Fraction(0, 1),
            deterministic_proof=True,
            proof_ref="papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex#thm:mobius-m01 (Theorem 3.1)",
        ),
        HypothesisRecord(
            "S6-STAT-MOD4-HOLDOUT",
            "Disjoint holdout check on odd prime mod-4 excess (two-sided normal approx., expected noise on disjoint tail)",
            disc_pval,
            hold_pval,
            deterministic_proof=False,
        ),
    ]

    verdicts, sieve_sha = run_two_phase_sieve(
        records, fdr_alpha=FDR_ALPHA, holdout_alpha=HOLDOUT_ALPHA
    )
    verdicts_dicts = [asdict(v) for v in verdicts]
    fdr_alpha_str = f"{FDR_ALPHA.numerator}/{FDR_ALPHA.denominator}"
    hold_alpha_str = f"{HOLDOUT_ALPHA.numerator}/{HOLDOUT_ALPHA.denominator}"
    if not verify_serialized_verdicts(
        verdicts_dicts,
        fdr_alpha_exact=fdr_alpha_str,
        holdout_alpha_exact=hold_alpha_str,
        expected_digest=sieve_sha,
        expected_records=records,
    ):
        raise RuntimeError("serialized sieve verdicts failed exact round-trip verification")

    artifact: dict[str, object] = {
        "campaign": "v4.1-B5.1-part1-section-6-fast-verifiers",
        "ceexp_version": ceexp.__version__,
        "sieve_schema_version": SIEVE_SCHEMA_VERSION,
        "fdr_alpha_exact": fdr_alpha_str,
        "holdout_alpha_exact": hold_alpha_str,
        "empirical_sample": {
            "model": "two-sided normal approximation via math.erfc on odd primes mod 4",
            "discovery_range": "2 < p <= 200000",
            "discovery_n": disc_n,
            "discovery_mod4_3": disc_c3,
            "holdout_range": "200000 < p <= 400000",
            "holdout_n": hold_n,
            "holdout_mod4_3": hold_c3,
        },
        "verifiers": [v19, v21],
        "sieve_sha256": sieve_sha,
        "verdicts": verdicts_dicts,
    }

    lines = [
        "# Campaign §6 Consolidation & Two-Phase Anti-Mirage Sieve Report (B5.1 part 1, #363)",
        "",
        f"- **ceexp version:** `{ceexp.__version__}`",
        f"- **Sieve schema:** `v{SIEVE_SCHEMA_VERSION}` (`fdr_alpha = {fdr_alpha_str}`, `holdout_alpha = {hold_alpha_str}`)",
        f"- **Sieve SHA-256:** `{sieve_sha}`",
        f"- **Empirical holdout sample:** discovery $N_1 = {disc_n}$ ($2 < p \\le 200{{,}}000$, $c_3 = {disc_c3}$), holdout $N_2 = {hold_n}$ ($200{{,}}000 < p \\le 400{{,}}000$, $c_3 = {hold_c3}$), two-sided normal approximation via `math.erfc`.",
        "- **Scope note:** This consolidation covers the fast deterministic verifiers (`verify_paper19.py` up to $10^7$ and `verify_paper21.py`). The full partitioned $10^{10}+$ semiprime census remains open for Phase 2 of #363.",
        "",
        "## 1. Verifier Digests (Deterministic Exact Oracles)",
        "",
        "| Script | Scope | Return code | Lines | `stdout` SHA-256 |",
        "| :--- | :--- | ---: | ---: | :--- |",
        f"| `{v19['script']}` | {v19['scope']} | {v19['returncode']} | {v19['stdout_lines']} | `{v19['stdout_sha256']}` |",
        f"| `{v21['script']}` | {v21['scope']} | {v21['returncode']} | {v21['stdout_lines']} | `{v21['stdout_sha256']}` |",
        "",
        "## 2. Two-Phase Sieve Classification (Proved vs. Confirmed vs. Pending vs. Noise)",
        "",
        "| ID | Classification | Phase-1 $p$ | BH $q$ | Phase-2 $p$ | Proof Ref / Description |",
        "| :--- | :--- | ---: | ---: | ---: | :--- |",
    ]
    for v in verdicts:
        ref = f" [{v.proof_ref}]" if v.proof_ref else ""
        if v.classification == "PROVED_THEOREM":
            p1_str, q_str, hp_str = "N/A", "N/A", "N/A"
        else:
            p1_str = f"{v.discovery_p:.3e}"
            q_str = f"{v.bh_q_value:.3e}"
            hp_str = "N/A" if v.holdout_p is None else f"{v.holdout_p:.3e}"
        desc_cell = _md_cell(f"{v.description}{ref}")
        lines.append(
            f"| `{v.hypothesis_id}` | **{v.classification}** | {p1_str} | "
            f"{q_str} | {hp_str} | {desc_cell} |"
        )
    lines.extend(
        [
            "",
            "## 3. Open Conjectures (Separated from Proved Theorems)",
            "",
            "- Infinitude of base-$b$ Wieferich primes and semiprime zeros $g_b(pq) = 0$ for fixed $b$ (Paper 19).",
            "- Infinitude of super-Wieferich primes and full density characterization of squarefree $g_b(pqr) = 0$.",
            "- Non-boundedness of partial quotients of $\\sigma_k$ beyond certified finite exponential injections (Paper 21).",
            "",
        ]
    )
    return artifact, "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Consolidate Campaign §6 fast verifiers (B5.1, #363)")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify committed JSON certificate and Markdown report match freshly generated output.",
    )
    args = parser.parse_args(argv)

    artifact, report_text = build_s6_artifacts()
    cert_text = json.dumps(artifact, indent=2, sort_keys=True) + "\n"
    cert_path = ROOT / "docs/auditorias/campaign_s6_certificate.json"
    report_path = ROOT / "docs/auditorias/campaign_s6_report.md"

    if args.check:
        if not cert_path.is_file() or cert_path.read_text(encoding="utf-8") != cert_text:
            raise SystemExit(f"STALE ARTIFACT: {cert_path.relative_to(ROOT)} does not match script output")
        if not report_path.is_file() or report_path.read_text(encoding="utf-8") != report_text:
            raise SystemExit(f"STALE ARTIFACT: {report_path.relative_to(ROOT)} does not match script output")
        print(f"OK: {cert_path.relative_to(ROOT)} and {report_path.relative_to(ROOT)} are up to date")
        return

    cert_path.write_text(cert_text, encoding="utf-8")
    report_path.write_text(report_text, encoding="utf-8")
    print(f"Wrote {cert_path.relative_to(ROOT)} and {report_path.relative_to(ROOT)}")
    print(f"Sieve SHA-256: {artifact['sieve_sha256']}")


if __name__ == "__main__":
    main()
