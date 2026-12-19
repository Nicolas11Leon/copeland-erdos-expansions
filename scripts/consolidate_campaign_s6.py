"""Reproducible consolidation of Scientific Campaign §6 with 2-phase FDR sieve (B5.1, #363).

Verifies Paper 19 (Wieferich & semiprime zeros g_b(pq) = 0) and Paper 21 (power towers
S_A = sum n^{-n}, Liouville transcendence, and Mobius scaling), executes a two-phase
discovery/holdout anti-mirage sieve, and seals all results with SHA-256 digests.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from cross_validate_verifiers import mask as mask_volatile_timings  # noqa: E402
from fdr_sieve import (  # noqa: E402
    HypothesisRecord,
    run_two_phase_sieve,
    two_sided_z_pvalue,
)


def _run_verifier(rel_path: str) -> dict[str, object]:
    p = ROOT / rel_path
    proc = subprocess.run(
        [sys.executable, str(p)],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    canonical_out = mask_volatile_timings(proc.stdout.strip())
    digest = hashlib.sha256(canonical_out.encode("utf-8")).hexdigest()
    return {
        "script": rel_path,
        "returncode": proc.returncode,
        "stdout_sha256": digest,
        "stdout_lines": len(canonical_out.splitlines()),
    }


def _prime_mod4_bias_pvalue(primes: list[int]) -> float:
    # Chebyshev bias sanity check: excess of p == 3 (mod 4) vs p == 1 (mod 4).
    odd = [p for p in primes if p > 2]
    c3 = sum(1 for p in odd if (p & 3) == 3)
    n = len(odd)
    z = (c3 - 0.5 * n) / (0.5 * (n**0.5))
    return two_sided_z_pvalue(z)


def main() -> None:
    v19 = _run_verifier("papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py")
    v21 = _run_verifier("papers/power-towers-mobius-scaling/verify_paper21.py")

    # Two-phase discovery (primes <= 200,000) vs disjoint holdout (200,000 < p <= 400,000)
    all_p = ceexp.primes_up_to(400_000)
    disc_p = [p for p in all_p if p <= 200_000]
    hold_p = [p for p in all_p if p > 200_000]

    # Example hypotheses demonstrating strict separation:
    records = [
        HypothesisRecord(
            "P19-THM-WIEFERICH",
            "g_b(p^2)=0 iff p is base-b Wieferich for prime p > b (Paper 19 Thm 2.1)",
            0.0,
            0.0,
            deterministic_proof=True,
        ),
        HypothesisRecord(
            "P19-COR-COPRIME-ORD",
            "g_b(pq)=0 (p,q>b) => gcd(ord_p(2), ord_q(2))=1 and d^2 CRT classes (Paper 19 Cor 2.3)",
            0.0,
            0.0,
            deterministic_proof=True,
        ),
        HypothesisRecord(
            "P21-THM-LIOUVILLE",
            "Power-tower series S_A = sum_{n in A} n^{-n} is Liouville/transcendental under Paper 21 Thm 2.2 divisibility and growth hypotheses",
            0.0,
            0.0,
            deterministic_proof=True,
        ),
        HypothesisRecord(
            "P21-THM-MOBIUS-EXACT",
            "Exact Mobius partial-quotient ratio g^2/(b*s^2) on base-b power towers (Paper 21 Thm 3.1)",
            0.0,
            0.0,
            deterministic_proof=True,
        ),
        HypothesisRecord(
            "S6-STAT-MOD4-HOLDOUT",
            "Disjoint holdout check on odd prime mod-4 excess (expected noise on disjoint tail)",
            _prime_mod4_bias_pvalue(disc_p),
            _prime_mod4_bias_pvalue(hold_p),
            deterministic_proof=False,
        ),
    ]

    verdicts, sieve_sha = run_two_phase_sieve(records, fdr_alpha=0.05, holdout_alpha=0.01)

    artifact = {
        "campaign": "v4.1-B5.1-section-6",
        "ceexp_version": ceexp.__version__,
        "verifiers": [v19, v21],
        "sieve_sha256": sieve_sha,
        "verdicts": [asdict(v) for v in verdicts],
    }
    cert_path = ROOT / "docs/auditorias/campaign_s6_certificate.json"
    cert_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    lines = [
        "# Campaign §6 Consolidation & Two-Phase Anti-Mirage Sieve Report (B5.1, #363)",
        "",
        f"- **ceexp version:** `{ceexp.__version__}`",
        f"- **Sieve SHA-256:** `{sieve_sha}`",
        "",
        "## 1. Verifier Digests (Deterministic Exact Oracles)",
        "",
        "| Script | Return code | Lines | `stdout` SHA-256 |",
        "| :--- | ---: | ---: | :--- |",
        f"| `{v19['script']}` | {v19['returncode']} | {v19['stdout_lines']} | `{v19['stdout_sha256']}` |",
        f"| `{v21['script']}` | {v21['returncode']} | {v21['stdout_lines']} | `{v21['stdout_sha256']}` |",
        "",
        "## 2. Two-Phase Sieve Classification (Proved vs. Confirmed vs. Noise)",
        "",
        "| ID | Classification | Phase-1 $p$ | BH $q$ | Phase-2 $p$ | Description |",
        "| :--- | :--- | ---: | ---: | ---: | :--- |",
    ]
    for v in verdicts:
        hp = "n/a" if v.holdout_p is None else f"{v.holdout_p:.3e}"
        lines.append(
            f"| `{v.hypothesis_id}` | **{v.classification}** | {v.discovery_p:.3e} | "
            f"{v.bh_q_value:.3e} | {hp} | {v.description} |"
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
    report_path = ROOT / "docs/auditorias/campaign_s6_report.md"
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {cert_path.relative_to(ROOT)} and {report_path.relative_to(ROOT)}")
    print(f"Sieve SHA-256: {sieve_sha}")


if __name__ == "__main__":
    main()
