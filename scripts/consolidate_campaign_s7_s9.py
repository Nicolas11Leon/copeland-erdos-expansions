"""Reproducible consolidation of Campaign §7-§9 and Papers 18-21 verifiers (B5.2, #364).

Runs the deterministic exact verifiers for Papers 18, 19, 20, and 21 (covering bounded
decimal irreducibles & coalescence, semiprime zeros g_b(pq)=0, Apollonius/Soddy integral
sphere packings in R^{2,1}/R^{3,1}, and power-tower Mobius scaling), records SHA-256
digests for every verifier, and summarizes OEIS submission readiness (#204).
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from cross_validate_verifiers import mask as mask_volatile_timings  # noqa: E402

PAPERS_18_21 = [
    ("Paper 18", "papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py"),
    ("Paper 19", "papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py"),
    ("Paper 20", "papers/integral-sphere-packings-arithmetic/verify_paper20.py"),
    ("Paper 21", "papers/power-towers-mobius-scaling/verify_paper21.py"),
]


def _run_verifier(label: str, rel_path: str) -> dict[str, object]:
    proc = subprocess.run(
        [sys.executable, str(ROOT / rel_path)],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    canonical_out = mask_volatile_timings(proc.stdout.strip())
    digest = hashlib.sha256(canonical_out.encode("utf-8")).hexdigest()
    return {
        "paper": label,
        "script": rel_path,
        "returncode": proc.returncode,
        "stdout_lines": len(canonical_out.splitlines()),
        "stdout_sha256": digest,
    }


OEIS_DRAFTS = (
    "docs/oeis/pierce_champernowne.md",
    "docs/oeis/luroth_trap_family.md",
)


def _validate_manifest(results: list[dict[str, object]], draft_paths: tuple[str, ...]) -> None:
    if len(results) != 4:
        raise RuntimeError(f"expected exactly 4 verifiers (Papers 18-21), got {len(results)}")
    for r in results:
        if int(r["stdout_lines"]) <= 0:  # type: ignore[arg-type]
            raise RuntimeError(f"verifier {r['script']} produced empty stdout")
    for rel in draft_paths:
        if not (ROOT / rel).is_file():
            raise FileNotFoundError(f"declared OEIS draft missing: {rel}")


def main() -> None:
    results = [_run_verifier(label, rel) for label, rel in PAPERS_18_21]
    _validate_manifest(results, OEIS_DRAFTS)
    bundle_sha = hashlib.sha256(
        json.dumps(results, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()

    artifact = {
        "campaign": "v4.1-B5.2-sections-7-to-9-and-papers-18-21",
        "ceexp_version": ceexp.__version__,
        "bundle_sha256": bundle_sha,
        "papers_18_21": results,
        "oeis_package": {
            "A403095": "Approved (Engel expansion of the Copeland-Erdos constant)",
            "A403818": "Assigned / proposed with 500-term b-file (Pierce expansion of the Copeland-Erdos constant)",
            "ready_drafts": list(OEIS_DRAFTS),
        },
    }
    cert_path = ROOT / "docs/auditorias/campaign_s7_s9_certificate.json"
    cert_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    lines = [
        "# Campaign §7–§9 Consolidation, Papers 18–21 Verification & OEIS Package (B5.2, #364)",
        "",
        f"- **ceexp version:** `{ceexp.__version__}`",
        f"- **Bundle SHA-256:** `{bundle_sha}`",
        "",
        "## 1. Papers 18–21 Deterministic Verifiers",
        "",
        "| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |",
        "| :--- | :--- | ---: | ---: | :--- |",
    ]
    for r in results:
        lines.append(
            f"| {r['paper']} | `{r['script']}` | {r['returncode']} | "
            f"{r['stdout_lines']} | `{r['stdout_sha256']}` |"
        )
    lines.extend(
        [
            "",
            "## 2. OEIS Submission Package Status (#204)",
            "",
            "- **A403095:** Approved — Engel expansion of the Copeland–Erdős constant.",
            "- **A403818:** Proposed (with 500-term b-file and pure-Python program) — Pierce expansion of the Copeland–Erdős constant.",
            "- **Ready drafts in `docs/oeis/`:** `pierce_champernowne.md`, `luroth_trap_family.md` (queued sequentially after A403818 approval).",
            "",
        ]
    )
    report_path = ROOT / "docs/auditorias/campaign_s7_s9_report.md"
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {cert_path.relative_to(ROOT)} and {report_path.relative_to(ROOT)}")
    print(f"Bundle SHA-256: {bundle_sha}")


if __name__ == "__main__":
    main()
