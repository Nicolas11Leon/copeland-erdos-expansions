"""Reproducible consolidation of Papers 18-21 verifiers and OEIS tracking (B5.2 part 1, #364).

Runs the deterministic exact verifiers for Papers 18, 19, 20, and 21 (covering bounded
decimal irreducibles & coalescence, semiprime zeros g_b(pq)=0, Apollonius/Soddy integral
sphere packings in R^{2,1}/R^{3,1}, and power-tower Mobius scaling), masks volatile timings
via ``cross_validate_verifiers.mask``, seals both the verifiers bundle and full manifest
with SHA-256 digests, and renders JSON and Markdown from a single unified data structure.

Note: Full 10^9 campaign sweeps (§7–§8) remain tracked separately for Phase 2 of #364.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from cross_validate_verifiers import mask as mask_volatile_timings  # noqa: E402

PAPERS_18_21: tuple[tuple[str, str], ...] = (
    ("Paper 18", "papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py"),
    ("Paper 19", "papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py"),
    ("Paper 20", "papers/integral-sphere-packings-arithmetic/verify_paper20.py"),
    ("Paper 21", "papers/power-towers-mobius-scaling/verify_paper21.py"),
)

OEIS_DRAFTS: tuple[str, ...] = (
    "docs/oeis/pierce_champernowne.md",
    "docs/oeis/luroth_trap_family.md",
)

OEIS_PACKAGE: dict[str, object] = {
    "A403095": {
        "public_status": "Approved in OEIS",
        "description": "Engel expansion of the Copeland-Erdos constant",
    },
    "A403818": {
        "public_status": "Allocated in OEIS (public b-file pending editorial publication)",
        "author_submission_status": "Proposed with 500-term b-file and standalone Python program",
        "local_reproduced_terms": 500,
        "local_reproduced_sha256": "3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb",
        "description": "Pierce expansion of the Copeland-Erdos constant",
    },
    "ready_drafts": list(OEIS_DRAFTS),
}


def _run_verifier(label: str, rel_path: str) -> dict[str, object]:
    env = os.environ.copy()
    src_dir = str(ROOT / "src")
    existing = env.get("PYTHONPATH", "")
    parts = [x for x in existing.split(os.pathsep) if x] if existing else []
    if src_dir not in parts:
        env["PYTHONPATH"] = os.pathsep.join([src_dir, *parts])
    proc = subprocess.run(
        [sys.executable, str(ROOT / rel_path)],
        cwd=str(ROOT),
        env=env,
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


_SHA256_HEX_RE = re.compile(r"^[0-9a-f]{64}$")


def _validate_manifest(
    results: list[dict[str, object]],
    draft_paths: tuple[str, ...],
    *,
    root_dir: Path = ROOT,
) -> None:
    expected_pairs = set(PAPERS_18_21)
    seen_pairs: list[tuple[str, str]] = [
        (str(r.get("paper", "")), str(r.get("script", ""))) for r in results
    ]
    if len(results) != len(expected_pairs) or set(seen_pairs) != expected_pairs:
        raise RuntimeError(
            f"expected the exact 4 unique Papers 18-21 verifiers {sorted(expected_pairs)}, "
            f"got {seen_pairs}"
        )
    for r in results:
        rc = r.get("returncode")
        if type(rc) is not int or rc != 0:
            raise RuntimeError(f"verifier {r.get('script')} failed with returncode={rc!r}")
        lines = r.get("stdout_lines", 0)
        if type(lines) is not int or lines <= 0:
            raise RuntimeError(f"verifier {r.get('script')} produced empty stdout")
        sha = r.get("stdout_sha256", "")
        if type(sha) is not str or not _SHA256_HEX_RE.fullmatch(sha):
            raise RuntimeError(f"verifier {r.get('script')} missing valid 64-hex SHA-256 digest")
    if len(draft_paths) != len(OEIS_DRAFTS) or set(draft_paths) != set(OEIS_DRAFTS):
        raise RuntimeError(
            f"draft_paths mismatch: expected {sorted(OEIS_DRAFTS)}, got {list(draft_paths)}"
        )
    for rel in draft_paths:
        if not (root_dir / rel).is_file():
            raise FileNotFoundError(f"declared OEIS draft missing: {rel}")


def render_report_markdown(artifact: dict[str, object]) -> str:
    """Render the Markdown report strictly from the canonical JSON artifact."""
    oeis = artifact["oeis_package"]
    assert isinstance(oeis, dict)
    a403095 = oeis["A403095"]
    a403818 = oeis["A403818"]
    drafts = oeis["ready_drafts"]
    assert isinstance(a403095, dict) and isinstance(a403818, dict) and isinstance(drafts, list)
    results = artifact["papers_18_21"]
    assert isinstance(results, list)

    lines = [
        "# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)",
        "",
        f"- **ceexp version:** `{artifact['ceexp_version']}`",
        f"- **Verifiers bundle SHA-256:** `{artifact['bundle_sha256']}`",
        f"- **Full manifest SHA-256:** `{artifact['manifest_sha256']}`",
        "- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.",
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
            f"- **A403095:** {a403095['public_status']} — {a403095['description']}.",
            f"- **A403818:** Public status: {a403818['public_status']}. Author submission: {a403818['author_submission_status']}. Local reproduction: {a403818['local_reproduced_terms']} exact terms (`terms_sha256`: `{a403818['local_reproduced_sha256']}`).",
            "- **Ready drafts in `docs/oeis/`:** "
            + ", ".join(f"`{d}`" for d in drafts)
            + " (queued sequentially after A403818 publication).",
            "",
        ]
    )
    return "\n".join(lines)


def consolidate(
    *,
    out_dir: Path | None = None,
    runner: Callable[[str, str], dict[str, object]] = _run_verifier,
    papers: tuple[tuple[str, str], ...] = PAPERS_18_21,
    drafts: tuple[str, ...] = OEIS_DRAFTS,
    root_dir: Path = ROOT,
) -> dict[str, object]:
    """Run verifiers, validate manifest, and write unified JSON and Markdown artifacts."""
    results = [runner(label, rel) for label, rel in papers]
    _validate_manifest(results, drafts, root_dir=root_dir)
    bundle_sha = hashlib.sha256(
        json.dumps(results, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()

    oeis_copy = json.loads(json.dumps(OEIS_PACKAGE))
    oeis_copy["ready_drafts"] = list(drafts)

    base_manifest: dict[str, object] = {
        "campaign": "v4.1-B5.2-part1-papers-18-21-and-oeis",
        "ceexp_version": ceexp.__version__,
        "bundle_sha256": bundle_sha,
        "papers_18_21": results,
        "oeis_package": oeis_copy,
    }
    manifest_sha = hashlib.sha256(
        json.dumps(base_manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    artifact = dict(base_manifest)
    artifact["manifest_sha256"] = manifest_sha

    target_dir = (ROOT / "docs/auditorias") if out_dir is None else out_dir
    target_dir.mkdir(parents=True, exist_ok=True)
    cert_path = target_dir / "papers_18_21_bundle_certificate.json"
    report_path = target_dir / "papers_18_21_bundle_report.md"
    cert_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    report_path.write_text(render_report_markdown(artifact), encoding="utf-8")
    return artifact


def main(
    argv: Sequence[str] | None = None,
    *,
    committed_dir: Path | None = None,
) -> None:
    parser = argparse.ArgumentParser(description="Consolidate Papers 18-21 verifier bundle (B5.2, #364)")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify committed bundle JSON and Markdown match freshly generated output.",
    )
    args = parser.parse_args(argv)
    if args.check:
        import tempfile

        base_dir = (ROOT / "docs/auditorias") if committed_dir is None else committed_dir
        with tempfile.TemporaryDirectory() as td:
            tmp_dir = Path(td)
            consolidate(out_dir=tmp_dir)
            for name in ("papers_18_21_bundle_certificate.json", "papers_18_21_bundle_report.md"):
                committed = base_dir / name
                fresh = tmp_dir / name
                if not committed.is_file() or committed.read_text(encoding="utf-8") != fresh.read_text(encoding="utf-8"):
                    raise SystemExit(f"STALE ARTIFACT: {committed} does not match script output")
        print("OK: papers_18_21_bundle_certificate.json and papers_18_21_bundle_report.md are up to date")
        return

    artifact = consolidate()
    print("Wrote docs/auditorias/papers_18_21_bundle_certificate.json and docs/auditorias/papers_18_21_bundle_report.md")
    print(f"Bundle SHA-256:   {artifact['bundle_sha256']}")
    print(f"Manifest SHA-256: {artifact['manifest_sha256']}")


if __name__ == "__main__":
    main()
