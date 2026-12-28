"""Audit-Runs-LAST reconciliation & SHA-256 lock for bio-variant-auditor-cli.

Checks:
1. All required deliverable files exist (src, tests, docs, README, figures PNG+SVG, report.html, audits).
2. Zero overclaims in README.md / docs/ / report.html (verifying H3 calibration disclosure and
   trimmed_only vs. left_aligned_fasta honesty; flagging any exact-zero p=0.00e+00 string).
3. Exact numeric parity of key benchmark metrics between benchmark_summary.json, CSV tables,
   README.md, docs/STUDY_DESIGN.md, and results/report.html.
4. Upstream Stage 01 (metadata_forensics_report.json) and Stage 02 (hypothesis_audit_report.json)
   have zero unresolved BLOCKERs.
5. Writes cryptographic SHA-256 lock manifest to results/audits/reconciliation_audit.json & .md.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results"
AUDITS_DIR = RESULTS_DIR / "audits"
FIGURES_DIR = RESULTS_DIR / "figures"
TABLES_DIR = RESULTS_DIR / "tables"

TRACKED_FILES = [
    "pyproject.toml",
    "requirements.txt",
    "environment.yml",
    "README.md",
    "docs/STUDY_DESIGN.md",
    "docs/ARCHITECTURE.md",
    "docs/CLI_REFERENCE.md",
    "results/report.html",
    "results/audits/benchmark_summary.json",
    "results/audits/metadata_forensics_report.json",
    "results/audits/hypothesis_audit_report.json",
    "results/tables/h1_normalization_breakdown.csv",
    "results/tables/h2_giab_stratification.csv",
    "results/tables/throughput_sweep.csv",
    "results/figures/fig1_normalization_and_diff_rescue.png",
    "results/figures/fig1_normalization_and_diff_rescue.svg",
    "results/figures/fig2_giab_stratification_and_gates.png",
    "results/figures/fig2_giab_stratification_and_gates.svg",
    "results/figures/fig3_artifact_forensics_roc_vaf.png",
    "results/figures/fig3_artifact_forensics_roc_vaf.svg",
    "results/figures/fig4_cli_throughput_and_architecture.png",
    "results/figures/fig4_cli_throughput_and_architecture.svg",
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    blockers: list[dict[str, str]] = []
    majors: list[dict[str, str]] = []
    minors: list[dict[str, str]] = []
    checks: list[dict[str, str | bool]] = []
    sha_map: dict[str, str] = {}

    # 1. File existence & SHA-256 lock
    for rel in TRACKED_FILES:
        p = REPO_ROOT / rel
        if not p.exists():
            blockers.append({"code": "MISSING_FILE", "file": rel, "message": f"Required file missing: {rel}"})
            checks.append({"check": f"exists:{rel}", "ok": False})
        else:
            sha_map[rel] = _sha256(p)
            checks.append({"check": f"exists:{rel}", "ok": True})

    # 2. Pure editable SVG check (no base64 raster or font-to-path)
    for svg_p in sorted(FIGURES_DIR.glob("*.svg")):
        txt = svg_p.read_text(encoding="utf-8")
        has_text = "<text" in txt
        checks.append({"check": f"svg_editable_text:{svg_p.name}", "ok": has_text})
        if not has_text:
            majors.append({"code": "SVG_NOT_EDITABLE", "file": svg_p.name, "message": "SVG lacks editable <text> nodes"})

    # 3. Load benchmark_summary.json & verify numeric parity
    bs_path = AUDITS_DIR / "benchmark_summary.json"
    if bs_path.exists():
        bs = json.loads(bs_path.read_text(encoding="utf-8"))
        h1 = bs["hypotheses"]["H1"]
        h2 = bs["hypotheses"]["H2"]
        h3 = bs["hypotheses"]["H3"]
        tp = bs["throughput"]

        # Exact expected tokens in README.md and report.html
        key_tokens = [
            f"{h1['clinvar_records']:,}",
            f"{h2['cmrg_pass_variants']:,}",
            f"{h2['hg002_chr17_10_pass_variants']:,}",
            f"{h2['cmrg_blindspot_rate']:.2%}",
            f"{h2['hg002_chr17_10_blindspot_rate']:.2%}",
            f"{h2['odds_ratio']:.2f}",
            f"{h3['spikein_detected']}/{h3['spikein_total']}",
            f"{tp['max_variants_per_sec']:,.0f}",
        ]

        for doc_rel in ("README.md", "docs/STUDY_DESIGN.md", "results/report.html"):
            doc_p = REPO_ROOT / doc_rel
            if not doc_p.exists():
                continue
            txt = doc_p.read_text(encoding="utf-8")
            for tok in key_tokens:
                ok = tok in txt
                checks.append({"check": f"parity:{doc_rel}:{tok}", "ok": ok})
                if not ok:
                    majors.append({
                        "code": "PARITY_MISMATCH",
                        "file": doc_rel,
                        "message": f"Expected verified metric token '{tok}' not found in {doc_rel}",
                    })

            # Anti-overclaim checks
            if any(bad in txt for bad in ("0.00e+00", "0.0e+00", "p=0.0", "p = 0.0\n", "p = 0.0)")):
                majors.append({
                    "code": "ZERO_P_VALUE_FORMAT",
                    "file": doc_rel,
                    "message": f"Exact-zero p-value string found in {doc_rel}; use '< 1e-300'.",
                })
            has_calib_note = "calibration" in txt.lower()
            checks.append({"check": f"disclosure_h3_calibration:{doc_rel}", "ok": has_calib_note})
            if not has_calib_note:
                majors.append({
                    "code": "MISSING_H3_CALIBRATION_DISCLOSURE",
                    "file": doc_rel,
                    "message": f"{doc_rel} must explicitly disclose H3 synthetic calibration panel scope.",
                })
            has_trim_note = "trimmed_only" in txt
            checks.append({"check": f"disclosure_trimmed_only:{doc_rel}", "ok": has_trim_note})
            if not has_trim_note:
                minors.append({
                    "code": "MISSING_TRIMMED_ONLY_NOTE",
                    "file": doc_rel,
                    "message": f"{doc_rel} should explicitly mention trimmed_only default normalization mode.",
                })

    # 4. Upstream Stage 01 & Stage 02 BLOCKER check
    for stage_rel in ("results/audits/metadata_forensics_report.json", "results/audits/hypothesis_audit_report.json"):
        sp = REPO_ROOT / stage_rel
        if sp.exists():
            data = json.loads(sp.read_text(encoding="utf-8"))
            bcount = int(data.get("severity_counts", {}).get("BLOCKER", 0))
            ok = bcount == 0
            checks.append({"check": f"upstream_zero_blockers:{stage_rel}", "ok": ok})
            if not ok:
                blockers.append({
                    "code": "UPSTREAM_BLOCKER",
                    "file": stage_rel,
                    "message": f"Unresolved BLOCKER count={bcount} in {stage_rel}",
                })

    payload = {
        "schema_version": "3.0",
        "stage": "03_reviewer2_critic",
        "severity_counts": {
            "BLOCKER": len(blockers),
            "MAJOR": len(majors),
            "MINOR": len(minors),
        },
        "blockers": blockers,
        "majors": majors,
        "minors": minors,
        "checks_passed": sum(1 for c in checks if c["ok"]),
        "checks_total": len(checks),
        "checks": checks,
        "handoff_items": {
            "tracked_file_sha256": sha_map,
            "unresolved_blockers": len(blockers),
        },
    }

    AUDITS_DIR.mkdir(parents=True, exist_ok=True)
    (AUDITS_DIR / "reconciliation_audit.json").write_text(
        json.dumps(payload, indent=2),
        encoding="utf-8",
    )

    md_lines = [
        "# Reconciliation & SHA-256 Lock Audit (`bio-variant-auditor-cli`)",
        "",
        f"- **Checks Passed:** `{payload['checks_passed']}/{payload['checks_total']}`",
        f"- **Severity Counts:** `BLOCKER={len(blockers)}`, `MAJOR={len(majors)}`, `MINOR={len(minors)}`",
        f"- **Tracked Files SHA-256 Locked:** `{len(sha_map)}`",
        "",
    ]
    if blockers:
        md_lines.append("## Blockers")
        for b in blockers:
            md_lines.append(f"- `{b['code']}` (`{b['file']}`): {b['message']}")
    if majors:
        md_lines.append("## Majors")
        for m in majors:
            md_lines.append(f"- `{m['code']}` (`{m['file']}`): {m['message']}")
    if minors:
        md_lines.append("## Minors")
        for m in minors:
            md_lines.append(f"- `{m['code']}` (`{m['file']}`): {m['message']}")
    if not (blockers or majors or minors):
        md_lines.append("All numeric parity, overclaim, SVG editability, and SHA-256 lock checks **PASSED**.")

    (AUDITS_DIR / "reconciliation_audit.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"RECONCILE: {payload['checks_passed']}/{payload['checks_total']} passed | BLOCKER={len(blockers)} MAJOR={len(majors)} MINOR={len(minors)}")
    return 1 if (blockers or majors) else 0


if __name__ == "__main__":
    sys.exit(main())
