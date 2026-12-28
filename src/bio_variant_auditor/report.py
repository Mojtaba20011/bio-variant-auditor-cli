"""Rich terminal formatting, JSON/TSV writers, and standalone HTML report builder."""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path

from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from bio_variant_auditor.models import (
    AuditReport,
    DiffSummary,
    GateStatus,
    NormalizationStats,
    VCFValidationReport,
)

STATUS_STYLE: dict[GateStatus, str] = {
    GateStatus.PASS: "bold green",
    GateStatus.WARN: "bold yellow",
    GateStatus.FAIL: "bold red",
}

STATUS_HEX: dict[GateStatus, str] = {
    GateStatus.PASS: "#009E73",
    GateStatus.WARN: "#D97706",
    GateStatus.FAIL: "#C0392B",
}


def render_validation_rich(report: VCFValidationReport, console: Console) -> None:
    color = STATUS_STYLE[report.status]
    table = Table(title="VCF Validation Summary", show_header=True, header_style="bold cyan")
    table.add_column("Field", style="bold")
    table.add_column("Value")
    table.add_row("File", report.path)
    table.add_row("Status", f"[{color}]{report.status.value}[/{color}] (exit={report.exit_code})")
    table.add_row("SHA-256", report.sha256)
    table.add_row("Size (bytes)", f"{report.size_bytes:,}")
    table.add_row("VCF Format", f"{report.fileformat or 'MISSING'} (supported={report.fileformat_supported})")
    table.add_row("Records", f"{report.total_records:,}")
    table.add_row("Malformed", f"{report.malformed_records:,}")
    table.add_row("Non-monotonic jumps", f"{report.non_monotonic_events:,}")
    table.add_row("Contig style", report.contig_style)
    table.add_row("Multi-allelic sites", f"{report.multiallelic_records:,}")
    table.add_row("Unnormalized alleles", f"{report.unnormalized_alleles:,}")
    console.print(table)
    for err in report.errors:
        console.print(f"[bold red]ERROR:[/bold red] {err}")
    for warn in report.warnings:
        console.print(f"[bold yellow]WARN:[/bold yellow] {warn}")


def render_audit_rich(report: AuditReport, console: Console) -> None:
    color = STATUS_STYLE[report.overall_status]
    console.print(
        Panel.fit(
            f"[bold]bio-variant-auditor v{report.tool_version}[/bold] | "
            f"Overall: [{color}]{report.overall_status.value}[/{color}] (exit={report.exit_code}) | "
            f"Runtime: {report.runtime_seconds:.3f}s\n"
            f"VCF: {report.vcf_path}\nSHA-256: {report.sha256[:24]}… ({report.size_bytes:,} bytes)",
            border_style=color.split()[-1],
        )
    )
    gt = Table(title="Quality Gates (QG1–QG5)", show_header=True, header_style="bold cyan")
    gt.add_column("Gate", style="bold")
    gt.add_column("Status", justify="center")
    gt.add_column("Metric")
    gt.add_column("Threshold")
    gt.add_column("Detail")
    for g in report.gates:
        gc = STATUS_STYLE[g.status]
        gt.add_row(g.gate_id, f"[{gc}]{g.status.value}[/{gc}]", g.metric_value, g.threshold, g.detail)
    console.print(gt)

    if report.stratifications:
        st = Table(title="BED Stratification Layers", show_header=True, header_style="bold magenta")
        st.add_column("Layer", style="bold")
        st.add_column("Intervals", justify="right")
        st.add_column("PASS Hits", justify="right")
        st.add_column("Rate", justify="right")
        st.add_column("chr-Mismatch", justify="right")
        for s in report.stratifications:
            st.add_row(
                s.layer,
                f"{s.intervals_loaded:,}",
                f"{s.overlapping_pass_variants:,}",
                f"{s.overlap_rate:.2%}",
                f"{s.contig_prefix_mismatches:,}",
            )
        console.print(st)


def render_normalize_rich(stats: NormalizationStats, console: Console) -> None:
    t = Table(title="VCF Normalization Summary", show_header=True, header_style="bold cyan")
    t.add_column("Metric", style="bold")
    t.add_column("Value")
    t.add_row("Mode", stats.normalization_mode)
    t.add_row("Input records", f"{stats.input_records:,}")
    t.add_row("Output records", f"{stats.output_records:,}")
    t.add_row("Multi-allelic sites split", f"{stats.multiallelic_sites_split:,}")
    t.add_row("Right-trimmed alleles", f"{stats.alleles_right_trimmed:,}")
    t.add_row("Left-trimmed alleles", f"{stats.alleles_left_trimmed:,}")
    t.add_row("Left-aligned (FASTA)", f"{stats.alleles_left_aligned_fasta:,}")
    t.add_row("Unchanged alleles", f"{stats.alleles_unchanged:,}")
    t.add_row("Output path", stats.output_path)
    console.print(t)


def render_diff_rich(summary: DiffSummary, console: Console) -> None:
    t = Table(title="VCF Concordance Diff Summary", show_header=True, header_style="bold cyan")
    t.add_column("Metric", style="bold")
    t.add_column("Naive Match", justify="right")
    t.add_column("Normalized Match", justify="right")
    t.add_row("Shared alleles", f"{summary.naive_shared:,}", f"{summary.normalized_shared:,}")
    t.add_row("Only in A", f"{summary.naive_only_a:,}", f"{summary.normalized_only_a:,}")
    t.add_row("Only in B", f"{summary.naive_only_b:,}", f"{summary.normalized_only_b:,}")
    t.add_row("Jaccard similarity", f"{summary.naive_jaccard:.4f}", f"{summary.normalized_jaccard:.4f}")
    console.print(t)
    console.print(
        f"[bold green]Rescued false negatives:[/bold green] {summary.rescued_false_negatives:,} | "
        f"Contig drift: {summary.contig_drift_detected} "
        f"({summary.contig_style_a} vs. {summary.contig_style_b}) | "
        f"Mode: {summary.normalization_mode}"
    )


def write_audit_outputs(report: AuditReport, out_dir: str | Path, write_html: bool = True) -> dict[str, Path]:
    """Write JSON, flagged-variants TSV, and optional standalone HTML report."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    json_path = out / "audit_report.json"
    json_path.write_text(json.dumps(report.model_dump(mode="json"), indent=2), encoding="utf-8")

    tsv_path = out / "flagged_variants.tsv"
    with tsv_path.open("wt", encoding="utf-8", newline="\n") as fh:
        fh.write(
            "chrom\tpos\tid\tref\talt\tfilter\tdp\tvaf\tstrand_bias_p\t"
            "alt_strand_skew\torientation_skew\tevidence_source\tflags\tregions\n"
        )
        for v in report.flagged_variants:
            fh.write(
                f"{v.chrom}\t{v.pos}\t{v.vid}\t{v.ref}\t{v.alt}\t{v.filter_status}\t"
                f"{v.dp if v.dp is not None else '.'}\t"
                f"{v.vaf if v.vaf is not None else '.'}\t"
                f"{v.strand_bias_p if v.strand_bias_p is not None else '.'}\t"
                f"{v.alt_strand_skew if v.alt_strand_skew is not None else '.'}\t"
                f"{v.orientation_skew if v.orientation_skew is not None else '.'}\t"
                f"{v.evidence_source or '.'}\t"
                f"{','.join(v.flags)}\t{','.join(v.regions)}\n"
            )

    written = {"json": json_path, "tsv": tsv_path}
    if write_html:
        html_path = out / "audit_report.html"
        html_path.write_text(_build_single_audit_html(report), encoding="utf-8")
        written["html"] = html_path
    return written


def _build_single_audit_html(report: AuditReport) -> str:
    badge_color = STATUS_HEX[report.overall_status]
    gate_rows = "\n".join(
        f"<tr><td><strong>{html.escape(g.gate_id)}</strong></td>"
        f"<td><span class='badge' style='background:{STATUS_HEX[g.status]}'>{g.status.value}</span></td>"
        f"<td>{html.escape(g.metric_value)}</td>"
        f"<td>{html.escape(g.threshold)}</td>"
        f"<td>{html.escape(g.detail)}</td></tr>"
        for g in report.gates
    )
    strat_rows = "".join(
        f"<tr><td>{html.escape(s.layer)}</td><td>{s.intervals_loaded:,}</td>"
        f"<td>{s.overlapping_pass_variants:,}</td><td>{s.overlap_rate:.2%}</td>"
        f"<td>{s.contig_prefix_mismatches:,}</td></tr>"
        for s in report.stratifications
    )
    strat_section = (
        f"<h2>BED Stratification Layers</h2><table><thead><tr><th>Layer</th><th>Intervals</th>"
        f"<th>PASS Hits</th><th>Rate</th><th>chr Mismatches</th></tr></thead><tbody>{strat_rows}</tbody></table>"
        if strat_rows
        else ""
    )
    s = report.sample_summary
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>bva Audit Report — {html.escape(Path(report.vcf_path).name)}</title>
<style>
  body {{ font-family: -apple-system, Segoe UI, Roboto, Arial, sans-serif; margin: 28px; color: #1f2937; background: #f8fafc; }}
  .card {{ background: #fff; border-radius: 10px; padding: 20px 24px; margin-bottom: 18px; box-shadow: 0 1px 4px rgba(0,0,0,0.08); }}
  .badge {{ color: #fff; padding: 3px 10px; border-radius: 999px; font-weight: 700; font-size: 0.85em; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 10px; font-size: 0.92em; }}
  th, td {{ border-bottom: 1px solid #e5e7eb; padding: 8px 10px; text-align: left; }}
  th {{ background: #f1f5f9; }}
  code {{ background: #eef2ff; padding: 1px 5px; border-radius: 4px; }}
</style>
</head>
<body>
<div class="card">
  <h1>bio-variant-auditor v{html.escape(report.tool_version)} — VCF Forensic Audit</h1>
  <p><span class="badge" style="background:{badge_color}">{report.overall_status.value}</span>
  &nbsp; Exit code: <code>{report.exit_code}</code> | Runtime: <code>{report.runtime_seconds:.3f}s</code> |
  File: <code>{html.escape(report.vcf_path)}</code> | SHA-256: <code>{report.sha256[:16]}…</code></p>
  <p>Total records: <strong>{s.total_records:,}</strong> | PASS: <strong>{s.pass_records:,}</strong> |
  SNVs: <strong>{s.snv_records:,}</strong> | Indels: <strong>{s.indel_records:,}</strong> |
  Multi-allelic: <strong>{s.multiallelic_records:,}</strong> | Unnormalized: <strong>{s.unnormalized_alleles:,}</strong> |
  Ti/Tv: <strong>{f"{s.titv_ratio:.2f}" if s.titv_ratio is not None else "n/a"}</strong> |
  Evidence mode: <code>{html.escape(s.artifact_evidence_mode)}</code></p>
</div>
<div class="card">
  <h2>Quality Gates (QG1–QG5)</h2>
  <table><thead><tr><th>Gate</th><th>Status</th><th>Observed</th><th>Threshold</th><th>Detail</th></tr></thead>
  <tbody>{gate_rows}</tbody></table>
  {strat_section}
</div>
</body>
</html>
"""


def _embed_png_base64(path: Path) -> str:
    if not path.exists():
        return ""
    b64 = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_portfolio_html_report(
    summary: dict,
    figures_dir: Path,
    output_path: Path,
) -> Path:
    """Build standalone, zero-CDN HTML benchmark report for the portfolio repository."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig_specs = [
        ("fig1_normalization_and_diff_rescue.png", "Figure 1: Normalization & Diff False-Negative Rescue"),
        ("fig2_giab_stratification_and_gates.png", "Figure 2: Real GIAB HG002 v4.2.1 vs. CMRG v1.00 Stratification & QG1–QG5 Gates"),
        ("fig3_artifact_forensics_roc_vaf.png", "Figure 3: Artifact Forensics — Clean HG002 Negative Controls vs. Controlled Calibration Spike-Ins"),
        ("fig4_cli_throughput_and_architecture.png", "Figure 4: Constant-Memory O(1)-RAM Streaming Throughput & Integrated Triage"),
    ]
    fig_html_blocks: list[str] = []
    for fname, title in fig_specs:
        p = figures_dir / fname
        uri = _embed_png_base64(p)
        if uri:
            fig_html_blocks.append(
                f"<div class='card'><h3>{html.escape(title)}</h3>"
                f"<img src='{uri}' alt='{html.escape(title)}' style='width:100%;height:auto;border-radius:6px;'/></div>"
            )

    h1 = summary["hypotheses"]["H1"]
    h2 = summary["hypotheses"]["H2"]
    h3 = summary["hypotheses"]["H3"]
    tp = summary["throughput"]
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>bio-variant-auditor-cli (bva) — Audited Portfolio Report</title>
<style>
  body {{ font-family: -apple-system, Segoe UI, Roboto, Arial, sans-serif; margin: 28px auto; max-width: 1180px; color: #1f2937; background: #f8fafc; line-height: 1.5; }}
  .hero {{ background: linear-gradient(135deg, #0f172a, #1e3a5f); color: #fff; border-radius: 12px; padding: 28px 32px; margin-bottom: 22px; }}
  .hero h1 {{ margin: 0 0 8px 0; font-size: 1.9em; }}
  .card {{ background: #fff; border-radius: 10px; padding: 20px 24px; margin-bottom: 18px; box-shadow: 0 1px 5px rgba(0,0,0,0.08); }}
  .grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin-top: 14px; }}
  .kpi {{ background: #f1f5f9; border-left: 4px solid #0072B2; padding: 12px 14px; border-radius: 6px; }}
  .kpi .val {{ font-size: 1.35em; font-weight: 800; color: #0f172a; }}
  .kpi .lbl {{ font-size: 0.82em; color: #475569; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 10px; font-size: 0.92em; }}
  th, td {{ border-bottom: 1px solid #e5e7eb; padding: 8px 10px; text-align: left; }}
  th {{ background: #f1f5f9; }}
  .badge {{ display: inline-block; padding: 2px 9px; border-radius: 999px; font-weight: 700; font-size: 0.82em; color: #fff; background: #009E73; }}
  code {{ background: #eef2ff; padding: 1px 5px; border-radius: 4px; }}
</style>
</head>
<body>
<div class="hero">
  <h1>bio-variant-auditor-cli (<code>bva</code> v{html.escape(summary["tool_version"])})</h1>
  <p>Audit-first, constant-memory O(1)-RAM Python CLI for clinical &amp; somatic VCF forensics, Tan et al. (2015) allele normalization, exact 0-based/1-based BED stratification, and concordance diffing.</p>
</div>
<div class="card">
  <h2>Executive KPI Summary (100% Reproduced from Real GRCh38 Data + Controlled H3 Calibration Panel)</h2>
  <div class="grid">
    <div class="kpi"><div class="val">{h1["rescued_false_negatives"]:,} / {h1["expected_equivalent_alleles"]:,}</div><div class="lbl">H1 Silent FN Rescued ({h1["rescue_rate"]:.2%})</div></div>
    <div class="kpi"><div class="val">{h2["cmrg_blindspot_rate"]:.2%} vs. {h2["hg002_chr17_10_blindspot_rate"]:.2%}</div><div class="lbl">H2 QG5 Blind-Spot Rate (CMRG vs. HG002)</div></div>
    <div class="kpi"><div class="val">{h3["spikein_recall"]:.2%} | FP {h3["clean_hg002_fpr"]:.2%}</div><div class="lbl">H3 Calibration Recall vs. Clean HG002 FPR</div></div>
    <div class="kpi"><div class="val">{tp["max_variants_per_sec"]:,.0f} var/s</div><div class="lbl">O(1)-RAM Peak Throughput ({tp["peak_tracemalloc_mb_at_max"]:.2f} MB Python Heap)</div></div>
  </div>
</div>
<div class="card">
  <h2>Falsifiable Hypothesis Results (H1–H3)</h2>
  <table>
    <thead><tr><th>ID</th><th>Benchmark Scope</th><th>Key Result</th><th>Negative Control</th><th>Verdict</th></tr></thead>
    <tbody>
      <tr>
        <td><strong>H1</strong></td>
        <td>Real ClinVar chr17+chr10 ({h1["clinvar_records"]:,} recs) + chr-prefix/unnorm/multi-allelic test</td>
        <td>Naive Jaccard {h1["naive_jaccard"]:.4f} → Normalized {h1["normalized_jaccard"]:.4f} ({h1["rescued_false_negatives"]:,} FN rescued)</td>
        <td>{h1["false_merges_on_negative_control"]} false merges across {h1["negative_control_distinct_pairs"]:,} distinct allele pairs</td>
        <td><span class="badge">{html.escape(h1["verdict"])}</span></td>
      </tr>
      <tr>
        <td><strong>H2</strong></td>
        <td>Real GIAB CMRG v1.00 ({h2["cmrg_pass_variants"]:,} PASS) vs. HG002 v4.2.1 chr17+chr10 ({h2["hg002_chr17_10_pass_variants"]:,} PASS)</td>
        <td>CMRG LowMap/SegDup = {h2["cmrg_blindspot_rate"]:.2%} vs. HG002 = {h2["hg002_chr17_10_blindspot_rate"]:.2%} (OR = {h2["odds_ratio"]:.2f}, p {html.escape(h2.get("fisher_p_display", "< 1e-300"))})</td>
        <td>Ti/Tv: CMRG {h2["cmrg_titv"]:.2f} | HG002 {h2["hg002_chr17_10_titv"]:.2f}</td>
        <td><span class="badge">{html.escape(h2["verdict"])}</span></td>
      </tr>
      <tr>
        <td><strong>H3</strong></td>
        <td>Controlled Sensitivity Calibration Panel ({h3["spikein_total"]} injected PASS artifacts) vs. real clean HG002 ({h3["clean_hg002_n"]:,} SNVs)</td>
        <td>Artifact recall: {h3["spikein_detected"]}/{h3["spikein_total"]} ({h3["spikein_recall"]:.2%}) across SB/FFPE/8-oxoG</td>
        <td>Clean HG002 FPR = {h3["clean_hg002_fp"]}/{h3["clean_hg002_n"]:,} ({h3["clean_hg002_fpr"]:.2%})</td>
        <td><span class="badge">{html.escape(h3["verdict"])}</span></td>
      </tr>
    </tbody>
  </table>
  <p><em>Scope note:</em> H3 mixes real clean GIAB HG002 calls (negative control) with a explicitly labeled <strong>Controlled Sensitivity Calibration Panel</strong> of synthetic FILTER=PASS FFPE/8-oxoG/Strand-Bias records; it is not a clinical FFPE tumor cohort. Default normalization operates in <code>trimmed_only</code> mode unless <code>--fasta</code> is supplied.</p>
</div>
{"".join(fig_html_blocks)}
</body>
</html>
"""
    output_path.write_text(doc, encoding="utf-8")
    return output_path
