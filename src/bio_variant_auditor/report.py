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
    """Build standalone HTML benchmark report (DocOnce Tactile Black style) for the portfolio repository."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig_specs = [
        ("fig1_normalization_and_diff_rescue.png", "Figure 1.", "Tan et al. normalization and diff false-negative rescue."),
        ("fig2_giab_stratification_and_gates.png", "Figure 2.", "Real GIAB HG002 v4.2.1 vs. CMRG v1.00 stratification and QG1-QG5 gates."),
        ("fig3_artifact_forensics_roc_vaf.png", "Figure 3.", "Artifact forensics: clean HG002 negative controls vs. controlled calibration spike-ins."),
        ("fig4_cli_throughput_and_architecture.png", "Figure 4.", "Constant-memory O(1)-RAM streaming throughput and integrated triage summary."),
    ]
    fig_html_blocks: list[str] = []
    for fname, label, cap in fig_specs:
        p = figures_dir / fname
        if p.exists():
            svg_name = Path(fname).with_suffix(".svg").name
            fig_html_blocks.append(
                f"<figure>"
                f"<img src='figures/{html.escape(fname)}' alt='{html.escape(label + ' ' + cap)}' />"
                f"<figcaption><b>{html.escape(label)}</b> {html.escape(cap)} "
                f"<a href='figures/{html.escape(svg_name)}' target='_blank'>[Vector SVG]</a></figcaption>"
                f"</figure>"
            )

    h1 = summary["hypotheses"]["H1"]
    h2 = summary["hypotheses"]["H2"]
    h3 = summary["hypotheses"]["H3"]
    tp = summary["throughput"]
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>bio-variant-auditor-cli (bva): Benchmark Report</title>
<style>
  *, *::before, *::after {{ box-sizing: border-box; }}
  html {{ scroll-behavior: smooth; }}
  body {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 16px;
    line-height: 1.58;
    color: #4f4f4f;
    background: #e7e7e7;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
    margin: 0 auto;
    padding: 44px 22px 56px;
    max-width: 760px;
  }}
  a {{ color: #d5000d; text-decoration: none; }}
  a:hover {{ color: #c5000c; text-decoration: underline; }}
  h1, h2, h3 {{ color: #303030; font-weight: bold; line-height: 1.25; }}
  h1 {{ font-size: 30px; margin: 0 0 12px; }}
  h2 {{ font-size: 22px; margin: 34px 0 10px; scroll-margin-top: 18px; }}
  h3 {{ font-size: 17px; margin: 22px 0 8px; }}
  p {{ margin: 10px 0 16px; text-align: justify; text-justify: inter-word; }}
  b, strong {{ font-weight: bold; color: #303030; }}
  code {{
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Courier New", monospace;
    font-size: 0.92em;
    color: #222;
    background: transparent;
    border: none;
    padding: 0;
    text-shadow: none;
  }}
  .doc-title-block {{ text-align: center; margin-bottom: 26px; }}
  .doc-title-block h1 {{ text-align: center; margin-bottom: 14px; }}
  .doc-author {{ font-size: 15px; color: #303030; margin: 4px 0; }}
  .doc-affiliation {{ font-size: 14px; color: #555; margin: 2px 0; }}
  .doc-date {{ font-size: 14px; color: #555; margin: 12px 0 0; }}
  .print-link {{
    margin-left: 10px; cursor: pointer; background: none; border: none;
    padding: 0; font: inherit; color: #d5000d; text-shadow: none;
  }}
  .print-link:hover {{ color: #c5000c; text-decoration: underline; }}
  .toc {{ margin: 18px 0 28px; }}
  .toc-links {{ line-height: 1.7; font-size: 15px; }}
  .alert {{
    padding: 12px 16px; margin: 18px 0 22px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.5);
    border: 1px solid #bababa; border-radius: 4px;
    color: #444; background-color: #f8f8f8;
    font-size: 15px; line-height: 1.55; text-align: justify; text-justify: inter-word;
  }}
  .table-wrap {{ width: 100%; overflow-x: auto; margin: 12px 0 22px; }}
  table {{
    width: 100%; border-collapse: collapse; border: 2px solid #d4d4d4;
    background: #f4f4f4; font-size: 13.5px; font-variant-numeric: tabular-nums; text-shadow: none;
  }}
  th, td {{ border: 2px solid #dcdcdc; padding: 6px 8px; text-align: center; color: #303030; vertical-align: middle; }}
  th {{ font-weight: 700; background: #ebebeb; white-space: nowrap; }}
  tbody tr:hover td {{ background: #ffffff; }}
  table.summary-grid .val {{ font-size: 15px; font-weight: bold; }}
  figure {{ margin: 22px 0 26px; padding: 10px; background: #f8f8f8; border: 2px solid #d4d4d4; text-align: center; }}
  figure img {{ display: block; max-width: 100%; height: auto; margin: 0 auto; background: #ffffff; cursor: zoom-in; }}
  figcaption {{ font-size: 13.5px; color: #4f4f4f; margin-top: 8px; text-align: left; line-height: 1.48; }}
  .badge {{
    display: inline-block; padding: 1px 6px; border-radius: 3px; font-size: 11px; font-weight: 700;
    white-space: nowrap; border: 1px solid #6b8e78; background: #e8f0eb; color: #21402d;
  }}
  footer {{ margin-top: 38px; padding-top: 16px; border-top: 1px solid #c6c6c6; font-size: 13px; color: #666; text-align: center; }}
  .lightbox {{
    position: fixed; inset: 0; z-index: 9999; display: none; align-items: center; justify-content: center;
    background: rgba(30, 30, 30, 0.88); padding: 20px; text-shadow: none;
  }}
  .lightbox.open {{ display: flex; }}
  .lightbox-inner {{
    max-width: 94vw; max-height: 92vh; background: #f8f8f8; border: 2px solid #bababa;
    border-radius: 4px; padding: 14px; display: flex; flex-direction: column; gap: 8px; position: relative;
  }}
  .lightbox-inner img {{ max-width: 100%; max-height: 76vh; object-fit: contain; background: #ffffff; cursor: zoom-out; }}
  .lightbox-caption {{ font-size: 13.5px; color: #303030; line-height: 1.45; }}
  .lightbox-close {{
    position: absolute; top: -13px; right: -13px; width: 30px; height: 30px; border-radius: 50%;
    border: 1px solid #999; background: #f8f8f8; color: #303030; font-size: 18px; line-height: 1; cursor: pointer;
  }}
  @media (max-width: 600px) {{
    body {{ padding: 24px 14px 40px; font-size: 15px; }}
    h1 {{ font-size: 24px; }}
    h2 {{ font-size: 19px; }}
    p, .alert {{ text-align: left; }}
  }}
  @media print {{
    body {{ background: #ffffff; color: #000000; text-shadow: none; max-width: none; padding: 0; font-size: 10pt; }}
    .print-link, .lightbox {{ display: none !important; }}
    figure, .alert, .table-wrap, tr {{ break-inside: avoid; }}
    h2, h3 {{ break-after: avoid; }}
    a {{ color: #000000; text-decoration: none; }}
  }}
</style>
</head>
<body>

<div class="doc-title-block">
  <h1>bio-variant-auditor-cli (<code>bva</code> v{html.escape(summary["tool_version"])})</h1>
  <p class="doc-author"><b>Mojtaba Rahmati</b> (<a href="mailto:mojtaba.rahmati.2001@gmail.com">mojtaba.rahmati.2001@gmail.com</a>)</p>
  <p class="doc-affiliation">Constant-Memory O(1)-RAM VCF Auditor &middot; Tan et al. (2015) Normalization &middot; BED Stratification &middot; Diff</p>
  <p class="doc-date">Reproducible Benchmark Report &middot; <button type="button" class="print-link" onclick="window.print()">Print / Save PDF</button></p>
</div>

<p>
<b>Summary.</b> This report evaluates <code>bva</code> v{html.escape(summary["tool_version"])} on real GRCh38 data (ClinVar <code>chr17+chr10</code>, GIAB <code>HG002 v4.2.1</code>, and <code>CMRG v1.00</code>) paired with a controlled calibration panel for <code>FILTER=PASS</code> artifacts. Normalization and contig canonicalization rescued <b>{h1["rescued_false_negatives"]:,} / {h1["expected_equivalent_alleles"]:,}</b> alleles ({h1["rescue_rate"]:.2%}) with {h1["false_merges_on_negative_control"]} false merges. Streaming throughput reached <b>{tp["max_variants_per_sec"]:,.0f} var/s</b> at <b>{tp["peak_tracemalloc_mb_at_max"]:.2f} MB</b> peak Python heap.
</p>

<div class="table-wrap">
  <table class="summary-grid" aria-label="Summary metrics">
    <thead>
      <tr>
        <th>H1 FN Rescued</th>
        <th>H2 Blind-Spot (CMRG vs. HG002)</th>
        <th>H3 Recall / Clean FPR</th>
        <th>Peak Throughput</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td class="val">{h1["rescued_false_negatives"]:,} / {h1["expected_equivalent_alleles"]:,} ({h1["rescue_rate"]:.2%})</td>
        <td class="val">{h2["cmrg_blindspot_rate"]:.2%} vs. {h2["hg002_chr17_10_blindspot_rate"]:.2%}</td>
        <td class="val">{h3["spikein_recall"]:.2%} / {h3["clean_hg002_fpr"]:.2%}</td>
        <td class="val">{tp["max_variants_per_sec"]:,.0f} var/s ({tp["peak_tracemalloc_mb_at_max"]:.2f} MB)</td>
      </tr>
    </tbody>
  </table>
</div>

<div class="toc">
  <h2 id="table_of_contents">Table of contents</h2>
  <div class="toc-links">
    <a href="#sec-1">1. Hypothesis benchmark results (H1-H3)</a><br>
    <a href="#sec-2">2. Benchmark figures</a><br>
  </div>
</div>

<h2 id="sec-1">1. Hypothesis benchmark results (H1-H3)</h2>
<div class="table-wrap">
  <table>
    <thead><tr><th>ID</th><th>Benchmark Scope</th><th>Key Result</th><th>Negative Control</th><th>Verdict</th></tr></thead>
    <tbody>
      <tr>
        <td><b>H1</b></td>
        <td>Real ClinVar chr17+chr10 ({h1["clinvar_records"]:,} recs) + chr-prefix/unnorm/multi-allelic test</td>
        <td>Naive Jaccard {h1["naive_jaccard"]:.4f} → Normalized {h1["normalized_jaccard"]:.4f} ({h1["rescued_false_negatives"]:,} FN rescued)</td>
        <td>{h1["false_merges_on_negative_control"]} false merges across {h1["negative_control_distinct_pairs"]:,} distinct allele pairs</td>
        <td><span class="badge">{html.escape(h1["verdict"])}</span></td>
      </tr>
      <tr>
        <td><b>H2</b></td>
        <td>Real GIAB CMRG v1.00 ({h2["cmrg_pass_variants"]:,} PASS) vs. HG002 v4.2.1 chr17+chr10 ({h2["hg002_chr17_10_pass_variants"]:,} PASS)</td>
        <td>CMRG LowMap/SegDup = {h2["cmrg_blindspot_rate"]:.2%} vs. HG002 = {h2["hg002_chr17_10_blindspot_rate"]:.2%} (OR = {h2["odds_ratio"]:.2f}, p {html.escape(h2.get("fisher_p_display", "< 1e-300"))})</td>
        <td>Ti/Tv: CMRG {h2["cmrg_titv"]:.2f} | HG002 {h2["hg002_chr17_10_titv"]:.2f}</td>
        <td><span class="badge">{html.escape(h2["verdict"])}</span></td>
      </tr>
      <tr>
        <td><b>H3</b></td>
        <td>Controlled Sensitivity Calibration Panel ({h3["spikein_total"]} injected PASS artifacts) vs. real clean HG002 ({h3["clean_hg002_n"]:,} SNVs)</td>
        <td>Artifact recall: {h3["spikein_detected"]}/{h3["spikein_total"]} ({h3["spikein_recall"]:.2%}) across SB/FFPE/8-oxoG</td>
        <td>Clean HG002 FPR = {h3["clean_hg002_fp"]}/{h3["clean_hg002_n"]:,} ({h3["clean_hg002_fpr"]:.2%})</td>
        <td><span class="badge">{html.escape(h3["verdict"])}</span></td>
      </tr>
    </tbody>
  </table>
</div>
<div class="alert">
  <b>Scope note.</b> H3 pairs real clean GIAB HG002 calls (negative control) with a <b>Controlled Sensitivity Calibration Panel</b> of synthetic <code>FILTER=PASS</code> FFPE, 8-oxoG, and strand-bias records; it is not a clinical FFPE tumor cohort. Default normalization operates in <code>trimmed_only</code> mode unless <code>--fasta</code> is supplied.
</div>

<h2 id="sec-2">2. Benchmark figures</h2>
{"".join(fig_html_blocks)}

<footer>
  Generated by <code>bio_variant_auditor.report.build_portfolio_html_report()</code><br>
  <a href="https://github.com/Mojtaba20011/bio-variant-auditor-cli">Source repository</a>
</footer>

<div id="lightbox" class="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure preview">
  <div class="lightbox-inner">
    <button type="button" class="lightbox-close" id="lightbox-close" aria-label="Close preview">&times;</button>
    <img id="lightbox-img" src="" alt="">
    <div id="lightbox-caption" class="lightbox-caption"></div>
  </div>
</div>

<script>
  (function () {{
    const lb = document.getElementById("lightbox");
    const lbImg = document.getElementById("lightbox-img");
    const lbCap = document.getElementById("lightbox-caption");
    const closeBtn = document.getElementById("lightbox-close");
    function close() {{ lb.classList.remove("open"); lbImg.src = ""; }}
    document.querySelectorAll("figure img").forEach((img) => {{
      img.addEventListener("click", () => {{
        lbImg.src = img.src;
        lbImg.alt = img.alt;
        const fig = img.closest("figure");
        const cap = fig ? fig.querySelector("figcaption") : null;
        lbCap.innerHTML = cap ? cap.innerHTML : "";
        lb.classList.add("open");
      }});
    }});
    lb.addEventListener("click", (e) => {{ if (e.target === lb || e.target === lbImg) close(); }});
    closeBtn.addEventListener("click", close);
    document.addEventListener("keydown", (e) => {{ if (e.key === "Escape") close(); }});
  }})();
</script>
</body>
</html>
"""
    output_path.write_text(doc, encoding="utf-8")
    return output_path
