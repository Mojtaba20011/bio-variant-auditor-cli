"""Typer CLI entrypoint (`bva` / `bio-variant-auditor`) with deterministic CI exit codes."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Annotated, Literal

import typer
from rich.console import Console

from bio_variant_auditor import __version__
from bio_variant_auditor.diff import diff_vcfs
from bio_variant_auditor.forensics import audit_vcf
from bio_variant_auditor.models import AuditThresholds
from bio_variant_auditor.normalize import normalize_vcf_file
from bio_variant_auditor.report import (
    render_audit_rich,
    render_diff_rich,
    render_normalize_rich,
    render_validation_rich,
    write_audit_outputs,
)
from bio_variant_auditor.vcf_io import validate_vcf

app = typer.Typer(
    name="bva",
    help="Audit-first streaming CLI for clinical & somatic VCF QC, normalization, and concordance diffing.",
    no_args_is_help=True,
    add_completion=False,
)
console = Console()


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"bio-variant-auditor (bva) v{__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            "-V",
            callback=_version_callback,
            is_eager=True,
            help="Show version and exit.",
        ),
    ] = False,
) -> None:
    """bio-variant-auditor CLI."""


def _parse_bed_args(bed_items: list[str] | None) -> dict[str, Path]:
    layers: dict[str, Path] = {}
    if not bed_items:
        return layers
    for item in bed_items:
        if "=" in item:
            label, path_str = item.split("=", 1)
            layers[label.strip()] = Path(path_str.strip())
        else:
            p = Path(item.strip())
            layers[p.stem.replace(".bed", "")] = p
    return layers


@app.command("validate")
def cmd_validate(
    vcf: Annotated[Path, typer.Argument(help="Input .vcf or .vcf.gz file.")],
    as_json: Annotated[bool, typer.Option("--json", help="Emit JSON output instead of Rich table.")] = False,
) -> None:
    """Validate VCF header (v4.1–4.3), genome build metadata, coordinates, alleles, and SHA-256."""
    report = validate_vcf(vcf)
    if as_json:
        typer.echo(json.dumps(report.model_dump(mode="json"), indent=2))
    else:
        render_validation_rich(report, console)
    raise typer.Exit(code=report.exit_code)


@app.command("audit")
def cmd_audit(
    vcf: Annotated[Path, typer.Argument(help="Input .vcf or .vcf.gz file.")],
    bed: Annotated[
        list[str] | None,
        typer.Option(
            "--bed",
            "-b",
            help="Stratification BED layer in LABEL=PATH (or PATH) format. Repeatable.",
        ),
    ] = None,
    sample: Annotated[
        str | None,
        typer.Option("--sample", "-s", help="Target sample name (required for multi-sample VCFs)."),
    ] = None,
    strict_gates: Annotated[
        bool,
        typer.Option(
            "--strict-gates",
            help="Promote QG4 NOT_ASSESSED (missing strand/orientation tags) to WARN (exit 2).",
        ),
    ] = False,
    config: Annotated[
        Path | None,
        typer.Option("--config", "-c", help="Optional JSON file overriding AuditThresholds."),
    ] = None,
    out_dir: Annotated[
        Path | None,
        typer.Option("--out-dir", "-o", help="Directory to write audit_report.json, TSV, and HTML."),
    ] = None,
    as_json: Annotated[bool, typer.Option("--json", help="Emit full JSON report to stdout.")] = False,
    html: Annotated[bool, typer.Option("--html/--no-html", help="Write standalone HTML report when --out-dir is set.")] = True,
    contig: Annotated[
        list[str] | None,
        typer.Option("--contig", help="Restrict audit to specific contig(s). Repeatable."),
    ] = None,
) -> None:
    """Run single-pass streaming forensic audit (QG1–QG5) with deterministic exit codes (0/2/1)."""
    thresholds = AuditThresholds()
    if config is not None:
        thresholds = AuditThresholds.model_validate_json(config.read_text(encoding="utf-8"))
    bed_layers = _parse_bed_args(bed)
    for label, bpath in bed_layers.items():
        if not bpath.exists():
            console.print(f"[bold red]ERROR:[/bold red] BED file for '{label}' not found: {bpath}")
            raise typer.Exit(code=1)

    try:
        report = audit_vcf(
            vcf_path=vcf,
            bed_layers=bed_layers or None,
            thresholds=thresholds,
            contig_filter=set(contig) if contig else None,
            sample=sample,
            strict_gates=strict_gates,
        )
    except ValueError as exc:
        console.print(f"[bold red]ERROR:[/bold red] {exc}")
        raise typer.Exit(code=1) from exc

    if out_dir is not None:
        written = write_audit_outputs(report, out_dir=out_dir, write_html=html)
        if not as_json:
            console.print(f"[dim]Wrote outputs:[/dim] {', '.join(str(p) for p in written.values())}")
    if as_json:
        typer.echo(json.dumps(report.model_dump(mode="json"), indent=2))
    else:
        render_audit_rich(report, console)
    raise typer.Exit(code=report.exit_code)


@app.command("normalize")
def cmd_normalize(
    vcf: Annotated[Path, typer.Argument(help="Input .vcf or .vcf.gz file.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="Output normalized VCF path.")],
    fasta: Annotated[
        Path | None,
        typer.Option(
            "--fasta",
            "-f",
            help="Optional reference FASTA (.fai-indexed or auto-indexed on uncompressed files) for left-alignment.",
        ),
    ] = None,
    split_multiallelic: Annotated[
        bool,
        typer.Option("--split-multiallelic/--no-split-multiallelic", help="Split multi-allelic sites (remaps A/R/G across all samples)."),
    ] = True,
    ref_mismatch: Annotated[
        Literal["error", "skip", "warn"],
        typer.Option("--ref-mismatch", help="Policy when VCF REF does not match --fasta: error, skip, or warn."),
    ] = "error",
    as_json: Annotated[bool, typer.Option("--json", help="Emit JSON stats.")] = False,
) -> None:
    """Normalize alleles (Tan et al. 2015) and split multi-allelic records across all samples."""
    if not vcf.exists():
        console.print(f"[bold red]ERROR:[/bold red] Input VCF not found: {vcf}")
        raise typer.Exit(code=1)
    if fasta is not None and not fasta.exists():
        console.print(f"[bold red]ERROR:[/bold red] Reference FASTA not found: {fasta}")
        raise typer.Exit(code=1)

    try:
        stats = normalize_vcf_file(
            input_path=vcf,
            output_path=output,
            fasta_path=fasta,
            split_multiallelic=split_multiallelic,
            ref_mismatch_policy=ref_mismatch,
        )
    except ValueError as exc:
        console.print(f"[bold red]ERROR:[/bold red] {exc}")
        raise typer.Exit(code=1) from exc

    if as_json:
        typer.echo(json.dumps(stats.model_dump(mode="json"), indent=2))
    else:
        render_normalize_rich(stats, console)


@app.command("diff")
def cmd_diff(
    vcf_a: Annotated[Path, typer.Argument(help="First (reference/baseline) VCF file.")],
    vcf_b: Annotated[Path, typer.Argument(help="Second (query/candidate) VCF file.")],
    fasta: Annotated[Path | None, typer.Option("--fasta", "-f", help="Optional reference FASTA.")] = None,
    out_tsv: Annotated[Path | None, typer.Option("--out-tsv", help="Write discordant normalized keys to TSV.")] = None,
    allow_build_mismatch: Annotated[
        bool,
        typer.Option("--allow-build-mismatch", help="Allow comparing VCFs with differing detected genome builds (not recommended)."),
    ] = False,
    ref_mismatch: Annotated[
        Literal["error", "skip", "warn"],
        typer.Option("--ref-mismatch", help="Policy when VCF REF does not match --fasta: error, skip, or warn."),
    ] = "error",
    as_json: Annotated[bool, typer.Option("--json", help="Emit JSON summary.")] = False,
) -> None:
    """Compare two VCFs under naive exact keys vs. canonical normalized biallelic keys (O(N) RAM)."""
    for p in (vcf_a, vcf_b):
        if not p.exists():
            console.print(f"[bold red]ERROR:[/bold red] File not found: {p}")
            raise typer.Exit(code=1)
    if fasta is not None and not fasta.exists():
        console.print(f"[bold red]ERROR:[/bold red] Reference FASTA not found: {fasta}")
        raise typer.Exit(code=1)

    try:
        summary = diff_vcfs(
            vcf_a,
            vcf_b,
            fasta_path=fasta,
            out_tsv=out_tsv,
            allow_build_mismatch=allow_build_mismatch,
            ref_mismatch_policy=ref_mismatch,
        )
    except ValueError as exc:
        console.print(f"[bold red]ERROR:[/bold red] {exc}")
        raise typer.Exit(code=1) from exc

    if as_json:
        typer.echo(json.dumps(summary.model_dump(mode="json"), indent=2))
    else:
        render_diff_rich(summary, console)


@app.command("benchmark")
def cmd_benchmark(
    script_path: Annotated[
        Path | None,
        typer.Option("--script", help="Path to run_portfolio_benchmark.py (defaults to repo benchmarks/)."),
    ] = None,
) -> None:
    """Run the reproducible portfolio benchmark suite (ClinVar + GIAB + H3 calibration)."""
    target = script_path or (Path(__file__).resolve().parents[2] / "benchmarks" / "run_portfolio_benchmark.py")
    if not target.exists():
        console.print(f"[bold red]ERROR:[/bold red] Benchmark script not found: {target}")
        raise typer.Exit(code=1)
    proc = subprocess.run([sys.executable, str(target)], check=False)
    raise typer.Exit(code=proc.returncode)
