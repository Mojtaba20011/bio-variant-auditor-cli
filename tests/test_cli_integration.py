"""End-to-end Typer CLI integration tests (exit codes, JSON, HTML)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from typer.testing import CliRunner

from bio_variant_auditor import __version__
from bio_variant_auditor.cli import app

runner = CliRunner()


def test_cli_version():
    res = runner.invoke(app, ["--version"])
    assert res.exit_code == 0
    assert __version__ in res.output


def test_cli_validate_json(demo_vcf: Path):
    res = runner.invoke(app, ["validate", str(demo_vcf), "--json"])
    assert res.exit_code == 0
    payload = json.loads(res.output)
    assert payload["fileformat"] == "VCFv4.2"
    assert payload["total_records"] == 12


def test_cli_audit_writes_outputs_and_exits_1_on_demo(demo_vcf: Path, demo_bed: Path, tmp_path: Path):
    out_dir = tmp_path / "audit_out"
    res = runner.invoke(
        app,
        ["audit", str(demo_vcf), "--bed", f"DemoTrap={demo_bed}", "--out-dir", str(out_dir)],
    )
    assert res.exit_code == 1
    assert (out_dir / "audit_report.json").exists()
    assert (out_dir / "flagged_variants.tsv").exists()
    assert (out_dir / "audit_report.html").exists()


def test_cli_audit_exit_code_2_on_warn(write_vcf):
    p = write_vcf(
        "warn.vcf",
        [
            "chr17\t100\t.\tA\tG\t99\tPASS\tDP=80\tGT:DP\t0/1:80",
            "chr17\t200\t.\tGCT\tGAT\t99\tPASS\tDP=80\tGT:DP\t0/1:80",
        ],
    )
    res = runner.invoke(app, ["audit", str(p), "--json"])
    assert res.exit_code == 2
    payload = json.loads(res.output)
    assert payload["overall_status"] == "WARN"


def test_cli_normalize_and_diff_roundtrip(demo_vcf: Path, tmp_path: Path):
    norm_vcf = tmp_path / "demo_norm.vcf"
    r1 = runner.invoke(app, ["normalize", str(demo_vcf), "-o", str(norm_vcf), "--json"])
    assert r1.exit_code == 0
    assert norm_vcf.exists()

    r2 = runner.invoke(app, ["diff", str(demo_vcf), str(norm_vcf), "--json"])
    assert r2.exit_code == 0
    diff_payload = json.loads(r2.output)
    assert diff_payload["normalized_jaccard"] == 1.0
    assert diff_payload["rescued_false_negatives"] >= 1


def test_module_entrypoint_subprocess(demo_vcf: Path):
    proc = subprocess.run(
        [sys.executable, "-m", "bio_variant_auditor", "validate", str(demo_vcf), "--json"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert data["status"] == "PASS"


def test_cli_audit_custom_config_override(demo_vcf: Path, tmp_path: Path):
    cfg = tmp_path / "strict.json"
    cfg.write_text(json.dumps({"min_dp": 200}), encoding="utf-8")
    res = runner.invoke(app, ["audit", str(demo_vcf), "--config", str(cfg), "--json"])
    assert res.exit_code == 1
    payload = json.loads(res.output)
    assert payload["sample_summary"]["low_dp_pass_count"] == 12


def test_cli_normalize_missing_input_exits_1(tmp_path: Path):
    res = runner.invoke(
        app,
        ["normalize", str(tmp_path / "nope.vcf"), "-o", str(tmp_path / "out.vcf")],
    )
    assert res.exit_code == 1


def test_cli_diff_missing_input_exits_1(demo_vcf: Path, tmp_path: Path):
    res = runner.invoke(app, ["diff", str(demo_vcf), str(tmp_path / "nope.vcf")])
    assert res.exit_code == 1


def test_cli_audit_missing_bed_exits_1(demo_vcf: Path, tmp_path: Path):
    res = runner.invoke(
        app,
        ["audit", str(demo_vcf), "--bed", f"Bad={tmp_path / 'nope.bed'}"],
    )
    assert res.exit_code == 1


def test_cli_multisample_audit_and_normalize(tmp_path: Path):
    ms_vcf = Path(__file__).resolve().parents[1] / "data" / "fixtures" / "demo_multisample.vcf"
    r_fail = runner.invoke(app, ["audit", str(ms_vcf)])
    assert r_fail.exit_code == 1
    assert "Multi-sample VCF detected" in r_fail.output

    r_ok = runner.invoke(app, ["audit", str(ms_vcf), "--sample", "SAMPLE_B", "--json"])
    assert r_ok.exit_code == 2  # WARN due to unnormalized/multi-allelic sites in demo_multisample.vcf
    payload = json.loads(r_ok.output)
    assert payload["sample_summary"]["sample_name"] == "SAMPLE_B"

    out_ms = tmp_path / "ms_norm.vcf"
    r_norm = runner.invoke(app, ["normalize", str(ms_vcf), "-o", str(out_ms), "--json"])
    assert r_norm.exit_code == 0
    n_payload = json.loads(r_norm.output)
    assert n_payload["samples_processed"] == 2
    assert n_payload["number_g_fields_remapped"] > 0


