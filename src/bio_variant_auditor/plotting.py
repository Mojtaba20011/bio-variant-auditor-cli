"""Publication-grade Q1 figure generation (300 DPI PNG + pure editable vector SVG)."""

from __future__ import annotations

from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.use("Agg")

# Colorblind-safe Okabe-Ito palette & pure editable SVG text
PALETTE = {
    "blue": "#0072B2",
    "teal": "#009E73",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "purple": "#805AD5",
    "slate": "#64748B",
    "light_gray": "#CBD5E1",
    "navy": "#0F172A",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def _save_dual(fig: plt.Figure, out_dir: Path, stem: str) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / f"{stem}.png"
    svg_path = out_dir / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    return png_path, svg_path


def plot_fig1_normalization_rescue(h1: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 1: Representation-mismatch recovery & real GIAB normalization idempotency."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), gridspec_kw={"width_ratios": [1.3, 1.0]})

    categories = [
        "chr-Prefix\nDrift (ClinVar)",
        "Right-Padded\n(stress, n=500)",
        "Multi-Allelic\n(stress, n=39.8k)",
        "Real CMRG\n(Pass-2 Idemp.)",
        "Real HG002\n(Pass-2 Idemp.)",
    ]
    real_giab = h1["real_giab_validation"]
    naive_rates = [
        h1["breakdown"]["chr_drift"]["naive_recall"] * 100,
        h1["breakdown"]["unnormalized"]["naive_recall"] * 100,
        h1["breakdown"]["multiallelic"]["naive_recall"] * 100,
        (1.0 - real_giab["cmrg"]["real_unnormalized"] / max(1, real_giab["cmrg"]["input_records"])) * 100,
        (1.0 - real_giab["hg002"]["real_unnormalized"] / max(1, real_giab["hg002"]["input_records"])) * 100,
    ]
    norm_rates = [
        h1["breakdown"]["chr_drift"]["normalized_recall"] * 100,
        h1["breakdown"]["unnormalized"]["normalized_recall"] * 100,
        h1["breakdown"]["multiallelic"]["normalized_recall"] * 100,
        real_giab["cmrg"]["pass2_idempotency_pct"],
        real_giab["hg002"]["pass2_idempotency_pct"],
    ]

    x = np.arange(len(categories))
    w = 0.36
    b1 = ax1.bar(x - w / 2, naive_rates, width=w, color=PALETTE["vermilion"], label="Baseline / Before Normalize")
    b2 = ax1.bar(x + w / 2, norm_rates, width=w, color=PALETTE["teal"], label="bva normalize + canonical")
    for bars in (b1, b2):
        for bar in bars:
            val = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 1.8,
                f"{val:.1f}%",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight="bold",
            )
    ax1.set_ylim(0, 130)
    ax1.set_xticks(x)
    ax1.set_xticklabels(categories, fontsize=8.0)
    ax1.set_ylabel("Concordance / Clean Alleles (%)")
    ax1.set_title("A. Representation-Mismatch Recovery & Real GIAB Round-Trip")
    ax1.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.95, fontsize=7.6)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Real GIAB unnormalized & multi-allelic counts resolved + specificity controls
    labels_b = [
        "HG002 Real\nUnnorm. Fixed",
        "HG002 Real\nMulti-Allelic Split",
        "CMRG Real\nUnnorm. Fixed",
        "CMRG Real\nMulti-Allelic Split",
        "False Merges\n(Disjoint Ctrl)",
    ]
    vals_b = [
        real_giab["hg002"]["real_unnormalized"],
        real_giab["hg002"]["real_multiallelic_split"],
        real_giab["cmrg"]["real_unnormalized"],
        real_giab["cmrg"]["real_multiallelic_split"],
        h1["false_merges_on_negative_control"],
    ]
    colors_b = [PALETTE["blue"], PALETTE["purple"], PALETTE["blue"], PALETTE["orange"], PALETTE["teal"]]
    xb = np.arange(len(labels_b))
    bars_b = ax2.bar(xb, vals_b, width=0.56, color=colors_b)
    for bar, v in zip(bars_b, vals_b, strict=True):
        ax2.text(
            bar.get_x() + bar.get_width() / 2,
            v + max(vals_b) * 0.025 + 40,
            f"{v:,}",
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
        )
    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels_b, fontsize=7.8)
    ax2.set_ylabel("Count (Records / Alleles)")
    ax2.set_title(f"B. Real GIAB Sites Normalized (ClinVar n={h1['clinvar_records']:,} chr-drift)")
    ax2.set_ylim(0, max(vals_b) * 1.24 + 100)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 1 | Representation-Mismatch Recovery, Real GIAB Normalization & Specificity Controls",
        fontsize=12.0,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig1_normalization_and_diff_rescue")


def plot_fig2_giab_stratification(h2: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 2: Real GIAB CMRG v1.00 vs. CMRG-BED matched HG002 vs. chr17+10 & 4-state Gate Matrix."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.2, 4.9), gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.42}
    )

    h2_m = h2["matched_cmrg_bed"]
    layers = ["LowMap\n(GRCh38)", "SegDup\n(GRCh38)", "Union Blind Spot\n(QG5 Metric)"]
    cmrg_rates = [h2["cmrg_lowmap_rate"] * 100, h2["cmrg_segdup_rate"] * 100, h2["cmrg_blindspot_rate"] * 100]
    matched_rates = [h2_m["hg002_lowmap_rate"] * 100, h2_m["hg002_segdup_rate"] * 100, h2_m["hg002_blindspot_rate"] * 100]
    hg_rates = [h2["hg002_lowmap_rate"] * 100, h2["hg002_segdup_rate"] * 100, h2["hg002_chr17_10_blindspot_rate"] * 100]

    x = np.arange(len(layers))
    w = 0.26
    b1 = ax1.bar(x - w, cmrg_rates, width=w, color=PALETTE["vermilion"], label=f"CMRG v1.00 (n={h2['cmrg_pass_variants']:,})")
    b2 = ax1.bar(x, matched_rates, width=w, color=PALETTE["purple"], label=f"HG002 CMRG-BED (n={h2_m['hg002_pass_variants']:,})")
    b3 = ax1.bar(x + w, hg_rates, width=w, color=PALETTE["blue"], label=f"HG002 chr17+10 (n={h2['hg002_chr17_10_pass_variants']:,})")
    for bars in (b1, b2, b3):
        for bar in bars:
            val = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.6,
                f"{val:.1f}%",
                ha="center",
                va="bottom",
                fontsize=7.2,
                fontweight="bold",
            )
    ax1.set_xticks(x)
    ax1.set_xticklabels(layers)
    ax1.set_ylabel("PASS Variants in Blind Spot (%)")
    ax1.set_ylim(0, max(cmrg_rates) * 1.32)
    ax1.set_title(f"A. Blind-Spot Burden (OR={h2['odds_ratio']:.2f}, p {h2['fisher_p_display']})")
    ax1.legend(loc="upper left", frameon=True, fontsize=7.6)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: 4-state Gate Matrix (PASS / NOT_ASSESSED / WARN / FAIL)
    gate_ids = ["QG1\nFormat", "QG2\nNorm/chr", "QG3\nSample QC", "QG4\nArtifacts", "QG5\nBlind-Spot"]
    cohorts = ["HG002 v4.2.1\n(chr17+chr10)", "CMRG v1.00\n(273 Med. Genes)"]
    status_to_num = {"PASS": 0, "NOT_ASSESSED": 1, "WARN": 2, "FAIL": 3}
    short_lbl = {"PASS": "PASS", "NOT_ASSESSED": "N/A\n(no tags)", "WARN": "WARN", "FAIL": "FAIL"}
    mat = np.array(
        [
            [status_to_num[s] for s in h2["hg002_gate_statuses"]],
            [status_to_num[s] for s in h2["cmrg_gate_statuses"]],
        ]
    )
    cmap = matplotlib.colors.ListedColormap(
        [PALETTE["teal"], PALETTE["slate"], PALETTE["orange"], PALETTE["vermilion"]]
    )
    ax2.imshow(mat, cmap=cmap, vmin=0, vmax=3, aspect="auto")
    ax2.set_xticks(np.arange(len(gate_ids)))
    ax2.set_xticklabels(gate_ids, fontsize=8.5)
    ax2.set_yticks(np.arange(len(cohorts)))
    ax2.set_yticklabels(cohorts, fontsize=8.8)
    for r in range(2):
        row_statuses = h2["hg002_gate_statuses"] if r == 0 else h2["cmrg_gate_statuses"]
        for c, st in enumerate(row_statuses):
            ax2.text(c, r, short_lbl[st], ha="center", va="center", color="white", fontweight="bold", fontsize=8.2)
    ax2.set_xticks(np.arange(-0.5, len(gate_ids), 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, 2, 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=2.5)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.set_title(f"B. 4-State QG1–QG5 Matrix (Ti/Tv: {h2['hg002_chr17_10_titv']:.2f} vs {h2['cmrg_titv']:.2f})")

    fig.suptitle(
        "Figure 2 | GRCh38 GIAB Stratification (Matched CMRG-BED Control) & 4-State Quality Gates",
        fontsize=12.0,
        fontweight="bold",
        y=1.01,
    )
    fig.subplots_adjust(top=0.86, bottom=0.14, left=0.06, right=0.98, wspace=0.42)
    return _save_dual(fig, out_dir, "fig2_giab_stratification_and_gates")


def plot_fig3_artifact_forensics(h3: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 3: Noisy binomial HG002 negative controls vs. multi-regime calibration panel."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), gridspec_kw={"width_ratios": [1.22, 1.0]})

    pts = h3["scatter_points"]
    group_styles = [
        ("CLEAN_HG002", PALETTE["slate"], "o", "HG002 Binomial Neg. Ctrl", 0.42, 22),
        ("STRONG", PALETTE["vermilion"], "^", "Strong (DP=100, skew=1.0)", 0.90, 44),
        ("MODERATE", PALETTE["purple"], "s", "Moderate (DP=60, skew~0.92)", 0.90, 38),
        ("BORDERLINE", PALETTE["orange"], "D", "Borderline (DP=35, skew~0.85)", 0.90, 38),
    ]
    for key, col, mk, lbl, alp, sz in group_styles:
        sub = [p for p in pts if p["group"] == key]
        if sub:
            ax1.scatter(
                [p["vaf"] * 100 for p in sub],
                [p["bias_score"] * 100 for p in sub],
                c=col,
                marker=mk,
                alpha=alp,
                s=sz,
                edgecolors="white",
                linewidths=0.35,
                label=f"{lbl} (n={len(sub)})",
            )
    ax1.axhline(90.0, color=PALETTE["vermilion"], linestyle="--", linewidth=1.1, label="Skew threshold (90%)")
    ax1.axvline(10.0, color=PALETTE["blue"], linestyle=":", linewidth=1.1, label="Low-VAF FFPE/8-oxoG (10%)")
    ax1.set_xlabel("Observed Variant Allele Frequency, VAF (%)")
    ax1.set_ylabel("Alt Orientation / Strand Skew (%)")
    ax1.set_xlim(0, 72)
    ax1.set_ylim(45, 106)
    ax1.set_title("A. Noisy Neg. Ctrl vs. Multi-Regime Calibration Panel")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.1)
    ax1.grid(linestyle="--", alpha=0.3)

    # Panel B: Per-regime recall + noisy specificity
    reg = h3["regime_recall"]
    labels_b = ["Strong\nRecall", "Moderate\nRecall", "Borderline\nRecall", "Overall\nRecall", "Noisy HG002\nFPR"]
    vals_b = [
        reg["strong"] * 100,
        reg["moderate"] * 100,
        reg["borderline"] * 100,
        h3["spikein_recall"] * 100,
        h3["clean_hg002_fpr"] * 100,
    ]
    colors_b = [PALETTE["vermilion"], PALETTE["purple"], PALETTE["orange"], PALETTE["blue"], PALETTE["teal"]]
    xb = np.arange(len(labels_b))
    bars = ax2.bar(xb, vals_b, width=0.56, color=colors_b)
    for bar, v in zip(bars, vals_b, strict=True):
        ax2.text(
            bar.get_x() + bar.get_width() / 2,
            v + 1.8,
            f"{v:.1f}%",
            ha="center",
            va="bottom",
            fontsize=8.1,
            fontweight="bold",
        )
    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels_b, fontsize=8.0)
    ax2.set_ylabel("Rate (%)")
    ax2.set_ylim(0, 118)
    ax2.set_title("B. Per-Regime Screening Performance (CONTEXT_OR_PROXY)")
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 3 | PASS Artifact Screening Calibration (Noisy Binomial Neg. Ctrl & Borderline Regimes)",
        fontsize=11.8,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig3_artifact_forensics_roc_vaf")


def plot_fig4_throughput_and_triage(tp: dict, summary: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 4: stream_vcf() vs. full audit_vcf() throughput & peak RAM + integrated summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.9, 4.7), gridspec_kw={"width_ratios": [1.22, 1.0]})

    sizes = [r["records"] / 1000 for r in tp["sweep"]]
    stream_rates = [r["stream_variants_per_sec"] / 1000 for r in tp["sweep"]]
    audit_rates = [r["audit_variants_per_sec"] / 1000 for r in tp["sweep"]]
    audit_mems = [r["audit_peak_tracemalloc_mb"] for r in tp["sweep"]]

    ax1.plot(sizes, stream_rates, marker="o", linewidth=2.2, color=PALETTE["blue"], label="stream_vcf() (k var/s)")
    ax1.plot(sizes, audit_rates, marker="^", linewidth=2.2, color=PALETTE["vermilion"], label="Full audit_vcf() + BEDs (k var/s)")
    ax1.set_xlabel("Real HG002 v4.2.1 Variants Processed (thousands)")
    ax1.set_ylabel("Throughput (thousands variants / sec)")
    ax1.grid(linestyle="--", alpha=0.35)
    ax1.set_ylim(0, max(stream_rates) * 1.38)

    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    ax1_r.plot(sizes, audit_mems, marker="s", linestyle="--", linewidth=1.8, color=PALETTE["teal"], label="audit_vcf() Heap (MB)")
    ax1_r.set_ylabel("Peak tracemalloc Heap (MB)", color=PALETTE["teal"])
    ax1_r.tick_params(axis="y", labelcolor=PALETTE["teal"])
    ax1_r.set_ylim(0, max(audit_mems) * 1.8 + 5)

    lines_1, labels_1 = ax1.get_legend_handles_labels()
    lines_2, labels_2 = ax1_r.get_legend_handles_labels()
    ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc="upper right", frameon=True, fontsize=7.5)
    ax1.set_title("A. stream_vcf() vs. Full audit_vcf() Scaling")

    # Panel B: Integrated Hypothesis Summary Horizontal Bars
    h3 = summary["hypotheses"]["H3"]
    labels_h = [
        "H3 Noisy HG002\nSpecificity (1-FPR)",
        "H3 Strong-Regime\nCalibration Recall",
        "H3 Overall Multi-\nRegime Recall",
        "H2 CMRG Blind-Spot\nOverlap Rate",
        "H1 Real GIAB Pass-2\nIdempotency",
        "H1 ClinVar chr-Drift\nRecovery Rate",
    ]
    vals_h = [
        (1.0 - h3["clean_hg002_fpr"]) * 100,
        h3["regime_recall"]["strong"] * 100,
        h3["spikein_recall"] * 100,
        summary["hypotheses"]["H2"]["cmrg_blindspot_rate"] * 100,
        summary["hypotheses"]["H1"]["real_giab_validation"]["hg002"]["pass2_idempotency_pct"],
        summary["hypotheses"]["H1"]["rescue_rate"] * 100,
    ]
    colors_h = [PALETTE["teal"], PALETTE["purple"], PALETTE["orange"], PALETTE["vermilion"], PALETTE["slate"], PALETTE["blue"]]
    y = np.arange(len(labels_h))
    bars = ax2.barh(y, vals_h, height=0.58, color=colors_h)
    for bar, v in zip(bars, vals_h, strict=True):
        ax2.text(min(v + 1.5, 102), bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=8.1, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels_h, fontsize=8.0)
    ax2.set_xlim(0, 116)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Integrated Benchmark Summary (v1.1.0)")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 4 | End-to-End Streaming Performance & Integrated Forensic Summary",
        fontsize=12.0,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig4_cli_throughput_and_architecture")
