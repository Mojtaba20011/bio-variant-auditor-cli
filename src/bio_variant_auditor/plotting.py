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
    "slate": "#475569",
    "light_gray": "#CBD5E1",
    "navy": "#0F172A",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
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
    """Fig 1: Naive vs. Normalized VCF concordance & BED off-by-one boundary audit."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0]})

    categories = [
        "chr-Prefix\nDrift (real)",
        "Unnormalized\n(stress, n=500)",
        "Multi-Allelic\n(stress, n=39.8k)",
        "Combined\n(All Traps)",
    ]
    naive_rates = [
        h1["breakdown"]["chr_drift"]["naive_recall"] * 100,
        h1["breakdown"]["unnormalized"]["naive_recall"] * 100,
        h1["breakdown"]["multiallelic"]["naive_recall"] * 100,
        h1["naive_jaccard"] * 100,
    ]
    norm_rates = [
        h1["breakdown"]["chr_drift"]["normalized_recall"] * 100,
        h1["breakdown"]["unnormalized"]["normalized_recall"] * 100,
        h1["breakdown"]["multiallelic"]["normalized_recall"] * 100,
        h1["normalized_jaccard"] * 100,
    ]

    x = np.arange(len(categories))
    w = 0.36
    b1 = ax1.bar(x - w / 2, naive_rates, width=w, color=PALETTE["vermilion"], label="Naive CHROM:POS:REF:ALT")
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
                fontsize=8,
                fontweight="bold",
            )
    ax1.set_ylim(0, 130)
    ax1.set_xticks(x)
    ax1.set_xticklabels(categories)
    ax1.set_ylabel("Allele Concordance / Jaccard (%)")
    ax1.set_title("A. Silent False-Negative Recovery (Real ClinVar chr17+chr10)")
    ax1.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.9)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Counts of real ClinVar allele classes rescued + negative control
    labels_b = [
        "Rescued\nFalse Negatives",
        "False Merges\n(Negative Ctrl)",
        "BED Off-by-One\nBoundary Errors",
    ]
    vals_b = [
        h1["rescued_false_negatives"],
        h1["false_merges_on_negative_control"],
        h1["bed_boundary_errors_bva"],
    ]
    colors_b = [PALETTE["blue"], PALETTE["teal"], PALETTE["purple"]]
    xb = np.arange(len(labels_b))
    bars_b = ax2.bar(xb, vals_b, width=0.52, color=colors_b)
    for bar, v in zip(bars_b, vals_b, strict=True):
        ax2.text(
            bar.get_x() + bar.get_width() / 2,
            v + max(vals_b) * 0.03 + 1,
            f"{v:,}",
            ha="center",
            va="bottom",
            fontsize=8.8,
            fontweight="bold",
        )
    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels_b)
    ax2.set_ylabel("Count (Alleles / Tests)")
    ax2.set_title(
        f"B. Rescue vs. Specificity (n={h1['clinvar_records']:,} ClinVar recs)"
    )
    ax2.set_ylim(0, max(vals_b) * 1.24 + 5)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 1 | Tan et al. Normalization, Contig-Drift Rescue & Exact BED Boundary Audit",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig1_normalization_and_diff_rescue")


def plot_fig2_giab_stratification(h2: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 2: Real GIAB HG002 v4.2.1 vs. CMRG v1.00 stratification & QG1–QG5 comparison."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), gridspec_kw={"width_ratios": [1.15, 1.0]})

    layers = ["LowMap\n(GRCh38)", "SegDup\n(GRCh38)", "Union Blind Spot\n(QG5 Metric)"]
    cmrg_rates = [
        h2["cmrg_lowmap_rate"] * 100,
        h2["cmrg_segdup_rate"] * 100,
        h2["cmrg_blindspot_rate"] * 100,
    ]
    hg_rates = [
        h2["hg002_lowmap_rate"] * 100,
        h2["hg002_segdup_rate"] * 100,
        h2["hg002_chr17_10_blindspot_rate"] * 100,
    ]
    x = np.arange(len(layers))
    w = 0.36
    b1 = ax1.bar(x - w / 2, cmrg_rates, width=w, color=PALETTE["vermilion"], label=f"CMRG v1.00 (n={h2['cmrg_pass_variants']:,} PASS)")
    b2 = ax1.bar(x + w / 2, hg_rates, width=w, color=PALETTE["blue"], label=f"HG002 v4.2.1 chr17+10 (n={h2['hg002_chr17_10_pass_variants']:,} PASS)")
    for bars in (b1, b2):
        for bar in bars:
            val = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 1.2,
                f"{val:.1f}%",
                ha="center",
                va="bottom",
                fontsize=8.2,
                fontweight="bold",
            )
    ax1.set_xticks(x)
    ax1.set_xticklabels(layers)
    ax1.set_ylabel("PASS Variants in Blind Spot (%)")
    ax1.set_ylim(0, max(cmrg_rates) * 1.26)
    ax1.set_title(f"A. Blind-Spot Burden (Fisher OR={h2['odds_ratio']:.2f}, p {h2.get('fisher_p_display', '< 1e-300')})")
    ax1.legend(loc="upper left", frameon=True, fontsize=8.0)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Gate matrix heatmap-style grid (QG1–QG5 x 2 cohorts)
    gate_ids = ["QG1\nFormat", "QG2\nNorm/chr", "QG3\nTi/Tv QC", "QG4\nArtifacts", "QG5\nBlind-Spot"]
    cohorts = ["HG002 v4.2.1\n(chr17+chr10)", "CMRG v1.00\n(273 Med. Genes)"]
    status_to_num = {"PASS": 0, "WARN": 1, "FAIL": 2}
    mat = np.array(
        [
            [status_to_num[s] for s in h2["hg002_gate_statuses"]],
            [status_to_num[s] for s in h2["cmrg_gate_statuses"]],
        ]
    )
    cmap = matplotlib.colors.ListedColormap([PALETTE["teal"], PALETTE["orange"], PALETTE["vermilion"]])
    ax2.imshow(mat, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    ax2.set_xticks(np.arange(len(gate_ids)))
    ax2.set_xticklabels(gate_ids)
    ax2.set_yticks(np.arange(len(cohorts)))
    ax2.set_yticklabels(cohorts)
    for r in range(2):
        row_statuses = h2["hg002_gate_statuses"] if r == 0 else h2["cmrg_gate_statuses"]
        for c, st in enumerate(row_statuses):
            ax2.text(c, r, st, ha="center", va="center", color="white", fontweight="bold", fontsize=9.2)
    # Add subtle cell borders
    ax2.set_xticks(np.arange(-0.5, len(gate_ids), 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, 2, 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=2.5)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.set_title(
        f"B. Automated QG1–QG5 Gate Matrix (Ti/Tv: {h2['hg002_chr17_10_titv']:.2f} vs {h2['cmrg_titv']:.2f})"
    )

    fig.suptitle(
        "Figure 2 | Real GRCh38 GIAB Stratification & Automated Quality-Gate Evaluation",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig2_giab_stratification_and_gates")


def plot_fig3_artifact_forensics(h3: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 3: VAF vs. Strand/Orientation Bias scatter + 6-class substitution spectrum."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), gridspec_kw={"width_ratios": [1.15, 1.0]})

    pts = h3["scatter_points"]
    group_styles = [
        ("CLEAN_HG002", PALETTE["slate"], "o", "Clean HG002 (bal. DP=100)", 0.65, 34, 0.0),
        ("FFPE_SPIKE", PALETTE["vermilion"], "^", "FFPE C>T (100%, +2% dodge)", 0.92, 52, 2.0),
        ("OXOG_SPIKE", PALETTE["purple"], "s", "8-oxoG G>T (100%, -2% dodge)", 0.92, 42, -2.0),
        ("SB_SPIKE", PALETTE["orange"], "D", "Strand-bias (calib. 100%)", 0.92, 44, 0.0),
    ]
    for key, col, mk, lbl, alp, sz, y_off in group_styles:
        sub = [p for p in pts if p["group"] == key]
        if sub:
            ax1.scatter(
                [p["vaf"] * 100 for p in sub],
                [p["bias_score"] * 100 + y_off for p in sub],
                c=col,
                marker=mk,
                alpha=alp,
                s=sz,
                edgecolors="white",
                linewidths=0.45,
                label=f"{lbl} (n={len(sub)})",
            )
    ax1.axhline(90.0, color=PALETTE["vermilion"], linestyle="--", linewidth=1.1, label="Skew threshold (90%)")
    ax1.axvline(10.0, color=PALETTE["blue"], linestyle=":", linewidth=1.1, label="Low-VAF FFPE/8-oxoG (10%)")
    ax1.set_xlabel("Observed Variant Allele Frequency, VAF (%)")
    ax1.set_ylabel("Alt Orientation / Strand Skew (%)")
    ax1.set_xlim(2, 54)
    ax1.set_ylim(44, 108)
    ax1.set_title("A. VAF vs. Skew (PASS; ±2% visual dodge at 100%)")
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.95, fontsize=7.5)
    ax1.grid(linestyle="--", alpha=0.3)

    # Panel B: 6-class substitution spectrum (%)
    classes = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
    clean_tot = max(1, sum(h3["clean_spectrum"].values()))
    spike_tot = max(1, sum(h3["calibration_panel_spectrum"].values()))
    clean_pct = [h3["clean_spectrum"].get(c, 0) / clean_tot * 100 for c in classes]
    spike_pct = [h3["calibration_panel_spectrum"].get(c, 0) / spike_tot * 100 for c in classes]

    x = np.arange(len(classes))
    w = 0.36
    ax2.bar(x - w / 2, clean_pct, width=w, color=PALETTE["blue"], label="Clean HG002 (neg. ctrl)")
    ax2.bar(x + w / 2, spike_pct, width=w, color=PALETTE["orange"], label="Controlled Calib. Spike-Ins")
    ax2.set_xticks(x)
    ax2.set_xticklabels(classes)
    ax2.set_ylabel("Share of SNVs (%)")
    ax2.set_ylim(0, max(max(clean_pct), max(spike_pct)) * 1.32)
    ax2.set_title(
        f"B. Spectrum | Recall={h3['spikein_recall']:.1%}, Clean FPR={h3['clean_hg002_fpr']:.2%}"
    )
    ax2.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.8)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 3 | PASS Artifact Forensics: Clean HG002 Negative Control vs. Controlled Calibration Panel",
        fontsize=12.0,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig3_artifact_forensics_roc_vaf")


def plot_fig4_throughput_and_triage(tp: dict, summary: dict, out_dir: Path) -> tuple[Path, Path]:
    """Fig 4: Constant-memory O(1)-RAM streaming throughput & integrated triage summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), gridspec_kw={"width_ratios": [1.15, 1.0]})

    sizes = [r["records"] / 1000 for r in tp["sweep"]]
    rates = [r["variants_per_sec"] / 1000 for r in tp["sweep"]]
    mems = [r["peak_tracemalloc_mb"] for r in tp["sweep"]]

    ax1.plot(sizes, rates, marker="o", linewidth=2.2, color=PALETTE["blue"], label="bva stream_vcf (k var/s)")
    ax1.set_xlabel("Real HG002 v4.2.1 Variants Streamed (thousands)")
    ax1.set_ylabel("Throughput (thousands variants / sec)", color=PALETTE["blue"])
    ax1.tick_params(axis="y", labelcolor=PALETTE["blue"])
    ax1.grid(linestyle="--", alpha=0.35)
    ax1.set_ylim(0, max(rates) * 1.35)

    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    ax1_r.plot(sizes, mems, marker="s", linestyle="--", linewidth=2.0, color=PALETTE["teal"], label="Peak Python Heap (MB)")
    ax1_r.set_ylabel("Peak tracemalloc Heap (MB)", color=PALETTE["teal"])
    ax1_r.tick_params(axis="y", labelcolor=PALETTE["teal"])
    ax1_r.set_ylim(0, max(2.5, max(mems) * 2.2))

    lines_1, labels_1 = ax1.get_legend_handles_labels()
    lines_2, labels_2 = ax1_r.get_legend_handles_labels()
    ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc="upper left", frameon=True, fontsize=8.0)
    ax1.set_title("A. Real bva stream_vcf() O(1)-RAM Scaling")

    # Panel B: Integrated Hypothesis Summary Horizontal Bars
    labels_h = [
        "H3 Clean HG002\nSpecificity (1-FPR)",
        "H3 Calibration\nArtifact Recall",
        "H2 CMRG Blind-Spot\nDetection Rate",
        "H1 False-Negative\nRescue Rate",
    ]
    vals_h = [
        (1.0 - summary["hypotheses"]["H3"]["clean_hg002_fpr"]) * 100,
        summary["hypotheses"]["H3"]["spikein_recall"] * 100,
        summary["hypotheses"]["H2"]["cmrg_blindspot_rate"] * 100,
        summary["hypotheses"]["H1"]["rescue_rate"] * 100,
    ]
    colors_h = [PALETTE["teal"], PALETTE["purple"], PALETTE["vermilion"], PALETTE["blue"]]
    y = np.arange(len(labels_h))
    bars = ax2.barh(y, vals_h, height=0.55, color=colors_h)
    for bar, v in zip(bars, vals_h, strict=True):
        ax2.text(min(v + 1.5, 102), bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=8.6, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels_h)
    ax2.set_xlim(0, 114)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Integrated bva Benchmark Summary (H1–H3)")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.suptitle(
        "Figure 4 | Streaming Performance Profile & Integrated Forensic Triage Summary",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return _save_dual(fig, out_dir, "fig4_cli_throughput_and_architecture")
