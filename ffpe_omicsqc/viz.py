from typing import Optional, Dict, Any

try:
    import matplotlib.pyplot as plt

    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False

try:
    import seaborn as sns

    SEABORN_AVAILABLE = True
except ImportError:
    SEABORN_AVAILABLE = False


def _check_matplotlib():
    if not MATPLOTLIB_AVAILABLE:
        raise ImportError(
            "matplotlib is required for visualization. Install with: pip install matplotlib"
        )


def plot_fragment_distribution(
    metrics, save_path: Optional[str] = None, show: bool = False, **kwargs
):
    _check_matplotlib()

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ax1 = axes[0]
    categories = ["Fragmentation Score", "HQ Reads %", "3' Bias"]
    values = [
        metrics.fragmentation_score,
        metrics.high_quality_fraction * 100,
        metrics.three_prime_bias_score,
    ]
    colors = ["#2E86AB" if v >= 70 else "#D85A30" for v in values[:1]]
    colors.append("#1D9E75")
    colors.append("#BA7517")

    bars = ax1.bar(categories, values, color=colors, alpha=0.7)
    max_val = max(values) if values else 100
    y_max = min(115, max(max_val * 1.15, 105))
    ax1.set_ylim(0, y_max)
    ax1.set_ylabel("Score / %")
    ax1.set_title("RNA QC Metrics")

    label_offset = max(2, y_max * 0.02)
    for bar, val in zip(bars, values):
        text_y = bar.get_height() + label_offset
        if text_y > y_max * 0.92:
            text_y = bar.get_height() - label_offset
            va_align = "top"
        else:
            va_align = "bottom"

        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            text_y,
            f"{val:.1f}",
            ha="center",
            va=va_align,
            fontweight="medium",
            fontsize=10,
        )

    ax2 = axes[1]
    tier_colors = {"PASS": "#1D9E75", "WARN": "#BA7517", "POOR": "#D85A30", "FAIL": "#8B0000"}
    color = tier_colors.get(metrics.quality_tier, "#888888")
    ax2.pie(
        [metrics.fragmentation_score, 100 - metrics.fragmentation_score],
        labels=["Quality", ""],
        colors=[color, "#EEEEEE"],
        autopct="%1.1f%%",
        startangle=90,
    )
    ax2.set_title(f"Quality Tier: {metrics.quality_tier}")

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig


def plot_deamination_profile(
    metrics, save_path: Optional[str] = None, show: bool = False, **kwargs
):
    _check_matplotlib()

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ax1 = axes[0]
    categories = ["Deamination Score", "CpG Rate", "Non-CpG Rate"]
    values = [
        metrics.deamination_score,
        metrics.cpg_deamination_rate * 100,
        metrics.non_cpg_deamination_rate * 100,
    ]

    bars = ax1.bar(categories, values, color=["#2E86AB", "#D85A30", "#BA7517"], alpha=0.7)
    max_val = max(values) if values else 100
    y_max = min(115, max(max_val * 1.15, 105))
    ax1.set_ylim(0, y_max)
    ax1.set_ylabel("Score / Rate (%)")
    ax1.set_title("DNA Deamination Metrics")

    label_offset = max(0.5, y_max * 0.02)
    for bar, val in zip(bars, values):
        text_y = bar.get_height() + label_offset
        if text_y > y_max * 0.92:
            text_y = bar.get_height() - label_offset
            va_align = "top"
        else:
            va_align = "bottom"

        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            text_y,
            f"{val:.2f}%",
            ha="center",
            va=va_align,
            fontweight="medium",
            fontsize=9,
        )

    ax2 = axes[1]
    artifact_status = "High Risk" if metrics.is_artifact else "Low Risk"
    status_color = "#D85A30" if metrics.is_artifact else "#1D9E75"

    labels = ["Artifact Prob", "C→T Ratio"]
    sizes = [metrics.artifact_probability * 100, metrics.ct_transition_ratio * 100]

    bars2 = ax2.barh(labels, sizes, color=[status_color, "#2E86AB"], alpha=0.7)
    max_size = max(sizes) if sizes else 100
    x_max = min(115, max(max_size * 1.15, 105))
    ax2.set_xlim(0, x_max)
    ax2.set_xlabel("Probability / Ratio (%)")
    ax2.set_title(f"Artifact Status: {artifact_status}")

    label_offset_x = max(1, x_max * 0.015)
    for bar, val in zip(bars2, sizes):
        text_x = val + label_offset_x
        if text_x > x_max * 0.92:
            text_x = val - label_offset_x
            ha_align = "right"
        else:
            ha_align = "left"

        ax2.text(
            text_x,
            bar.get_y() + bar.get_height() / 2,
            f"{val:.1f}%",
            va="center",
            ha=ha_align,
            fontweight="medium",
            fontsize=10,
        )

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig


def plot_quality_radar(report, save_path: Optional[str] = None, show: bool = False, **kwargs):
    _check_matplotlib()

    import numpy as np

    modalities = list(report.per_modality_scores.keys())
    scores = list(report.per_modality_scores.values())

    if len(modalities) < 3:
        modalities = modalities + ["Overall"]
        scores = scores + [report.overall_score]

    num_vars = len(modalities)

    angles = np.linspace(0, 2 * np.pi, num_vars, endpoint=False).tolist()
    scores += scores[:1]
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(6, 6), subplot_kw=dict(polar=True))

    tier_colors = {"PASS": "#1D9E75", "WARN": "#BA7517", "POOR": "#D85A30", "FAIL": "#8B0000"}
    color = tier_colors.get(report.quality_tier, "#888888")

    ax.fill(angles, scores, color=color, alpha=0.3)
    ax.plot(angles, scores, color=color, linewidth=2)

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(modalities)
    ax.set_ylim(0, 100)
    ax.set_yticks([20, 40, 60, 80, 100])
    ax.set_yticklabels(["20", "40", "60", "80", "100"])

    ax.set_title(
        f"{report.sample_id}\nOverall: {report.overall_score:.1f} ({report.quality_tier})", y=1.1
    )

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig


def plot_missed_cleavage_dist(
    metrics, save_path: Optional[str] = None, show: bool = False, **kwargs
):
    _check_matplotlib()

    fig, ax = plt.subplots(figsize=(8, 5))

    categories = ["Missed Cleavage", "Efficient Cleavage"]
    sizes = [metrics.missed_cleavage_rate * 100, metrics.kr_site_efficiency * 100]
    colors = ["#D85A30", "#1D9E75"]

    wedges, texts, autotexts = ax.pie(
        sizes, labels=categories, colors=colors, autopct="%1.1f%%", startangle=90, explode=[0.05, 0]
    )

    ax.set_title(
        f"Proteomics QC\nCross-link Score: {metrics.cross_link_score:.1f}\nTier: {metrics.quality_tier}"
    )

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig
