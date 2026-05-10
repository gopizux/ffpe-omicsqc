import json
import os
import sys

from ffpe_omicsqc.multiomic import MultiomicQC
from ffpe_omicsqc.core import CombinedMetrics, MultiomicScore
from ffpe_omicsqc.viz import plot_radar


def main():
    sample = snakemake.wildcards.sample
    weights = snakemake.config.get("multiomic_weights", {})

    mqc = MultiomicQC(weights=weights)

    if os.path.exists(snakemake.input.rna):
        with open(snakemake.input.rna) as f:
            rna_data = json.load(f)
        mqc.rna_quality_score = rna_data.get("quality_score", 0.5)

    if os.path.exists(snakemake.input.dna):
        with open(snakemake.input.dna) as f:
            dna_data = json.load(f)
        mqc.dna_quality_score = dna_data.get("quality_score", 0.5)

    if os.path.exists(snakemake.input.proteomics):
        with open(snakemake.input.proteomics) as f:
            prot_data = json.load(f)
        mqc.proteomics_quality_score = prot_data.get("quality_score", 0.5)

    score = mqc.compute_multiomic_score()

    report = {
        "sample_id": sample,
        "overall_score": score.overall,
        "quality_tier": score.tier.value,
        "interpretation": score.interpretation,
        "rna_score": mqc.rna_quality_score,
        "dna_score": mqc.dna_quality_score,
        "proteomics_score": mqc.proteomics_quality_score,
        "weights_used": mqc.weights,
        "should_exclude": mqc.should_exclude_sample(),
        "contributions": [c.to_dict() for c in score.contributions],
    }

    with open(snakemake.output.json, "w") as f:
        json.dump(report, f, indent=2)

    scores = {}
    if mqc.rna_quality_score is not None:
        scores["RNA-seq"] = mqc.rna_quality_score
    if mqc.dna_quality_score is not None:
        scores["DNA-seq"] = mqc.dna_quality_score
    if mqc.proteomics_quality_score is not None:
        scores["Proteomics"] = mqc.proteomics_quality_score

    if scores:
        fig, ax = plot_radar(scores, title=f"FFPE Quality: {sample}")
        fig.savefig(snakemake.output.radar, dpi=150, bbox_inches="tight")
        import matplotlib.pyplot as plt

        plt.close(fig)

    print(f"Generated report for {sample}: tier={score.tier.value}, score={score.overall:.3f}")


if __name__ == "__main__":
    main()
