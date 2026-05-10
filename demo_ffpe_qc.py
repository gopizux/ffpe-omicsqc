#!/usr/bin/env python3
"""
FFPE-OmicsQC - Quick Start Demo
"""

import json
from ffpe_omicsqc import RNAQC, DNAQC, ProteomicsQC, MultiomicQC, recommend_exclusion


def demo_rna_qc():
    print("=" * 60)
    print("1. RNA FFPE Quality Control Demo")
    print("=" * 60)

    rna_qc = RNAQC(sample_id="BRCA_FFPE_001")
    metrics = rna_qc.run()

    print(f"\nSample: {rna_qc.sample_id}")
    print(f"  Fragmentation Score:   {metrics.fragmentation_score:.1f}/100")
    print(f"  Median Insert Size:    {metrics.median_insert_size} bp")
    print(f"  Quality Tier:          {metrics.quality_tier}")
    print(f"  Flags:                  {metrics.flags}")
    print(f"  Recommendation:         {metrics.recommendation}")

    return metrics.to_dict()


def demo_dna_qc():
    print("\n" + "=" * 60)
    print("2. DNA FFPE Quality Control Demo")
    print("=" * 60)

    dna_qc = DNAQC(sample_id="BRCA_FFPE_001")
    metrics = dna_qc.run()

    print(f"\nSample: {dna_qc.sample_id}")
    print(f"  Deamination Score:         {metrics.deamination_score:.1f}/100")
    print(f"  Artifact Probability:      {metrics.artifact_probability:.2f}")
    print(f"  Is Likely FFPE Artifact:   {metrics.is_artifact}")
    print(f"  Quality Tier:              {metrics.quality_tier}")
    print(f"  Flags:                      {metrics.flags}")

    return metrics.to_dict()


def demo_multiomic_qc():
    print("\n" + "=" * 60)
    print("3. Multi-Omic Integrated QC Demo")
    print("=" * 60)

    multi_qc = MultiomicQC(
        rna_bam="dummy_rna.bam",
        dna_vcf="dummy_dna.vcf",
        sample_id="BRCA_FFPE_001",
        exclusion_threshold=50.0,
    )

    report = multi_qc.run()

    print(f"\nSample: {report.sample_id}")
    print(f"  Overall FFPE-QC Score:    {report.overall_score:.1f}/100")
    print(f"  Quality Tier:              {report.quality_tier}")
    print(f"  Passes Threshold:          {report.passes_threshold}")

    print(f"\n  Per-Modality Scores:")
    for modality, score in report.per_modality_scores.items():
        print(f"    {modality}: {score:.1f}")

    print(f"\n  Recommendations:")
    for rec in report.recommendations:
        print(f"    - {rec}")

    return report.to_json()


def main():
    print("\n" + "=" * 60)
    print("    FFPE-OmicsQC - Quick Start Demonstration")
    print("=" * 60)

    demo_rna_qc()
    demo_dna_qc()
    demo_multiomic_qc()

    print("\n" + "=" * 60)
    print("Demo Complete!")
    print("=" * 60)
    print("\nDocumentation: FFPE_OmicsQC_DOCS.md")


if __name__ == "__main__":
    main()
