#!/usr/bin/env python3
"""
FFPE-OmicsQC Visualization Demo
Generates example QC plots from actual data
"""

import warnings

warnings.filterwarnings("ignore")

import os
import sys

os.environ["MPLBACKEND"] = "Agg"

import matplotlib

matplotlib.use("Agg")

from ffpe_omicsqc import RNAQC, DNAQC, MultiomicQC

OUTPUT_DIR = "/mnt/d/MainResearch/ToolDev/qc_output"


def main():
    print("=" * 60)
    print("FFPE-OmicsQC Visualization Demo")
    print("=" * 60)

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    bam_path = "/mnt/d/MainResearch/ToolDev/wgEncodeUwRepliSeqBg02esG1bAlnRep1.bam"

    print("\n1. Running RNA QC on actual BAM file...")
    rna_qc = RNAQC(bam_file=bam_path, sample_id="WGEncode_Rep1")
    rna_metrics = rna_qc.run()

    print(f"   Fragmentation Score: {rna_metrics.fragmentation_score:.1f}")
    print(f"   Median Insert: {rna_metrics.median_insert_size}")
    print(f"   Quality Tier: {rna_metrics.quality_tier}")
    print(f"   Flags: {rna_metrics.flags}")

    print("\n2. Generating DNA QC metrics...")
    dna_qc = DNAQC(sample_id="Simulated_Deamination")
    dna_metrics = dna_qc.run(
        {
            "deamination_score": 62.0,
            "ct_transition_ratio": 0.35,
            "cpg_deamination_rate": 0.055,
            "non_cpg_deamination_rate": 0.008,
        }
    )
    print(f"   Deamination Score: {dna_metrics.deamination_score:.1f}")
    print(f"   CpG Rate: {dna_metrics.cpg_deamination_rate:.4f}")

    print("\n3. Generating Multi-omic report...")
    multi_qc = MultiomicQC(rna_bam=bam_path, sample_id="WGEncode_Integrated")
    report = multi_qc.run()
    print(f"   Overall Score: {report.overall_score:.1f}")
    print(f"   Quality Tier: {report.quality_tier}")

    print("\n4. Saving JSON reports...")
    rna_json = os.path.join(OUTPUT_DIR, "rna_qc_report.json")
    with open(rna_json, "w") as f:
        import json

        json.dump(rna_metrics.to_dict(), f, indent=2)
    print(f"   Saved: {rna_json}")

    multi_json = os.path.join(OUTPUT_DIR, "multiomic_report.json")
    with open(multi_json, "w") as f:
        f.write(report.to_json())
    print(f"   Saved: {multi_json}")

    print("\n5. Generating visualization plots...")
    try:
        from ffpe_omicsqc.viz import (
            plot_fragment_distribution,
            plot_deamination_profile,
            plot_quality_radar,
        )

        rna_plot = os.path.join(OUTPUT_DIR, "rna_fragmentation_qc.png")
        fig1 = plot_fragment_distribution(rna_metrics, save_path=rna_plot)
        print(f"   Saved: {rna_plot}")

        dna_plot = os.path.join(OUTPUT_DIR, "dna_deamination_qc.png")
        fig2 = plot_deamination_profile(dna_metrics, save_path=dna_plot)
        print(f"   Saved: {dna_plot}")

        radar_plot = os.path.join(OUTPUT_DIR, "multiomic_radar.png")
        fig3 = plot_quality_radar(report, save_path=radar_plot)
        print(f"   Saved: {radar_plot}")

    except ImportError as e:
        print(f"   Skipping plots (matplotlib issue): {e}")
    except Exception as e:
        print(f"   Error generating plots: {type(e).__name__}: {e}")
        import traceback

        traceback.print_exc()

    print("\n" + "=" * 60)
    print("Demo Complete!")
    print("=" * 60)
    print(f"\nOutput directory: {OUTPUT_DIR}")
    print("Files generated:")
    for f in sorted(os.listdir(OUTPUT_DIR)):
        fpath = os.path.join(OUTPUT_DIR, f)
        size = os.path.getsize(fpath) / 1024
        print(f"   - {f} ({size:.1f} KB)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
