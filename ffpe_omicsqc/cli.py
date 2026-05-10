import sys
import argparse
import json

from .core import recommend_exclusion
from .rna import RNAQC
from .dna import DNAQC
from .proteomics import ProteomicsQC
from .multiomic import MultiomicQC


def main():
    parser = argparse.ArgumentParser(
        description="FFPE-OmicsQC - FFPE Artifact Detector for Multi-Omic Pipelines",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  ffpe-qc rna --bam sample_rna.bam -o rna_report.json
  ffpe-qc dna --vcf sample_dna.vcf -o dna_report.json
  ffpe-qc multi --bam rna.bam --vcf dna.vcf -o report.json
        """,
    )

    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    rna_parser = subparsers.add_parser("rna", help="RNA-seq FFPE QC")
    rna_parser.add_argument("--bam", help="Input BAM file")
    rna_parser.add_argument("--sample-id", default="rna_sample", help="Sample ID")
    rna_parser.add_argument("-o", "--output", help="Output JSON file")

    dna_parser = subparsers.add_parser("dna", help="DNA-seq FFPE QC")
    dna_parser.add_argument("--vcf", help="Input VCF file")
    dna_parser.add_argument("--fasta", help="Reference FASTA for trinucleotide context")
    dna_parser.add_argument("--sample-id", default="dna_sample", help="Sample ID")
    dna_parser.add_argument("-o", "--output", help="Output JSON file")

    prot_parser = subparsers.add_parser("proteomics", help="Proteomics FFPE QC")
    prot_parser.add_argument("--mzml", help="Input mzML file")
    prot_parser.add_argument("--sample-id", default="prot_sample", help="Sample ID")
    prot_parser.add_argument("-o", "--output", help="Output JSON file")

    multi_parser = subparsers.add_parser("multi", help="Multi-omic integrated QC")
    multi_parser.add_argument("--bam", help="RNA BAM file")
    multi_parser.add_argument("--vcf", help="DNA VCF file")
    multi_parser.add_argument("--mzml", help="Proteomics mzML file")
    multi_parser.add_argument("--sample-id", default="multi_sample", help="Sample ID")
    multi_parser.add_argument("--threshold", type=float, default=50.0, help="Exclusion threshold")
    multi_parser.add_argument("-o", "--output", help="Output JSON file")

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        sys.exit(0)

    result = None

    if args.command == "rna":
        qc = RNAQC(args.bam, sample_id=args.sample_id)
        result = qc.run()
        print(f"\n=== RNA FFPE QC Results ===")
        print(f"Sample: {args.sample_id}")
        print(f"Fragmentation Score: {result.fragmentation_score:.1f}")
        print(f"Median Insert Size: {result.median_insert_size}")
        print(f"Quality Tier: {result.quality_tier}")
        print(f"Flags: {result.flags}")
        print(f"Recommendation: {result.recommendation}")

    elif args.command == "dna":
        qc = DNAQC(args.vcf, fasta_ref=args.fasta, sample_id=args.sample_id)
        result = qc.run()
        print(f"\n=== DNA FFPE QC Results ===")
        print(f"Sample: {args.sample_id}")
        print(f"Deamination Score: {result.deamination_score:.1f}")
        print(f"C→T Transition Ratio: {result.ct_transition_ratio:.3f}")
        print(f"Artifact Probability: {result.artifact_probability:.2f}")
        print(f"Is FFPE Artifact: {result.is_artifact}")
        print(f"Quality Tier: {result.quality_tier}")
        print(f"Flags: {result.flags}")
        print(f"Recommendation: {result.recommendation}")

    elif args.command == "proteomics":
        qc = ProteomicsQC(args.mzml, sample_id=args.sample_id)
        result = qc.run()
        print(f"\n=== Proteomics FFPE QC Results ===")
        print(f"Sample: {args.sample_id}")
        print(f"Missed Cleavage Rate: {result.missed_cleavage_rate:.2f}")
        print(f"Cross-Link Score: {result.cross_link_score:.1f}")
        print(f"Quality Tier: {result.quality_tier}")
        print(f"Flags: {result.flags}")
        print(f"Recommendation: {result.recommendation}")

    elif args.command == "multi":
        if not any([args.bam, args.vcf, args.mzml]):
            print("Error: At least one modality (--bam, --vcf, or --mzml) must be provided")
            print("\nExample:")
            print("  ffpe-qc multi --sample-id TEST_001 --bam data/rna.bam")
            sys.exit(1)

        qc = MultiomicQC(
            rna_bam=args.bam,
            dna_vcf=args.vcf,
            proteomics_mzml=args.mzml,
            sample_id=args.sample_id,
            exclusion_threshold=args.threshold,
        )
        result = qc.run()
        print(f"\n=== Multi-Omic FFPE QC Report ===")
        print(f"Sample: {result.sample_id}")
        print(f"Overall Score: {result.overall_score:.1f}/100")
        print(f"Quality Tier: {result.quality_tier}")
        print(f"Per Modality Scores: {result.per_modality_scores}")
        print(f"Flags: {result.all_flags}")
        print(f"\nRecommendations:")
        for rec in result.recommendations:
            print(f"  - {rec}")
        print(f"\nPasses Threshold ({args.threshold}): {result.passes_threshold}")

    if args.output and result:
        with open(args.output, "w") as f:
            if hasattr(result, "to_json"):
                f.write(result.to_json())
            elif hasattr(result, "to_dict"):
                json.dump(result.to_dict(), f, indent=2)
        print(f"\nResults written to: {args.output}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
