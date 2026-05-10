import os
import subprocess
import sys


def run_command(cmd, description):
    print(f"\n{'=' * 60}")
    print(f"Running: {description}")
    print(f"Command: {cmd}")
    print("=" * 60)
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    print(f"STDOUT:\n{result.stdout}")
    if result.stderr:
        print(f"STDERR:\n{result.stderr}")
    print(f"Return code: {result.returncode}")
    return result.returncode == 0


def main():
    print("=" * 60)
    print("FFPE-OmicsQC: Complete Test Suite")
    print("=" * 60)

    all_passed = True

    all_passed &= run_command(
        "python -m pytest tests/test_ffpe_omicsqc.py -v", "Unit tests (pytest)"
    )

    bam_path = "wgEncodeUwRepliSeqBg02esG1bAlnRep1.bam"
    vcf_path = "test.vcf"

    if os.path.exists(bam_path):
        all_passed &= run_command(
            f"ffpe-qc rna -i {bam_path} -o qc_output/test_rna_cli.json --plot-output qc_output/test_rna_cli.png",
            "CLI RNA module with test BAM",
        )
    else:
        print(f"\nSkipping RNA CLI test: BAM file not found ({bam_path})")

    if os.path.exists(vcf_path):
        all_passed &= run_command(
            f"ffpe-qc dna -i {vcf_path} -o qc_output/test_dna_cli.json --plot-output qc_output/test_dna_cli.png",
            "CLI DNA module with test VCF",
        )
    else:
        print(f"\nSkipping DNA CLI test: VCF file not found ({vcf_path})")

    if os.path.exists(bam_path) and os.path.exists(vcf_path):
        all_passed &= run_command(
            f"ffpe-qc multi --rna-bam {bam_path} --dna-vcf {vcf_path} -o qc_output/test_multi_cli.json --plot-output qc_output/test_multi_radar.png",
            "CLI Multi-omic integration",
        )

    print("\n" + "=" * 60)
    if all_passed:
        print("SUCCESS: All tests passed!")
    else:
        print("FAILURE: Some tests failed.")
    print("=" * 60)

    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
