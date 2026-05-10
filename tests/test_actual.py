"""
Unit tests for FFPE-OmicsQC
Tests the actual working implementation.
"""

import json
import os
import tempfile
import sys


def test_core_imports():
    from ffpe_omicsqc.core import (
        QualityTier,
        score_to_tier,
        recommend_exclusion,
        MetricsBase,
        RNAMetrics,
        DNAMetrics,
        ProteomicsMetrics,
        MultiomicReport,
    )

    assert QualityTier.PASS.value == "PASS"
    assert QualityTier.FAIL.value == "FAIL"
    print("✓ Core imports OK")


def test_score_to_tier():
    from ffpe_omicsqc.core import score_to_tier, QualityTier

    assert score_to_tier(95) == QualityTier.PASS.value
    assert score_to_tier(80) == QualityTier.PASS.value
    assert score_to_tier(70) == QualityTier.WARN.value
    assert score_to_tier(60) == QualityTier.WARN.value
    assert score_to_tier(50) == QualityTier.POOR.value
    assert score_to_tier(40) == QualityTier.POOR.value
    assert score_to_tier(30) == QualityTier.FAIL.value
    print("✓ score_to_tier OK")


def test_recommend_exclusion():
    from ffpe_omicsqc.core import recommend_exclusion

    assert recommend_exclusion(80) == False
    assert recommend_exclusion(40) == True
    assert recommend_exclusion(45, sample_type="normal") == True
    assert recommend_exclusion(45, sample_type="ffpe_tumor") == False
    print("✓ recommend_exclusion OK")


def test_rna_metrics_dataclass():
    from ffpe_omicsqc.core import RNAMetrics

    metrics = RNAMetrics(
        fragmentation_score=75.0,
        median_insert_size=180,
        insert_size_std=45.0,
        high_quality_fraction=0.92,
        three_prime_bias_score=12.5,
        quality_tier="WARN",
        flags=["moderate_fragmentation"],
        recommendation="Consider FFPE-aware aligners",
    )

    assert metrics.fragmentation_score == 75.0
    assert metrics.median_insert_size == 180
    assert metrics.quality_tier == "WARN"
    assert "moderate_fragmentation" in metrics.flags

    d = metrics.to_dict()
    assert d["fragmentation_score"] == 75.0
    assert d["median_insert_size"] == 180
    print("✓ RNAMetrics dataclass OK")


def test_dna_metrics_dataclass():
    from ffpe_omicsqc.core import DNAMetrics

    metrics = DNAMetrics(
        deamination_score=65.0,
        ct_transition_ratio=1.8,
        cpg_deamination_rate=0.15,
        non_cpg_deamination_rate=0.08,
        artifact_probability=0.35,
        is_artifact=False,
        quality_tier="WARN",
        flags=["moderate_deamination"],
        recommendation="Monitor C→T transitions",
    )

    assert metrics.deamination_score == 65.0
    assert metrics.artifact_probability == 0.35
    assert metrics.is_artifact == False
    print("✓ DNAMetrics dataclass OK")


def test_multiomic_report():
    from ffpe_omicsqc.core import MultiomicReport

    report = MultiomicReport(
        sample_id="TEST_001",
        overall_score=72.5,
        quality_tier="WARN",
        per_modality_scores={"rna": 70.0, "dna": 75.0},
        all_flags=["rna_moderate_fragmentation"],
        recommendations=["Consider FFPE-aware methods"],
        exclusion_threshold=50.0,
        passes_threshold=True,
    )

    assert report.sample_id == "TEST_001"
    assert report.overall_score == 72.5
    assert report.passes_threshold == True
    print("✓ MultiomicReport dataclass OK")


def test_multiomic_report_json():
    from ffpe_omicsqc.core import MultiomicReport

    report = MultiomicReport(
        sample_id="JSON_TEST",
        overall_score=85.0,
        quality_tier="PASS",
        per_modality_scores={"rna": 90.0},
        all_flags=[],
        recommendations=["All good"],
        exclusion_threshold=50.0,
        passes_threshold=True,
    )

    json_str = report.to_json()
    data = json.loads(json_str)

    assert data["sample_id"] == "JSON_TEST"
    assert data["overall_score"] == 85.0
    assert data["quality_tier"] == "PASS"
    print("✓ MultiomicReport JSON serialization OK")


def test_rnaqc_simulated():
    from ffpe_omicsqc.rna import RNAQC

    rna_qc = RNAQC()
    metrics = rna_qc.run()

    assert metrics.fragmentation_score >= 0
    assert metrics.fragmentation_score <= 100
    assert metrics.median_insert_size > 0
    print("✓ RNAQC simulated mode OK")


def test_rnaqc_custom_params():
    from ffpe_omicsqc.rna import RNAQC

    rna_qc = RNAQC()
    metrics = rna_qc.run(
        {"fragmentation_score": 45.0, "median_insert_size": 100, "is_single_end": True}
    )

    assert metrics.fragmentation_score == 45.0
    assert metrics.median_insert_size == 100
    assert "single_end_data" in metrics.flags
    print("✓ RNAQC custom params OK")


def test_dnaqc_simulated():
    from ffpe_omicsqc.dna import DNAQC

    dna_qc = DNAQC()
    metrics = dna_qc.run()

    assert metrics.deamination_score >= 0
    assert metrics.deamination_score <= 100
    print("✓ DNAQC simulated mode OK")


def test_proteomicsqc_simulated():
    from ffpe_omicsqc.proteomics import ProteomicsQC

    prot_qc = ProteomicsQC()
    metrics = prot_qc.run()

    assert metrics.missed_cleavage_rate >= 0
    assert metrics.peptide_length_mean > 0
    print("✓ ProteomicsQC simulated mode OK")


def test_multiomicqc_rna_only():
    from ffpe_omicsqc.multiomic import MultiomicQC

    mqc = MultiomicQC(sample_id="RNA_ONLY")
    mqc.rna_bam = None
    mqc.dna_vcf = None
    mqc.proteomics_mzml = None

    from ffpe_omicsqc.rna import RNAQC
    from ffpe_omicsqc.dna import DNAQC

    class MockRNAQC:
        def run(self):
            from ffpe_omicsqc.core import RNAMetrics, score_to_tier

            return RNAMetrics(
                fragmentation_score=85.0,
                median_insert_size=200,
                insert_size_std=50.0,
                high_quality_fraction=0.95,
                three_prime_bias_score=8.0,
                quality_tier=score_to_tier(85.0),
                flags=[],
                recommendation="OK",
            )

    mqc.rna_qc = MockRNAQC()
    mqc.dna_qc = None
    mqc.prot_qc = None
    mqc.exclusion_threshold = 50.0
    mqc.sample_id = "TEST_RNA"

    report = mqc.run()
    assert report.overall_score >= 50
    assert "rna" in report.per_modality_scores
    print("✓ MultiomicQC RNA-only OK")


def test_multiomicqc_full():
    from ffpe_omicsqc.core import RNAMetrics, DNAMetrics, ProteomicsMetrics, score_to_tier

    class MockQC:
        def __init__(self, score_type, value):
            self.score_type = score_type
            self.value = value

        def run(self):
            if self.score_type == "rna":
                return RNAMetrics(
                    fragmentation_score=self.value,
                    median_insert_size=180,
                    insert_size_std=45.0,
                    high_quality_fraction=0.9,
                    three_prime_bias_score=10.0,
                    quality_tier=score_to_tier(self.value),
                    flags=[],
                    recommendation="OK",
                )
            elif self.score_type == "dna":
                return DNAMetrics(
                    deamination_score=self.value,
                    ct_transition_ratio=1.5,
                    cpg_deamination_rate=0.1,
                    non_cpg_deamination_rate=0.05,
                    artifact_probability=0.1,
                    is_artifact=False,
                    quality_tier=score_to_tier(self.value),
                    flags=[],
                    recommendation="OK",
                )
            else:
                return ProteomicsMetrics(
                    missed_cleavage_rate=(100 - self.value) / 100.0,
                    kr_site_efficiency=0.9,
                    cross_link_score=5.0,
                    peptide_length_mean=14.0,
                    quality_tier=score_to_tier(self.value),
                    flags=[],
                    recommendation="OK",
                )

    from ffpe_omicsqc.multiomic import MultiomicQC

    mqc = MultiomicQC(sample_id="FULL_TEST")
    mqc.rna_qc = MockQC("rna", 80.0)
    mqc.dna_qc = MockQC("dna", 70.0)
    mqc.prot_qc = MockQC("proteomics", 90.0)
    mqc.exclusion_threshold = 50.0

    report = mqc.run()
    assert report.overall_score > 0
    assert len(report.per_modality_scores) == 3
    print("✓ MultiomicQC full integration OK")


def test_pysam_import():
    try:
        import pysam

        print(f"✓ pysam version: {pysam.__version__}")
        return True
    except ImportError:
        print("⚠ pysam not installed (skipped)")
        return False


def test_matplotlib_import():
    try:
        import matplotlib

        matplotlib.use("Agg")
        print(f"✓ matplotlib version: {matplotlib.__version__}")
        return True
    except ImportError:
        print("⚠ matplotlib not installed (skipped)")
        return False


def main():
    print("\n" + "=" * 60)
    print("FFPE-OmicsQC: Unit Tests")
    print("=" * 60 + "\n")

    tests = [
        ("Core imports", test_core_imports),
        ("score_to_tier", test_score_to_tier),
        ("recommend_exclusion", test_recommend_exclusion),
        ("RNAMetrics", test_rna_metrics_dataclass),
        ("DNAMetrics", test_dna_metrics_dataclass),
        ("MultiomicReport", test_multiomic_report),
        ("MultiomicReport JSON", test_multiomic_report_json),
        ("RNAQC simulated", test_rnaqc_simulated),
        ("RNAQC custom params", test_rnaqc_custom_params),
        ("DNAQC simulated", test_dnaqc_simulated),
        ("ProteomicsQC simulated", test_proteomicsqc_simulated),
        ("MultiomicQC RNA-only", test_multiomicqc_rna_only),
        ("MultiomicQC full", test_multiomicqc_full),
        ("pysam import", test_pysam_import),
        ("matplotlib import", test_matplotlib_import),
    ]

    passed = 0
    failed = 0
    skipped = 0

    for name, test_func in tests:
        try:
            test_func()
            passed += 1
        except Exception as e:
            print(f"✗ {name} FAILED: {e}")
            import traceback

            traceback.print_exc()
            failed += 1

    print("\n" + "=" * 60)
    print(f"Results: {passed} passed, {failed} failed, {skipped} skipped")
    print("=" * 60)

    return failed


if __name__ == "__main__":
    sys.exit(main())
