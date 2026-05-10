import pytest
from ffpe_omicsqc import RNAQC, DNAQC, ProteomicsQC, MultiomicQC, score_to_tier, recommend_exclusion
from ffpe_omicsqc.core import QualityTier


class TestScoreToTier:
    def test_pass_tier(self):
        assert score_to_tier(95.0) == QualityTier.PASS.value
        assert score_to_tier(80.0) == QualityTier.PASS.value

    def test_warn_tier(self):
        assert score_to_tier(75.0) == QualityTier.WARN.value
        assert score_to_tier(60.0) == QualityTier.WARN.value

    def test_poor_tier(self):
        assert score_to_tier(55.0) == QualityTier.POOR.value
        assert score_to_tier(40.0) == QualityTier.POOR.value

    def test_fail_tier(self):
        assert score_to_tier(35.0) == QualityTier.FAIL.value
        assert score_to_tier(0.0) == QualityTier.FAIL.value


class TestRecommendExclusion:
    def test_keep_high_score(self):
        assert recommend_exclusion(80.0, threshold=50.0) is False

    def test_exclude_low_score(self):
        assert recommend_exclusion(40.0, threshold=50.0) is True

    def test_sample_type_adjustment_normal(self):
        assert recommend_exclusion(52.0, sample_type="normal") is True

    def test_sample_type_adjustment_tumor(self):
        assert recommend_exclusion(52.0, sample_type="tumor") is False

    def test_sample_type_adjustment_ffpe(self):
        assert recommend_exclusion(52.0, sample_type="ffpe_tumor") is False


class TestRNAQC:
    def test_default_simulation(self):
        qc = RNAQC(sample_id="test_rna")
        metrics = qc.run()

        assert metrics.quality_tier is not None
        assert isinstance(metrics.fragmentation_score, float)
        assert 0 <= metrics.fragmentation_score <= 100
        assert isinstance(metrics.flags, list)

    def test_custom_params_good(self):
        qc = RNAQC(sample_id="good_rna")
        metrics = qc.run(
            {"fragmentation_score": 92.5, "median_insert_size": 195, "three_prime_bias_score": 5.2}
        )

        assert metrics.quality_tier == QualityTier.PASS.value
        assert metrics.fragmentation_score == 92.5

    def test_custom_params_poor(self):
        qc = RNAQC(sample_id="bad_rna")
        metrics = qc.run(
            {"fragmentation_score": 35.0, "median_insert_size": 85, "three_prime_bias_score": 22.5}
        )

        assert metrics.quality_tier == QualityTier.FAIL.value
        assert "severe_fragmentation" in metrics.flags


class TestDNAQC:
    def test_default_simulation(self):
        qc = DNAQC(sample_id="test_dna")
        metrics = qc.run()

        assert metrics.quality_tier is not None
        assert isinstance(metrics.deamination_score, float)
        assert isinstance(metrics.artifact_probability, float)
        assert isinstance(metrics.is_artifact, bool)

    def test_artifact_probability_range(self):
        qc = DNAQC(sample_id="test_dna")
        metrics = qc.run()

        assert 0 <= metrics.artifact_probability <= 1


class TestProteomicsQC:
    def test_default_simulation(self):
        qc = ProteomicsQC(sample_id="test_prot")
        metrics = qc.run()

        assert metrics.quality_tier is not None
        assert isinstance(metrics.missed_cleavage_rate, float)
        assert 0 <= metrics.missed_cleavage_rate <= 1


class TestMultiomicQC:
    def test_rna_only(self):
        qc = MultiomicQC(rna_bam="test.bam", sample_id="test_multi")
        report = qc.run()

        assert report.sample_id == "test_multi"
        assert "rna" in report.per_modality_scores
        assert report.passes_threshold is True

    def test_dna_only(self):
        qc = MultiomicQC(dna_vcf="test.vcf", sample_id="test_multi")
        report = qc.run()

        assert "dna" in report.per_modality_scores

    def test_multi_modal(self):
        qc = MultiomicQC(rna_bam="test.bam", dna_vcf="test.vcf", sample_id="test_multi")
        report = qc.run()

        assert "rna" in report.per_modality_scores
        assert "dna" in report.per_modality_scores
        assert len(report.per_modality_scores) == 2

    def test_no_modality_error(self):
        qc = MultiomicQC(sample_id="test_multi")

        with pytest.raises(ValueError, match="At least one modality"):
            qc.run()

    def test_threshold(self):
        qc = MultiomicQC(rna_bam="test.bam", sample_id="test", exclusion_threshold=90.0)
        report = qc.run()

        assert report.exclusion_threshold == 90.0


class TestToDict:
    def test_rna_metrics_to_dict(self):
        qc = RNAQC(sample_id="test")
        metrics = qc.run()
        d = metrics.to_dict()

        assert isinstance(d, dict)
        assert "fragmentation_score" in d
        assert "quality_tier" in d

    def test_multiomic_report_json(self):
        qc = MultiomicQC(rna_bam="test.bam", sample_id="test")
        report = qc.run()
        json_str = report.to_json()

        assert isinstance(json_str, str)
        import json

        d = json.loads(json_str)
        assert "overall_score" in d
        assert "quality_tier" in d


class TestVizModule:
    def test_viz_imports(self):
        from ffpe_omicsqc import viz

        assert hasattr(viz, "plot_fragment_distribution")
        assert hasattr(viz, "plot_deamination_profile")
        assert hasattr(viz, "plot_quality_radar")
