import pytest
from ffpe_omicsqc.core import (
    Metrics,
    RNAFragmentationMetrics,
    RNASpliceMetrics,
    RNA3pBiasMetrics,
    DNADeaminationMetrics,
    DNACNADistortionMetrics,
    DNAFragmentationMetrics,
    ProteomicsMissedCleavageMetrics,
    ProteomicsCrosslinkMetrics,
    CombinedMetrics,
    QualityTier,
    MultiomicScore,
    normalize_score,
)
from ffpe_omicsqc.multiomic import MultiomicQC


def test_normalize_score():
    assert normalize_score(0.5, low=0.25, high=0.5, invert=False) == pytest.approx(1.0)
    assert normalize_score(0.25, low=0.25, high=0.5, invert=False) == pytest.approx(0.0)
    assert normalize_score(0.1, low=0.1, high=0.2, invert=True) == pytest.approx(0.0)
    assert normalize_score(0.05, low=0.1, high=0.2, invert=True) == pytest.approx(1.0)


def test_quality_tier():
    assert QualityTier.from_score(0.85) == QualityTier.PASS
    assert QualityTier.from_score(0.65) == QualityTier.WARN
    assert QualityTier.from_score(0.45) == QualityTier.POOR
    assert QualityTier.from_score(0.25) == QualityTier.FAIL
    assert QualityTier.from_score(0.9) >= QualityTier.PASS
    assert QualityTier.WARN > QualityTier.FAIL


def test_rna_metrics():
    frag_metrics = RNAFragmentationMetrics(
        median_insert_size=120, cv_insert_size=0.2, short_fragment_pct=15
    )
    assert frag_metrics.median_insert_size == 120
    assert frag_metrics.ffpe_probability() == 1.0
    assert frag_metrics.quality_score() == pytest.approx(0.1)

    splice_metrics = RNASpliceMetrics(intron_pct=40, intronic_read_pileups=5)
    assert splice_metrics.ffpe_probability() > 0.0


def test_dna_metrics():
    deam_metrics = DNADeaminationMetrics(transition_pct=45, ct_over_ga_ratio=2.5)
    assert deam_metrics.transition_pct == 45
    assert deam_metrics.ffpe_probability() > 0.5

    prob = deam_metrics.ffpe_probability
    assert prob >= 0.0
    assert prob <= 1.0


def test_proteomics_metrics():
    miss_cleave = ProteomicsMissedCleavageMetrics(
        missed_cleavage_rate=0.4, miscleavage_per_100_residues=1.5
    )
    assert miss_cleave.missed_cleavage_rate == 0.4
    assert miss_cleave.ffpe_probability() == 1.0


def test_combined_metrics():
    combined = CombinedMetrics()
    combined.rna_fragmentation = RNAFragmentationMetrics(
        median_insert_size=150, cv_insert_size=0.2, short_fragment_pct=20
    )
    combined.dna_deamination = DNADeaminationMetrics(transition_pct=30, ct_over_ga_ratio=1.2)

    score = combined.multiomic_score()
    assert isinstance(score, MultiomicScore)
    assert score.overall >= 0.0
    assert score.overall <= 1.0


def test_multiomic_qc():
    mqc = MultiomicQC()
    mqc.rna_quality_score = 0.8
    mqc.dna_quality_score = 0.6
    mqc.proteomics_quality_score = 0.9

    score = mqc.compute_multiomic_score()
    assert score.overall > 0.0
    assert score.overall <= 1.0
    assert "Weighted integration" in score.interpretation

    assert mqc.overall_tier() == QualityTier.WARN
    assert not mqc.should_exclude_sample()


def test_multiomic_weights():
    mqc = MultiomicQC(weights={"rna": 0.5, "dna": 0.3, "proteomics": 0.2})
    mqc.rna_quality_score = 1.0
    mqc.dna_quality_score = 0.0
    mqc.proteomics_quality_score = 0.0

    score = mqc.compute_multiomic_score()
    assert score.overall == pytest.approx(0.5)


def test_threshold_adjustment():
    from ffpe_omicsqc.core import RNAFragmentationMetrics

    RNAFragmentationMetrics.set_thresholds(median_insert_low=140)
    metrics = RNAFragmentationMetrics(
        median_insert_size=130, cv_insert_size=0.2, short_fragment_pct=10
    )
    assert metrics.ffpe_probability() > 0.0

    RNAFragmentationMetrics.set_thresholds(median_insert_low=120)


def test_contribution_breakdown():
    combined = CombinedMetrics()
    combined.rna_fragmentation = RNAFragmentationMetrics(
        median_insert_size=110, cv_insert_size=0.15, short_fragment_pct=25
    )
    combined.dna_deamination = DNADeaminationMetrics(transition_pct=35, ct_over_ga_ratio=1.5)

    score = combined.multiomic_score()
    assert len(score.contributions) > 0
    assert any(c.name == "RNA Fragmentation" for c in score.contributions)


def test_metrics_to_dict():
    metrics = RNAFragmentationMetrics(
        median_insert_size=120,
        cv_insert_size=0.2,
        short_fragment_pct=15,
        insert_size_std=24,
        qc_passed=True,
        flags=["single_end_mode"],
    )

    d = metrics.to_dict()
    assert d["median_insert_size"] == 120
    assert d["short_fragment_pct"] == 15
    assert d["qc_passed"] == True
    assert "single_end_mode" in d["flags"]

    from_json = Metrics.from_dict(d)
    assert from_json.median_insert_size == 120


def test_metrics_json_roundtrip():
    from ffpe_omicsqc.core import CombinedMetrics, MultiomicScore

    combined = CombinedMetrics()
    combined.rna_fragmentation = RNAFragmentationMetrics(
        median_insert_size=120, cv_insert_size=0.2, short_fragment_pct=15
    )
    combined.dna_deamination = DNADeaminationMetrics(transition_pct=35, ct_over_ga_ratio=1.5)

    json_str = combined.to_json(indent=2)
    assert "RNAFragmentationMetrics" in json_str
    assert "DNADeaminationMetrics" in json_str

    from_json = CombinedMetrics.from_json(json_str)
    assert from_json.rna_fragmentation is not None
    assert from_json.rna_fragmentation.median_insert_size == 120

    score = combined.multiomic_score()
    score_json = score.to_json()
    score_from_json = MultiomicScore.from_json(score_json)
    assert score_from_json.overall == pytest.approx(score.overall)


def test_empty_combined_metrics():
    combined = CombinedMetrics()
    score = combined.multiomic_score()
    assert score.overall == 0.0
    assert score.tier == QualityTier.FAIL
