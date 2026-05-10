#!/usr/bin/env python3
"""Quick test script without pytest"""

from ffpe_omicsqc import RNAQC, DNAQC, ProteomicsQC, MultiomicQC, score_to_tier, recommend_exclusion
from ffpe_omicsqc.core import QualityTier

print("Testing score_to_tier...")
assert score_to_tier(95.0) == QualityTier.PASS.value
assert score_to_tier(75.0) == QualityTier.WARN.value
assert score_to_tier(55.0) == QualityTier.POOR.value
assert score_to_tier(35.0) == QualityTier.FAIL.value
print("  PASS")

print("\nTesting recommend_exclusion...")
assert recommend_exclusion(80.0, threshold=50.0) is False
assert recommend_exclusion(40.0, threshold=50.0) is True
print("  PASS")

print("\nTesting RNAQC...")
qc = RNAQC(sample_id="test_rna")
metrics = qc.run()
assert metrics.quality_tier is not None
assert 0 <= metrics.fragmentation_score <= 100
print(f"  Score: {metrics.fragmentation_score}, Tier: {metrics.quality_tier}")

good_metrics = qc.run({"fragmentation_score": 92.5})
assert good_metrics.quality_tier == QualityTier.PASS.value
print("  PASS")

print("\nTesting DNAQC...")
qc = DNAQC(sample_id="test_dna")
metrics = qc.run()
assert 0 <= metrics.artifact_probability <= 1
print(f"  Score: {metrics.deamination_score}, Artifact: {metrics.is_artifact}")
print("  PASS")

print("\nTesting MultiomicQC...")
qc = MultiomicQC(rna_bam="test.bam", dna_vcf="test.vcf", sample_id="BRCA_001")
report = qc.run()
assert report.sample_id == "BRCA_001"
assert "rna" in report.per_modality_scores
assert "dna" in report.per_modality_scores
print(f"  Overall Score: {report.overall_score}")
print(f"  Tier: {report.quality_tier}")
print(f"  Passes threshold: {report.passes_threshold}")
print("  PASS")

print("\nTesting JSON serialization...")
import json

json_str = report.to_json()
d = json.loads(json_str)
assert "overall_score" in d
assert "quality_tier" in d
print("  PASS")

print("\n" + "=" * 50)
print("ALL TESTS PASSED!")
print("=" * 50)
