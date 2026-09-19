"""Shared result types and validation helpers.

Scores in this package are descriptive heuristics, not clinically validated
probabilities. Reports make that limitation explicit.
"""

from dataclasses import asdict, dataclass
from enum import Enum
from typing import Any, Dict, List, Optional


class QualityTier(str, Enum):
    PASS = "PASS"
    WARN = "WARN"
    POOR = "POOR"
    FAIL = "FAIL"


def _validated_score(score: float) -> float:
    value = float(score)
    if not 0.0 <= value <= 100.0:
        raise ValueError(f"score must be between 0 and 100, got {score!r}")
    return value


def score_to_tier(score: float) -> str:
    """Map an unvalidated 0-100 heuristic score to a descriptive tier."""
    score = _validated_score(score)
    if score >= 80:
        return QualityTier.PASS.value
    if score >= 60:
        return QualityTier.WARN.value
    if score >= 40:
        return QualityTier.POOR.value
    return QualityTier.FAIL.value


def recommend_exclusion(score: float, threshold: float = 50.0, sample_type: str = "tumor") -> bool:
    """Deprecated compatibility helper.

    A score alone cannot establish fitness for a biological endpoint. The
    return value is only a user-configured screening rule.
    """
    score = _validated_score(score)
    threshold = _validated_score(threshold)
    adjusted = threshold + 10 if sample_type.lower() == "normal" else threshold
    if sample_type.lower() == "ffpe_tumor":
        adjusted = threshold - 5
    return score < adjusted


@dataclass
class MetricsBase:
    quality_tier: str
    flags: List[str]
    recommendation: str
    method: str = "descriptive_heuristic_v1"
    validated: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class RNAMetrics(MetricsBase):
    fragmentation_score: float = 0.0
    median_insert_size: int = 0
    insert_size_std: float = 0.0
    high_quality_fraction: float = 0.0
    three_prime_bias_score: Optional[float] = None
    reads_evaluated: int = 0


@dataclass
class DNAMetrics(MetricsBase):
    deamination_score: float = 0.0
    ct_transition_ratio: float = 0.0
    cpg_deamination_rate: Optional[float] = None
    non_cpg_deamination_rate: Optional[float] = None
    artifact_probability: Optional[float] = None
    is_artifact: Optional[bool] = None
    variants_evaluated: int = 0


@dataclass
class ProteomicsMetrics(MetricsBase):
    missed_cleavage_rate: float = 0.0
    kr_site_efficiency: float = 0.0
    cross_link_score: Optional[float] = None
    peptide_length_mean: float = 0.0
    peptides_evaluated: int = 0


@dataclass
class MultiomicReport:
    sample_id: str
    overall_score: float
    quality_tier: str
    per_modality_scores: Dict[str, float]
    all_flags: List[str]
    recommendations: List[str]
    exclusion_threshold: float
    passes_threshold: bool
    method: str = "weighted_descriptive_heuristic_v1"
    validated: bool = False
    intended_use: str = "research_only"

    def to_json(self, indent: int = 2) -> str:
        import json

        return json.dumps(asdict(self), indent=indent)
