from dataclasses import dataclass, asdict
from enum import Enum
from typing import Any, Dict, List


class QualityTier(Enum):
    PASS = "PASS"
    WARN = "WARN"
    POOR = "POOR"
    FAIL = "FAIL"


def score_to_tier(score: float) -> str:
    if score >= 80:
        return QualityTier.PASS.value
    elif score >= 60:
        return QualityTier.WARN.value
    elif score >= 40:
        return QualityTier.POOR.value
    else:
        return QualityTier.FAIL.value


def recommend_exclusion(score: float, threshold: float = 50.0, sample_type: str = "tumor") -> bool:
    adjusted_threshold = threshold
    if sample_type.lower() == "normal":
        adjusted_threshold = threshold + 10
    elif sample_type.lower() == "ffpe_tumor":
        adjusted_threshold = threshold - 5

    return score < adjusted_threshold


@dataclass
class MetricsBase:
    quality_tier: str
    flags: List[str]
    recommendation: str

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class RNAMetrics(MetricsBase):
    fragmentation_score: float
    median_insert_size: int
    insert_size_std: float
    high_quality_fraction: float
    three_prime_bias_score: float


@dataclass
class DNAMetrics(MetricsBase):
    deamination_score: float
    ct_transition_ratio: float
    cpg_deamination_rate: float
    non_cpg_deamination_rate: float
    artifact_probability: float
    is_artifact: bool


@dataclass
class ProteomicsMetrics(MetricsBase):
    missed_cleavage_rate: float
    kr_site_efficiency: float
    cross_link_score: float
    peptide_length_mean: float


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

    def to_json(self, indent: int = 2) -> str:
        import json

        return json.dumps(asdict(self), indent=indent)
