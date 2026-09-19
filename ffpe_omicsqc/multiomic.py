"""Explicit integration of already-computed modality scores."""

from typing import Dict, Optional

from .core import MultiomicReport, score_to_tier


class MultiomicQC:
    def __init__(
        self,
        scores: Dict[str, float],
        sample_id: str = "multiomic_sample",
        threshold: float = 50.0,
        weights: Optional[Dict[str, float]] = None,
    ):
        if not scores:
            raise ValueError("at least one measured modality score is required")
        unknown = set(scores) - {"rna", "dna", "proteomics"}
        if unknown:
            raise ValueError(f"unknown modalities: {sorted(unknown)}")
        if any(not 0 <= float(v) <= 100 for v in scores.values()):
            raise ValueError("all scores must be between 0 and 100")
        self.scores, self.sample_id, self.threshold = scores, sample_id, threshold
        self.weights = weights or dict.fromkeys(scores, 1.0)
        if set(self.weights) != set(scores) or any(v <= 0 for v in self.weights.values()):
            raise ValueError("weights must be positive and match the provided modalities")

    def run(self) -> MultiomicReport:
        denom = sum(self.weights.values())
        overall = sum(self.scores[k] * self.weights[k] for k in self.scores) / denom
        return MultiomicReport(
            sample_id=self.sample_id,
            overall_score=round(overall, 3),
            quality_tier=score_to_tier(overall),
            per_modality_scores={k: round(v, 3) for k, v in self.scores.items()},
            all_flags=["unvalidated_integration"],
            recommendations=[
                "Do not use this combined score for clinical decisions or sample exclusion until calibrated for a named downstream endpoint."
            ],
            exclusion_threshold=self.threshold,
            passes_threshold=overall >= self.threshold,
        )
