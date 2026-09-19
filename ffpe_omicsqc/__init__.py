"""FFPE-OmicsQC research package."""

from .core import (
    DNAMetrics,
    MetricsBase,
    MultiomicReport,
    ProteomicsMetrics,
    QualityTier,
    RNAMetrics,
    recommend_exclusion,
    score_to_tier,
)
from .dna import DNAQC
from .multiomic import MultiomicQC
from .proteomics import ProteomicsQC
from .rna import RNAQC

__version__ = "0.2.0"
__author__ = "Gopi Malagasi"
__all__ = [
    "DNAMetrics",
    "DNAQC",
    "MetricsBase",
    "MultiomicQC",
    "MultiomicReport",
    "ProteomicsMetrics",
    "ProteomicsQC",
    "QualityTier",
    "RNAMetrics",
    "RNAQC",
    "recommend_exclusion",
    "score_to_tier",
]
