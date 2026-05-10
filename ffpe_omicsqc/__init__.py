"""
FFPE-OmicsQC - FFPE Artifact Detector for Multi-Omic Pipelines

FFPE tissue is the gold standard in clinical archives, but introduces
unique artifacts that most bioinformatic tools ignore. This library
provides unified quality control across RNA-seq, DNA-seq, and
MS-based proteomics data from FFPE samples.

Features:
- RNA QC: Fragmentation score, insert size distribution, 3' bias
- DNA QC: C→T deamination rate, trinucleotide context analysis,
          FFPE artifact vs APOBEC signature distinction
- Proteomics QC: Missed cleavage rate, cross-link severity scoring
- Multi-omic: Weighted integration, quality tier determination,
              sample exclusion recommendation
- Visualization: Publication-ready plots for all metrics

Quick Start:
    >>> from ffpe_omicsqc import RNAQC, DNAQC, MultiomicQC
    >>> rna_qc = RNAQC("sample.bam")
    >>> metrics = rna_qc.run()
    >>> print(metrics.quality_tier)

    >>> multi_qc = MultiomicQC(
    ...     rna_bam="rna.bam",
    ...     dna_vcf="dna.vcf",
    ...     sample_id="BRCA_001"
    ... )
    >>> report = multi_qc.run()
    >>> print(report.overall_score)
"""

__version__ = "1.0.0"
__author__ = "Niche Bioinformatics Tools"

from .core import (
    QualityTier,
    score_to_tier,
    recommend_exclusion,
    MetricsBase,
    RNAMetrics,
    DNAMetrics,
    ProteomicsMetrics,
    MultiomicReport,
)

from .rna import RNAQC
from .dna import DNAQC
from .proteomics import ProteomicsQC
from .multiomic import MultiomicQC

from . import viz
from . import cli

__all__ = [
    "__version__",
    "__author__",
    "QualityTier",
    "score_to_tier",
    "recommend_exclusion",
    "MetricsBase",
    "RNAMetrics",
    "DNAMetrics",
    "ProteomicsMetrics",
    "MultiomicReport",
    "RNAQC",
    "DNAQC",
    "ProteomicsQC",
    "MultiomicQC",
    "viz",
    "cli",
]
