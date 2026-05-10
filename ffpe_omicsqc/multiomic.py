from typing import Optional, Dict, List

from .core import MultiomicReport, score_to_tier
from .rna import RNAQC
from .dna import DNAQC
from .proteomics import ProteomicsQC


class MultiomicQC:
    def __init__(
        self,
        rna_bam: Optional[str] = None,
        dna_vcf: Optional[str] = None,
        proteomics_mzml: Optional[str] = None,
        sample_id: Optional[str] = None,
        exclusion_threshold: float = 50.0,
    ):
        self.rna_bam = rna_bam
        self.dna_vcf = dna_vcf
        self.proteomics_mzml = proteomics_mzml
        self.sample_id = sample_id or "multiomic_sample"
        self.exclusion_threshold = exclusion_threshold

        self.rna_qc = RNAQC(rna_bam, sample_id=sample_id) if rna_bam else None
        self.dna_qc = DNAQC(dna_vcf, sample_id=sample_id) if dna_vcf else None
        self.prot_qc = (
            ProteomicsQC(proteomics_mzml, sample_id=sample_id) if proteomics_mzml else None
        )

    def run(self) -> MultiomicReport:
        scores: Dict[str, float] = {}
        all_flags: List[str] = []
        recommendations: List[str] = []

        if self.rna_qc:
            rna_metrics = self.rna_qc.run()
            scores["rna"] = rna_metrics.fragmentation_score
            all_flags.extend([f"rna_{f}" for f in rna_metrics.flags])
            if rna_metrics.flags:
                recommendations.append(f"RNA: {rna_metrics.recommendation}")

        if self.dna_qc:
            dna_metrics = self.dna_qc.run()
            scores["dna"] = dna_metrics.deamination_score
            all_flags.extend([f"dna_{f}" for f in dna_metrics.flags])
            if dna_metrics.flags:
                recommendations.append(f"DNA: {dna_metrics.recommendation}")

        if self.prot_qc:
            prot_metrics = self.prot_qc.run()
            prot_score = 100.0 - (prot_metrics.missed_cleavage_rate * 100)
            scores["proteomics"] = prot_score
            all_flags.extend([f"prot_{f}" for f in prot_metrics.flags])
            if prot_metrics.flags:
                recommendations.append(f"Proteomics: {prot_metrics.recommendation}")

        if not scores:
            raise ValueError("At least one modality must be provided")

        weights = {"rna": 0.35, "dna": 0.35, "proteomics": 0.30}

        overall_score = 0.0
        total_weight = 0.0

        for modality, score in scores.items():
            weight = weights.get(modality, 1.0 / len(scores))
            overall_score += score * weight
            total_weight += weight

        overall_score = overall_score / total_weight if total_weight > 0 else 0.0

        tier = score_to_tier(overall_score)

        passes_threshold = overall_score >= self.exclusion_threshold

        if not recommendations:
            recommendations = [
                "All modalities pass quality thresholds. Proceed with standard analysis."
            ]

        return MultiomicReport(
            sample_id=self.sample_id,
            overall_score=round(overall_score, 1),
            quality_tier=tier,
            per_modality_scores={k: round(v, 1) for k, v in scores.items()},
            all_flags=all_flags,
            recommendations=recommendations,
            exclusion_threshold=self.exclusion_threshold,
            passes_threshold=passes_threshold,
        )
