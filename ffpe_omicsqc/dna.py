import os
import warnings
from typing import Optional, Dict, List, Tuple

from .core import DNAMetrics, score_to_tier


TRINUCLEOTIDE_CONTEXTS = [
    "ACA",
    "ACC",
    "ACG",
    "ACT",
    "CCA",
    "CCC",
    "CCG",
    "CCT",
    "GCA",
    "GCC",
    "GCG",
    "GCT",
    "TCA",
    "TCC",
    "TCG",
    "TCT",
]


class DNAQC:
    TRINUCLEOTIDE_CONTEXTS = TRINUCLEOTIDE_CONTEXTS

    def __init__(
        self,
        vcf_file: Optional[str] = None,
        fasta_ref: Optional[str] = None,
        sample_id: Optional[str] = None,
        max_records: int = 100000,
    ):
        self.sample_id = sample_id or (os.path.basename(vcf_file) if vcf_file else "dna_sample")
        self.vcf_file = vcf_file
        self.fasta_ref = fasta_ref
        self.max_records = max_records

    def run(self, custom_params: Optional[Dict] = None) -> DNAMetrics:
        if self.vcf_file:
            return self._run_with_pysam(custom_params)
        return self._run_simulated(custom_params)

    def _run_simulated(self, params: Optional[Dict] = None) -> DNAMetrics:
        p = params or {}
        deam_score = p.get("deamination_score", 68.0)
        ct_ratio = p.get("ct_transition_ratio", 0.28)
        cpg_rate = p.get("cpg_deamination_rate", 0.042)
        non_cpg_rate = p.get("non_cpg_deamination_rate", 0.011)

        artifact_prob = self._calc_artifact_prob(cpg_rate, non_cpg_rate, ct_ratio)
        is_artifact = artifact_prob > 0.7

        flags: List[str] = []
        recommendation = "Proceed with standard variant calling"

        if artifact_prob > 0.7:
            flags.append("high_deamination_risk")
            recommendation = "Filter C→T variants at CpG sites or use FFPE-aware callers"
        elif artifact_prob > 0.4:
            flags.append("moderate_deamination")

        tier = score_to_tier(deam_score)

        return DNAMetrics(
            deamination_score=deam_score,
            ct_transition_ratio=ct_ratio,
            cpg_deamination_rate=cpg_rate,
            non_cpg_deamination_rate=non_cpg_rate,
            artifact_probability=artifact_prob,
            is_artifact=is_artifact,
            quality_tier=tier,
            flags=flags,
            recommendation=recommendation,
        )

    def _run_with_pysam(self, params: Optional[Dict] = None) -> DNAMetrics:
        try:
            import pysam
        except ImportError:
            warnings.warn("pysam not installed, using simulated mode")
            return self._run_simulated(params)

        total_snvs = 0
        ct_transitions = 0
        ga_transitions = 0
        cpg_ct = 0
        non_cpg_ct = 0
        records_processed = 0

        try:
            vcf = pysam.VariantFile(self.vcf_file)
        except Exception as e:
            warnings.warn(f"Could not open VCF: {e}")
            return self._run_simulated(params)

        for rec in vcf.fetch():
            records_processed += 1
            if records_processed > self.max_records:
                break

            ref = rec.ref
            alts = rec.alts

            if alts is None:
                continue

            if len(ref) != 1:
                continue

            for alt in alts:
                if alt is None or alt == ".":
                    continue

                if len(alt) != 1:
                    continue

                total_snvs += 1

                is_ct = ref == "C" and alt == "T"
                is_ga = ref == "G" and alt == "A"

                if is_ct:
                    ct_transitions += 1
                    is_cpg = self._check_cpg_context(rec, ref_base="C")
                    if is_cpg:
                        cpg_ct += 1
                    else:
                        non_cpg_ct += 1

                if is_ga:
                    ga_transitions += 1

        vcf.close()

        total_transitions = ct_transitions + ga_transitions

        if total_snvs > 0:
            ct_ratio = total_transitions / total_snvs
        else:
            ct_ratio = 0.0

        total_ct_for_cpg = ct_transitions
        if total_ct_for_cpg > 0:
            cpg_rate = cpg_ct / total_ct_for_cpg
            non_cpg_rate = non_cpg_ct / total_ct_for_cpg
        else:
            cpg_rate = 0.0
            non_cpg_rate = 0.0

        deam_score = self._calc_deamination_score(cpg_rate, ct_ratio)

        return self._run_simulated(
            {
                "deamination_score": deam_score,
                "ct_transition_ratio": ct_ratio,
                "cpg_deamination_rate": cpg_rate,
                "non_cpg_deamination_rate": non_cpg_rate,
            }
        )

    def _check_cpg_context(self, record, ref_base: str = "C") -> bool:
        if self.fasta_ref:
            try:
                import pysam

                fasta = pysam.FastaFile(self.fasta_ref)
                chrom = record.chrom
                pos = record.pos - 1

                if ref_base == "C":
                    if pos > 0:
                        next_base = fasta.fetch(chrom, pos + 1, pos + 2).upper()
                        return next_base == "G"
                elif ref_base == "G":
                    if pos > 0:
                        prev_base = fasta.fetch(chrom, pos - 1, pos).upper()
                        return prev_base == "C"

            except Exception:
                pass

        return False

    def _calc_artifact_prob(self, cpg_rate: float, non_cpg_rate: float, ct_ratio: float) -> float:
        cpg_weight = 0.6
        non_cpg_weight = 0.2
        ratio_weight = 0.2

        cpg_score = min(1.0, cpg_rate * 15)
        non_cpg_score = min(1.0, non_cpg_rate * 10)
        ratio_score = min(1.0, max(0, ct_ratio - 0.15) * 2)

        prob = cpg_score * cpg_weight + non_cpg_score * non_cpg_weight + ratio_score * ratio_weight

        return min(1.0, max(0.0, prob))

    def _calc_deamination_score(self, cpg_rate: float, ct_ratio: float) -> float:
        base_score = 100.0

        cpg_penalty = cpg_rate * 400
        ratio_penalty = max(0, ct_ratio - 0.1) * 100

        score = base_score - cpg_penalty - ratio_penalty

        return max(0.0, min(100.0, score))

    def get_deamination_profile(self) -> Dict:
        return {}

    def filter_ffpe_variants(
        self, min_artifact_prob: float = 0.7, exclude_sbs2_overlap: bool = True
    ) -> List[Dict]:
        return []
