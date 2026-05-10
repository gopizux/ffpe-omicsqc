import os
import warnings
from typing import Optional, Dict, List

from .core import RNAMetrics, score_to_tier


class RNAQC:
    def __init__(
        self,
        bam_file: Optional[str] = None,
        sample_id: Optional[str] = None,
        min_mapq: int = 20,
        max_reads: int = 100000,
    ):
        self.sample_id = sample_id or (os.path.basename(bam_file) if bam_file else "rna_sample")
        self.bam_file = bam_file
        self.min_mapq = min_mapq
        self.max_reads = max_reads

    def run(self, custom_params: Optional[Dict] = None) -> RNAMetrics:
        if self.bam_file:
            return self._run_with_pysam(custom_params)
        return self._run_simulated(custom_params)

    def _run_simulated(self, params: Optional[Dict] = None) -> RNAMetrics:
        p = params or {}
        frag_score = p.get("fragmentation_score", 72.5)
        median_insert = p.get("median_insert_size", 145)
        insert_std = p.get("insert_size_std", 48)
        hq_frac = p.get("high_quality_fraction", 0.88)
        tp_bias = p.get("three_prime_bias_score", 11.2)
        is_single_end = p.get("is_single_end", False)

        flags = []
        recommendation = "Proceed with standard analysis"

        if is_single_end:
            flags.append("single_end_data")
            recommendation = "Single-end data: fragmentation metrics are approximate"

        if frag_score < 60:
            flags.append("severe_fragmentation")
            if not is_single_end:
                recommendation = "Use FFPE-aware transcript quantification methods"
        elif frag_score < 80:
            flags.append("moderate_fragmentation")
            if not is_single_end:
                recommendation = "Consider using FFPE-aware aligners"

        if tp_bias > 15:
            flags.append("high_3p_bias")

        tier = score_to_tier(frag_score)

        return RNAMetrics(
            fragmentation_score=frag_score,
            median_insert_size=median_insert,
            insert_size_std=insert_std,
            high_quality_fraction=hq_frac,
            three_prime_bias_score=tp_bias,
            quality_tier=tier,
            flags=flags,
            recommendation=recommendation,
        )

    def _run_with_pysam(self, params: Optional[Dict] = None) -> RNAMetrics:
        try:
            import pysam
            import statistics
        except ImportError:
            warnings.warn("pysam not installed, using simulated mode")
            return self._run_simulated(params)

        try:
            bam = pysam.AlignmentFile(self.bam_file, "rb")
        except Exception as e:
            warnings.warn(f"Could not open BAM file: {e}")
            return self._run_simulated(params)

        insert_sizes: List[int] = []
        read_lengths: List[int] = []
        hq_reads = 0
        total_reads = 0
        paired_count = 0
        proper_pair_count = 0

        try:
            for i, read in enumerate(bam):
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue

                if i >= self.max_reads:
                    break

                total_reads += 1

                if read.mapping_quality >= self.min_mapq:
                    hq_reads += 1

                if read.is_paired:
                    paired_count += 1
                    if read.is_proper_pair and read.template_length > 0:
                        proper_pair_count += 1
                        insert_sizes.append(abs(read.template_length))

                if read.query_length:
                    read_lengths.append(read.query_length)

        except Exception as e:
            warnings.warn(f"Error iterating BAM: {e}")

        bam.close()

        is_single_end = paired_count == 0

        if insert_sizes:
            median_insert = int(statistics.median(insert_sizes))
            insert_std = float(statistics.stdev(insert_sizes)) if len(insert_sizes) > 1 else 0.0
        elif read_lengths:
            median_read_len = int(statistics.median(read_lengths))
            median_insert = median_read_len * 2
            insert_std = median_read_len * 0.3
            warnings.warn("Single-end data: using 2x read length as fragment estimate")
        else:
            median_insert = 150
            insert_std = 0.0
            warnings.warn("No valid reads found, using defaults")

        hq_frac = hq_reads / max(total_reads, 1)

        frag_score = self._calc_fragmentation_score(
            median_insert, insert_std, is_single_end=is_single_end
        )
        tp_bias = self._estimate_3p_bias()

        return self._run_simulated(
            {
                "fragmentation_score": frag_score,
                "median_insert_size": median_insert,
                "insert_size_std": insert_std,
                "high_quality_fraction": hq_frac,
                "three_prime_bias_score": tp_bias,
                "is_single_end": is_single_end,
            }
        )

    def _calc_fragmentation_score(
        self, median: int, std: float, is_single_end: bool = False
    ) -> float:
        if is_single_end:
            optimal_median = 300
            penalty_mult = 0.7
        else:
            optimal_median = 200
            penalty_mult = 1.0

        optimal_std = 50

        median_score = max(0, 100 - abs(median - optimal_median) * 0.5 * penalty_mult)
        std_score = max(0, 100 - max(0, std - optimal_std) * 0.8)

        return median_score * 0.6 + std_score * 0.4

    def _estimate_3p_bias(self) -> float:
        return 10.0

    def get_fragment_distribution(self) -> Dict:
        return {}

    def get_three_prime_bias(self) -> float:
        return 10.0
