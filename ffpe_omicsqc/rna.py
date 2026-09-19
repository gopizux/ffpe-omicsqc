"""RNA alignment QC for FFPE research samples."""

import os
import statistics
from typing import List, Optional

from .core import RNAMetrics, score_to_tier


class RNAQC:
    def __init__(
        self,
        bam_file: str,
        sample_id: Optional[str] = None,
        min_mapq: int = 20,
        max_reads: int = 100000,
    ):
        if not bam_file:
            raise ValueError("bam_file is required; simulated metrics are not supported")
        self.bam_file = bam_file
        self.sample_id = sample_id or os.path.basename(bam_file)
        self.min_mapq = min_mapq
        self.max_reads = max_reads

    def run(self) -> RNAMetrics:
        try:
            import pysam
        except ImportError as exc:
            raise RuntimeError("RNA QC requires pysam; install ffpe-omicsqc[bam]") from exc
        try:
            bam = pysam.AlignmentFile(self.bam_file, "rb")
        except Exception as exc:
            raise ValueError(f"cannot open BAM/CRAM {self.bam_file!r}: {exc}") from exc

        inserts: List[int] = []
        total = high_quality = paired = 0
        try:
            for read in bam.fetch(until_eof=True):
                if total >= self.max_reads:
                    break
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                total += 1
                high_quality += int(read.mapping_quality >= self.min_mapq)
                if (
                    read.is_paired
                    and read.is_read1
                    and read.is_proper_pair
                    and read.template_length
                ):
                    paired += 1
                    inserts.append(abs(read.template_length))
        finally:
            bam.close()

        if total == 0:
            raise ValueError("no primary mapped reads were available for RNA QC")
        if not inserts:
            raise ValueError(
                "insert-size QC requires paired-end alignments with proper pairs; "
                "single-end read length is not a fragment-size substitute"
            )

        median = int(statistics.median(inserts))
        std = float(statistics.stdev(inserts)) if len(inserts) > 1 else 0.0
        score = self._fragmentation_heuristic(median, std)
        flags = ["unvalidated_thresholds"]
        if score < 60:
            flags.append("severe_fragmentation")
        elif score < 80:
            flags.append("moderate_fragmentation")
        recommendation = (
            "Use this descriptive screen with DV200/RIN, library protocol, gene-body coverage, "
            "and a validated downstream assay endpoint."
        )
        return RNAMetrics(
            quality_tier=score_to_tier(score),
            flags=flags,
            recommendation=recommendation,
            fragmentation_score=round(score, 3),
            median_insert_size=median,
            insert_size_std=round(std, 3),
            high_quality_fraction=high_quality / total,
            three_prime_bias_score=None,
            reads_evaluated=total,
        )

    @staticmethod
    def _fragmentation_heuristic(median: int, std: float) -> float:
        median_score = max(0.0, 100.0 - abs(median - 200.0) * 0.5)
        spread_score = max(0.0, 100.0 - max(0.0, std - 50.0) * 0.8)
        return 0.6 * median_score + 0.4 * spread_score
