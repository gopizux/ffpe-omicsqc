"""Descriptive DNA variant-spectrum QC.

A VCF does not contain enough evidence to estimate an FFPE damage probability.
This module therefore reports spectrum summaries and never labels variants as
artifacts. Read-level orientation-bias tools should be used for that purpose.
"""

import os
from typing import Optional

from .core import DNAMetrics, score_to_tier


class DNAQC:
    def __init__(
        self,
        vcf_file: str,
        fasta_ref: Optional[str] = None,
        sample_id: Optional[str] = None,
        max_records: int = 100000,
    ):
        if not vcf_file:
            raise ValueError("vcf_file is required; simulated metrics are not supported")
        self.vcf_file, self.fasta_ref = vcf_file, fasta_ref
        self.sample_id = sample_id or os.path.basename(vcf_file)
        self.max_records = max_records

    def run(self) -> DNAMetrics:
        try:
            import pysam
        except ImportError as exc:
            raise RuntimeError("DNA QC requires pysam; install ffpe-omicsqc[bam]") from exc
        try:
            vcf = pysam.VariantFile(self.vcf_file)
        except Exception as exc:
            raise ValueError(f"cannot open VCF/BCF {self.vcf_file!r}: {exc}") from exc
        fasta = None
        if self.fasta_ref:
            try:
                fasta = pysam.FastaFile(self.fasta_ref)
            except Exception as exc:
                vcf.close()
                raise ValueError(f"cannot open reference FASTA {self.fasta_ref!r}: {exc}") from exc

        total = ctga = cpg_ct = noncpg_ct = 0
        try:
            for rec in vcf.fetch():
                if total >= self.max_records:
                    break
                if len(rec.ref) != 1 or not rec.alts:
                    continue
                for alt in rec.alts:
                    if not alt or len(alt) != 1:
                        continue
                    total += 1
                    if (rec.ref, alt) in {("C", "T"), ("G", "A")}:
                        ctga += 1
                    if rec.ref == "C" and alt == "T" and fasta is not None:
                        next_base = fasta.fetch(rec.chrom, rec.pos, rec.pos + 1).upper()
                        if next_base == "G":
                            cpg_ct += 1
                        else:
                            noncpg_ct += 1
        finally:
            vcf.close()
            if fasta is not None:
                fasta.close()
        if total == 0:
            raise ValueError("no biallelic single-nucleotide variants were available for DNA QC")

        ratio = ctga / total
        # A transparent descriptive score, deliberately not called a probability.
        score = max(0.0, 100.0 - max(0.0, ratio - 0.15) * 100.0)
        denom = cpg_ct + noncpg_ct
        flags = ["vcf_spectrum_only", "unvalidated_thresholds"]
        return DNAMetrics(
            quality_tier=score_to_tier(score),
            flags=flags,
            recommendation=(
                "Use read-level orientation-bias metrics and matched truth for FFPE "
                "artifact filtering; this VCF summary is not causal evidence."
            ),
            deamination_score=round(score, 3),
            ct_transition_ratio=ratio,
            cpg_deamination_rate=(cpg_ct / denom if denom else None),
            non_cpg_deamination_rate=(noncpg_ct / denom if denom else None),
            artifact_probability=None,
            is_artifact=None,
            variants_evaluated=total,
        )
