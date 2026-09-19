"""Proteomics QC from identified peptide sequences."""

import csv
import os
import statistics
from typing import Optional

from .core import ProteomicsMetrics, score_to_tier


class ProteomicsQC:
    def __init__(
        self,
        peptide_tsv: str,
        sample_id: Optional[str] = None,
        sequence_column: str = "sequence",
        enzyme: str = "trypsin",
    ):
        if not peptide_tsv:
            raise ValueError("peptide_tsv is required; raw mzML cannot reveal missed cleavages")
        self.peptide_tsv, self.sequence_column = peptide_tsv, sequence_column
        self.sample_id = sample_id or os.path.basename(peptide_tsv)
        if enzyme.lower() != "trypsin":
            raise ValueError("only trypsin rules are currently implemented")

    def run(self) -> ProteomicsMetrics:
        sequences = []
        try:
            with open(self.peptide_tsv, newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if not reader.fieldnames or self.sequence_column not in reader.fieldnames:
                    raise ValueError(f"TSV needs a {self.sequence_column!r} column")
                sequences = [
                    r[self.sequence_column].strip().upper()
                    for r in reader
                    if r.get(self.sequence_column, "").strip()
                ]
        except OSError as exc:
            raise ValueError(f"cannot read peptide TSV {self.peptide_tsv!r}: {exc}") from exc
        if not sequences:
            raise ValueError("peptide TSV contains no identified sequences")

        missed = sum(sum(1 for aa in seq[:-1] if aa in "KR") for seq in sequences)
        rate = missed / len(sequences)
        bounded = min(1.0, rate)
        score = 100.0 * (1.0 - bounded)
        flags = ["identification_dependent", "unvalidated_thresholds"]
        if rate > 0.4:
            flags.append("high_missed_cleavages")
        elif rate > 0.25:
            flags.append("elevated_missed_cleavages")
        return ProteomicsMetrics(
            quality_tier=score_to_tier(score),
            flags=flags,
            recommendation=(
                "Interpret with search-engine settings, digestion protocol, FDR, "
                "and a matched fresh-frozen or validated laboratory baseline."
            ),
            missed_cleavage_rate=rate,
            kr_site_efficiency=max(0.0, 1.0 - bounded),
            cross_link_score=None,
            peptide_length_mean=statistics.mean(map(len, sequences)),
            peptides_evaluated=len(sequences),
        )
