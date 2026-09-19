"""Command-line interface."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from .dna import DNAQC
from .multiomic import MultiomicQC
from .proteomics import ProteomicsQC
from .rna import RNAQC


def _write(value, output):
    text = value.to_json() if hasattr(value, "to_json") else json.dumps(asdict(value), indent=2)
    if output:
        Path(output).write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


def _score(value):
    for name in ("fragmentation_score", "deamination_score"):
        if hasattr(value, name):
            return float(getattr(value, name))
    return 100.0 * (1.0 - min(1.0, value.missed_cleavage_rate))


def build_parser():
    p = argparse.ArgumentParser(description="Research-only FFPE omics QC (unvalidated heuristics)")
    s = p.add_subparsers(dest="command", required=True)
    r = s.add_parser("rna")
    r.add_argument("--bam", required=True)
    r.add_argument("--sample-id")
    r.add_argument("-o", "--output")
    d = s.add_parser("dna")
    d.add_argument("--vcf", required=True)
    d.add_argument("--fasta")
    d.add_argument("--sample-id")
    d.add_argument("-o", "--output")
    x = s.add_parser("proteomics")
    x.add_argument("--peptides", required=True)
    x.add_argument("--sequence-column", default="sequence")
    x.add_argument("--sample-id")
    x.add_argument("-o", "--output")
    m = s.add_parser("multi")
    m.add_argument("--rna-bam")
    m.add_argument("--dna-vcf")
    m.add_argument("--dna-fasta")
    m.add_argument("--peptides")
    m.add_argument("--sequence-column", default="sequence")
    m.add_argument("--sample-id", default="multiomic_sample")
    m.add_argument("--threshold", type=float, default=50)
    m.add_argument("-o", "--output")
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    if a.command == "rna":
        result = RNAQC(a.bam, a.sample_id).run()
    elif a.command == "dna":
        result = DNAQC(a.vcf, a.fasta, a.sample_id).run()
    elif a.command == "proteomics":
        result = ProteomicsQC(a.peptides, a.sample_id, a.sequence_column).run()
    else:
        scores = {}
        if a.rna_bam:
            scores["rna"] = _score(RNAQC(a.rna_bam, a.sample_id).run())
        if a.dna_vcf:
            scores["dna"] = _score(DNAQC(a.dna_vcf, a.dna_fasta, a.sample_id).run())
        if a.peptides:
            scores["proteomics"] = _score(
                ProteomicsQC(a.peptides, a.sample_id, a.sequence_column).run()
            )
        result = MultiomicQC(scores, a.sample_id, a.threshold).run()
    _write(result, a.output)


if __name__ == "__main__":
    main()
