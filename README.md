# FFPE-OmicsQC

FFPE-OmicsQC summarizes quality signals from FFPE RNA-seq alignments, DNA variant calls, and identified proteomics peptides. It is meant for research workflows that need one place to inspect several assay types.

## Project status

This is an early, pre-validation release. The scores and tiers are descriptive heuristics. They are not calibrated probabilities, clinical claims, or automatic sample-exclusion rules. The repository does not claim benchmark accuracy yet.

Use the outputs as a starting point for investigation, then validate them against the downstream analysis you care about.

## Current behavior

The package stops when a dependency is missing, an input cannot be read, or the requested metric cannot be supported by the available data. It does not replace a failed measurement with a simulated or default value. If a quantity cannot be measured, the report uses `null`.

### RNA

RNA QC uses paired-end BAM or CRAM alignments to summarize insert size and mapping quality. Single-end read length is not treated as a substitute for fragment size. Annotation-aware gene-body coverage is needed to estimate 3' bias, so this release does not invent that value.

### DNA

DNA QC summarizes the SNV spectrum in a VCF or BCF. A called-variant file alone cannot prove that a variant is an FFPE artifact, so the report does not assign an artifact probability. Variant filtering should use read-level orientation-bias evidence and matched truth data where possible.

### Proteomics

Proteomics QC reads a TSV of identified peptide sequences and calculates missed-cleavage summaries for trypsin. Raw mzML spectra alone do not contain peptide identifications, so mzML is not accepted for this calculation.

### Multi-omic summary

The combined report accepts measured modality scores and uses equal weights unless you supply your own. The combined score is marked as unvalidated and should not be used for clinical decisions or automatic exclusion until it has been calibrated for a specific endpoint.

## Installation

```bash
python -m pip install -e '.[dev,bam]'
pytest
```

## Command-line examples

```bash
ffpe-qc rna --bam sample.bam -o rna.json
ffpe-qc dna --vcf calls.vcf.gz --fasta reference.fa -o dna.json
ffpe-qc proteomics --peptides peptides.tsv --sequence-column sequence -o proteomics.json
ffpe-qc multi --rna-bam sample.bam --dna-vcf calls.vcf.gz --peptides peptides.tsv -o report.json
```

## What a publishable validation study needs

A useful validation study should start with a clear endpoint for each assay. Examples include expression concordance, fusion recall, SNV precision and recall, copy-number concordance, peptide identification yield, and pathway reproducibility.

The study should include matched FFPE and fresh-frozen samples, several tissues and protocols, and an external holdout set. Thresholds and modality weights should be fitted on training data and locked before the holdout is evaluated. See [VALIDATION_PLAN.md](VALIDATION_PLAN.md) for the proposed study outline.

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md) before changing metrics or scientific claims. The project is MIT licensed. A citation and archived DOI can be added with the first public release that includes reproducible validation results.
