# FFPE-OmicsQC

FFPE Artifact Detector for Multi-Omic Pipelines

## Overview

FFPE (Formalin-Fixed Paraffin-Embedded) tissue is the gold standard in clinical archives, but introduces unique artifacts that most bioinformatic tools ignore. **FFPE-OmicsQC** provides unified quality control across RNA-seq, DNA-seq, and MS-based proteomics data from FFPE samples.

## Features

- **RNA QC**: Fragmentation score, insert size distribution, single-end detection
- **DNA QC**: C→T deamination rate, VCF/gVCF parsing, FFPE artifact vs natural variation
- **Proteomics QC**: Missed cleavage rate, cross-link severity scoring
- **Multi-omic**: Weighted integration (35% RNA / 35% DNA / 30% Proteomics)
- **Quality Tiers**: PASS (≥80) → WARN (≥60) → POOR (≥40) → FAIL (<40)
- **Visualization**: Radar charts, bar plots, pie charts for all metrics
- **Snakemake Workflow**: Batch processing pipeline included

## Quick Start

```bash
# Clone the repo
git clone https://github.com/gopizux/ffpe-omicsqc.git
cd ffpe-omicsqc

# Run RNA QC
PYTHONPATH=. python3 -m ffpe_omicsqc.cli rna \
  --bam example_1.bam \
  --sample-id TEST_001 \
  -o qc_output/rna_report.json

# Run DNA QC
PYTHONPATH=. python3 -m ffpe_omicsqc.cli dna \
  --vcf example_2.vcf \
  --sample-id TEST_001 \
  -o qc_output/dna_report.json

# Run Multi-omic Integration
PYTHONPATH=. python3 -m ffpe_omicsqc.cli multi \
  --bam example_1.bam \
  --vcf example_2.vcf \
  --sample-id TEST_001 \
  --threshold 50.0 \
  -o qc_output/multiomic_report.json
```

## CLI Help

```
usage: ffpe-qc [-h] {rna,dna,proteomics,multi} ...

FFPE-OmicsQC - FFPE Artifact Detector for Multi-Omic Pipelines

positional arguments:
  {rna,dna,proteomics,multi}
                        Available commands
    rna                 RNA-seq FFPE QC
    dna                 DNA-seq FFPE QC
    proteomics          Proteomics FFPE QC
    multi               Multi-omic integrated QC

options:
  -h, --help            show this help message and exit
```

## Example Output

```
=== Multi-Omic FFPE QC Report ===
Sample: TEST_001
Overall Score: 60.0/100
Quality Tier: POOR
Per Modality Scores: {'rna': 52.1, 'dna': 67.8}

Recommendations:
  - RNA: Single-end data: fragmentation metrics are approximate

Passes Threshold (50.0): True
```

## Installation

### Dependencies
- Python ≥ 3.8
- pysam ≥ 0.19 (for BAM/VCF processing)
- matplotlib ≥ 3.5 (for visualization)

```bash
pip install pysam matplotlib
```

## Project Structure

```
ffpe-omicsqc/
├── ffpe_omicsqc/           # Main Python package
│   ├── __init__.py
│   ├── core.py             # Metrics, QualityTier, utilities
│   ├── rna.py              # RNAQC (BAM processing)
│   ├── dna.py              # DNAQC (VCF processing)
│   ├── proteomics.py       # ProteomicsQC
│   ├── multiomic.py        # Multiomic integration
│   ├── cli.py              # CLI entry point
│   └── viz.py              # Visualization
├── tests/                   # Unit tests
├── workflow/                # Snakemake batch workflow
│   ├── Snakefile
│   ├── config.yaml
│   ├── envs/
│   └── scripts/
├── example_1.bam            # Test BAM (truncated, single-end)
├── example_2.vcf            # Test VCF (chrM gVCF)
├── pyproject.toml           # Package configuration
├── FFPE_OmicsQC_DOCS.md     # Full documentation (~2500 lines)
├── demo_ffpe_qc.py          # Quick demo
└── visualization_demo.py    # Visualization + integration test
```

## Full Documentation

See `FFPE_OmicsQC_DOCS.md` for:
- Complete API reference
- Score calculation details
- Quality tier definitions
- Benchmarks and validation
- Integration with nf-core/Snakemake pipelines

## Quality Tiers

| Tier | Score Range | Interpretation |
|------|-------------|----------------|
| PASS | ≥ 80 | High quality, minimal FFPE artifacts |
| WARN | 60 - 79.9 | Moderate artifacts, caution in analysis |
| POOR | 40 - 59.9 | Significant artifacts, consider exclusion |
| FAIL | < 40 | Severe artifacts, sample likely unusable |

## License

MIT

## Contributing

Issues and pull requests welcome.
