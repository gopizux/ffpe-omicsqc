# FFPE-OmicsQC

**FFPE Artifact Detector for Multi-Omic Pipelines**

<p align="center">
  <a href="#features">Features</a> •
  <a href="#quick-start">Quick Start</a> •
  <a href="#installation">Installation</a> •
  <a href="#cli-usage">CLI Usage</a> •
  <a href="#quality-tiers">Quality Tiers</a>
</p>

---

## Overview

FFPE (Formalin-Fixed Paraffin-Embedded) tissue is the gold standard in clinical archives, preserving millions of patient samples for decades. However, the fixation and embedding process introduces **unique artifacts** that most bioinformatic tools simply ignore:

| Artifact | RNA-seq | DNA-seq | Proteomics |
|----------|---------|---------|------------|
| Fragmentation | Severe 3' bias, short inserts | Small fragment bias | Cross-linking |
| Base changes | N/A | C→T deamination at CpG sites | N/A |
| Peptide issues | N/A | N/A | Missed cleavages, formaldehyde cross-links |

**FFPE-OmicsQC** provides unified quality control across RNA-seq, DNA-seq, and MS-based proteomics data from FFPE samples.

---

## Features

### RNA QC
- ✅ BAM file processing via `pysam`
- ✅ Insert size distribution analysis
- ✅ Single-end vs paired-end detection
- ✅ Fragmentation quality score (0-100)
- ✅ High-quality read fraction

### DNA QC
- ✅ VCF/BCF/gVCF file processing via `pysam`
- ✅ C→T / G→A transition counting
- ✅ Optional FASTA reference for trinucleotide context (CpG detection)
- ✅ FFPE artifact probability scoring
- ✅ Distinguishes FFPE artifacts from natural variation (APOBEC signatures, etc.)

### Proteomics QC
- ✅ Missed cleavage rate calculation
- ✅ Cross-link severity scoring
- ✅ Peptide length distribution

### Multi-Omic Integration
- ✅ Weighted score integration (35% RNA / 35% DNA / 30% Proteomics)
- ✅ Customizable weights
- ✅ Sample exclusion recommendation
- ✅ JSON report generation

### Visualization
- ✅ Radar charts for multi-omic quality
- ✅ Bar charts for individual metrics
- ✅ Pie charts for quality tier display

### Batch Processing
- ✅ Snakemake workflow included
- ✅ HTML summary report generation
- ✅ Per-sample QC results

---

## Quick Start

```bash
# Clone the repository
git clone https://github.com/gopizux/ffpe-omicsqc.git
cd ffpe-omicsqc

# Install dependencies
pip install pysam matplotlib

# Run with test files
PYTHONPATH=. python3 -m ffpe_omicsqc.cli --help
```

### Run Demo

```bash
# Quick demo (simulated data)
PYTHONPATH=. python3 demo_ffpe_qc.py

# Full visualization demo (uses test BAM/VCF)
PYTHONPATH=. python3 visualization_demo.py
```

---

## Installation

### Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| Python | ≥ 3.8 | Runtime |
| pysam | ≥ 0.19 | BAM/VCF file processing |
| matplotlib | ≥ 3.5 | Visualization |
| snakemake | ≥ 7.0 | Batch processing (optional) |
| pytest | ≥ 7.0 | Unit tests (optional) |

### Install via pip (editable)

```bash
cd ffpe-omicsqc
pip install -e .
```

---

## CLI Usage

### RNA QC

```bash
PYTHONPATH=. python3 -m ffpe_omicsqc.cli rna \
  --bam sample.bam \
  --sample-id PATIENT_001 \
  -o rna_qc_report.json
```

**Output:**
```
=== RNA FFPE QC Results ===
Sample: PATIENT_001
Fragmentation Score: 72.5/100
Median Insert Size: 145 bp
Quality Tier: WARN
Flags: ['moderate_fragmentation']
Recommendation: Consider using FFPE-aware aligners
```

### DNA QC

```bash
PYTHONPATH=. python3 -m ffpe_omicsqc.cli dna \
  --vcf sample.vcf.gz \
  --fasta reference.fasta \
  --sample-id PATIENT_001 \
  -o dna_qc_report.json
```

**Output:**
```
=== DNA FFPE QC Results ===
Sample: PATIENT_001
Deamination Score: 68.0/100
C→T Transition Ratio: 0.280
Artifact Probability: 0.45
Is FFPE Artifact: False
Quality Tier: WARN
Flags: ['moderate_deamination']
Recommendation: Proceed with standard variant calling
```

### Multi-Omic Integration

```bash
PYTHONPATH=. python3 -m ffpe_omicsqc.cli multi \
  --bam rna.bam \
  --vcf dna.vcf.gz \
  --sample-id PATIENT_001 \
  --threshold 50.0 \
  -o multiomic_report.json
```

**Output:**
```
=== Multi-Omic FFPE QC Report ===
Sample: PATIENT_001
Overall Score: 70.2/100
Quality Tier: WARN
Per Modality Scores: {'rna': 72.5, 'dna': 68.0}
Flags: ['rna_moderate_fragmentation', 'dna_moderate_deamination']

Recommendations:
  - RNA: Consider using FFPE-aware aligners
  - DNA: Proceed with standard variant calling

Passes Threshold (50.0): True
```

---

## Quality Tiers

| Tier | Score Range | Color | Interpretation |
|------|-------------|-------|----------------|
| **PASS** | ≥ 80 | 🟢 Green | High quality, minimal FFPE artifacts |
| **WARN** | 60 - 79.9 | 🟡 Yellow | Moderate artifacts, caution in analysis |
| **POOR** | 40 - 59.9 | 🟠 Orange | Significant artifacts, consider exclusion |
| **FAIL** | < 40 | 🔴 Red | Severe artifacts, sample likely unusable |

---

## Project Structure

```
ffpe-omicsqc/
├── ffpe_omicsqc/
│   ├── __init__.py          # Package exports + version
│   ├── core.py              # Metrics dataclasses, QualityTier enum, utilities
│   ├── rna.py               # RNAQC - BAM processing
│   ├── dna.py               # DNAQC - VCF processing
│   ├── proteomics.py        # ProteomicsQC
│   ├── multiomic.py         # Multi-omic weighted integration
│   ├── cli.py               # CLI entry point (ffpe-qc)
│   └── viz.py               # Visualization (radar, bar, pie)
├── tests/
│   ├── test_actual.py       # Comprehensive unit tests
│   └── run_all_tests.py     # Test runner
├── workflow/
│   ├── Snakefile            # Snakemake batch processing
│   ├── config.yaml          # Sample configuration
│   ├── envs/ffpe.yaml       # Conda environment
│   └── scripts/
│       ├── integrate_multiomic.py
│       └── generate_summary.py
├── example_1.bam            # Test BAM (truncated, single-end)
├── example_2.vcf            # Test VCF (chrM gVCF with 114 variants)
├── demo_ffpe_qc.py          # Quick demonstration
├── visualization_demo.py    # Full integration + visualization test
├── pyproject.toml           # Package configuration
├── FFPE_OmicsQC_DOCS.md     # Complete documentation (~2500 lines)
├── README.md                # This file
└── .gitignore
```

---

## Snakemake Workflow

For batch processing of multiple samples:

```bash
# Edit config.yaml with your sample paths
# Then run:
cd workflow
snakemake --cores 4
```

**Features:**
- Per-sample RNA/DNA/Proteomics QC
- Multi-omic integration
- HTML summary report with all samples
- Sample exclusion recommendations

---

## Full Documentation

See `FFPE_OmicsQC_DOCS.md` for:
- Complete API reference
- Score calculation formulas
- Quality tier definitions with thresholds
- Benchmarks and validation
- Integration with nf-core pipelines
- Custom threshold configuration
- Advanced examples

---

## API Quick Reference

```python
from ffpe_omicsqc import RNAQC, DNAQC, MultiomicQC
from ffpe_omicsqc.core import QualityTier

# RNA QC
rna_qc = RNAQC(bam_file="sample.bam", sample_id="TEST")
metrics = rna_qc.run()
print(f"Fragmentation Score: {metrics.fragmentation_score}")
print(f"Quality Tier: {metrics.quality_tier}")

# DNA QC
dna_qc = DNAQC(vcf_file="sample.vcf.gz", fasta_ref="ref.fasta")
metrics = dna_qc.run()
print(f"Artifact Probability: {metrics.artifact_probability}")
print(f"Is FFPE: {metrics.is_artifact}")

# Multi-omic
multi_qc = MultiomicQC(
    rna_bam="sample.bam",
    dna_vcf="sample.vcf.gz",
    sample_id="PATIENT_001",
    exclusion_threshold=50.0
)
report = multi_qc.run()
print(f"Overall Score: {report.overall_score}")
print(f"Passes Threshold: {report.passes_threshold}")
print(f"JSON: {report.to_json()}")
```

---

## Test Results

Using the included test files:

| File | Type | Result |
|------|------|--------|
| `example_1.bam` | RNA BAM | Fragmentation: 52.1 (POOR) - truncated, single-end |
| `example_2.vcf` | DNA VCF | Deamination: 67.8 (WARN) - chrM, high natural transitions |

**Note:** The test files are for demonstration purposes only. 
- `example_1.bam` is truncated (64KB) single-end data
- `example_2.vcf` is a chrM gVCF (mitochondrial DNA naturally has ~42% transition rate)

---

## How to Fix the Authentication Issue

To push to GitHub, you need a token with `repo` scope. Run this in your terminal:

```bash
gh auth login --git-protocol https --scopes repo,workflow
```

Then follow the prompts:
1. Select "GitHub.com"
2. Select "HTTPS"
3. Select "Login with a web browser"
4. Copy the one-time code
5. Press Enter to open the browser
6. Paste the code and authorize

Once authenticated, push with:
```bash
cd /mnt/d/MainResearch/ToolDev
git push origin main
```

---

## Citation

If you use FFPE-OmicsQC in your research, please cite:

```
FFPE-OmicsQC: FFPE Artifact Detector for Multi-Omic Pipelines
https://github.com/gopizux/ffpe-omicsqc
```

---

## License

MIT License - see LICENSE file for details.

---

## Contributing

Issues and pull requests are welcome. Please:
1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Add tests if applicable
5. Submit a pull request

---

<p align="center">
  <b>FFPE-OmicsQC</b><br>
  <i>Quality control for the world's largest clinical tissue archive</i>
</p>
