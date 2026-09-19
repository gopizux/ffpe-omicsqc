import json

import pytest

from ffpe_omicsqc.core import score_to_tier
from ffpe_omicsqc.multiomic import MultiomicQC
from ffpe_omicsqc.proteomics import ProteomicsQC
from ffpe_omicsqc.rna import RNAQC


def test_score_bounds_and_tiers():
    assert score_to_tier(80) == "PASS" and score_to_tier(40) == "POOR"
    with pytest.raises(ValueError):
        score_to_tier(101)


def test_no_simulated_inputs():
    with pytest.raises(ValueError):
        RNAQC("")


def test_multiomic_equal_default_weights():
    report = MultiomicQC({"rna": 80, "dna": 60}, sample_id="s1").run()
    assert report.overall_score == 70 and report.validated is False
    assert json.loads(report.to_json())["intended_use"] == "research_only"


def test_proteomics_from_peptide_tsv(tmp_path):
    p = tmp_path / "peptides.tsv"
    p.write_text("sequence\nPEPTIDEKAA\nPEPTIDE\n")
    m = ProteomicsQC(str(p)).run()
    assert m.peptides_evaluated == 2 and m.missed_cleavage_rate == 0.5
