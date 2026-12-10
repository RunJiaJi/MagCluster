"""Tests for Step 2 search statistical guards: fixed Z/domZ, domain i-Evalue, and bias ratio."""

from types import SimpleNamespace
import pytest
from typer.testing import CliRunner

from magcluster.cli import app
from magcluster.core.predict import PredictedGene
from magcluster.core.search import (
    DEFAULT_DOM_IEVALUE_CUTOFF,
    DEFAULT_MAX_BIAS_RATIO,
    DEFAULT_SEARCH_SPACE_Z,
    MagnetosomeSearcher,
    _compute_hit_coverages,
    _passes_bias_guard,
)

RUNNER = CliRunner()

MAMK_SEQ = (
    "MSEGEGQAKNRLFLGIDLGTSHTAVMTSRGKKFLLKSVVGYPKDVIGLKLLGRPYVVGDE"
    "AFEMRSYLDLRYPLQDGVLSEISDRDIEVARHLLTHVVKSAEPGANDEICAVIGVPARAS"
    "GANKALLLKMAQEVVHTALVVSEPFMVGYGLDKLNNTIIVDIGAGTTDICALKGTVPGPE"
    "DQVTLTKAGNYLDERLQNAILERHPELQMNTNVACAVKEQFSFVGARGEAATFEFRAAGK"
    "PVRCDVTESVKIACEALMPDIIESIEILLRSFQPEYQATVLQNIVFAGGGSRIRGLAAYV"
    "KDKLRPFGNADVTCVKDPTFDGCRGALRLAEELPPQYWCQLGDVSGQ"
)


def _mock_domain(hmm_from, hmm_to, target_from, target_to, i_evalue, included=True):
    aln = SimpleNamespace(
        hmm_from=hmm_from,
        hmm_to=hmm_to,
        target_from=target_from,
        target_to=target_to,
        hmm_length=200,
        target_length=200,
    )
    return SimpleNamespace(alignment=aln, i_evalue=i_evalue, included=included)


def test_fixed_search_space_z_guarantees_slice_invariance():
    """With default Z=4000, E-value and dom i-Evalue stay identical across 1 vs 501 input proteins."""
    mamk = PredictedGene("mamK", "ctg1", 1, 3 * len(MAMK_SEQ), 1, 0, MAMK_SEQ)
    decoys = [
        PredictedGene(f"decoy_{i}", "ctg1", 1000 + i * 300, 1299 + i * 300, 1, i + 1, "ACDEFGHIKLMNPQRSTVWY" * 5)
        for i in range(500)
    ]

    fixed = MagnetosomeSearcher()
    assert fixed.search_space_z == DEFAULT_SEARCH_SPACE_Z == 4000
    h_small = fixed.search_genes([mamk])["mamK"]
    h_large = fixed.search_genes([mamk] + decoys)["mamK"]

    assert h_small.evalue == pytest.approx(h_large.evalue, rel=1e-9, abs=1e-300)
    assert h_small.best_dom_ievalue == pytest.approx(h_large.best_dom_ievalue, rel=1e-9, abs=1e-300)
    assert h_small.score == pytest.approx(h_large.score, abs=1e-6)
    assert h_small.bias == pytest.approx(h_large.bias, abs=1e-6)

    # Dynamic Z=0 scales E-value linearly with input sequence count (~501x)
    dynamic = MagnetosomeSearcher(search_space_z=0)
    hd_small = dynamic.search_genes([mamk])["mamK"]
    hd_large = dynamic.search_genes([mamk] + decoys)["mamK"]
    ratio = hd_large.evalue / hd_small.evalue
    assert 450.0 <= ratio <= 550.0


def test_compute_hit_coverages_enforces_dom_ievalue_no_weak_fallback():
    """Weak domains (i_evalue > cutoff) must not contribute to coverage or trigger fallback."""
    weak_only_hit = SimpleNamespace(
        domains=[
            _mock_domain(1, 70, 1, 70, i_evalue=5e-2, included=True),
            _mock_domain(71, 140, 71, 140, i_evalue=2e-2, included=True),
        ]
    )
    hcov, scov, best_ie, n_pass = _compute_hit_coverages(weak_only_hit, 200, 200, dom_ievalue_cutoff=1e-3)
    assert (hcov, scov, n_pass) == (0.0, 0.0, 0)
    assert best_ie == 1.0

    mixed_hit = SimpleNamespace(
        domains=[
            _mock_domain(1, 80, 1, 80, i_evalue=1e-8, included=True),
            _mock_domain(81, 160, 81, 160, i_evalue=5e-2, included=True),  # weak repeat excluded
        ]
    )
    hcov, scov, best_ie, n_pass = _compute_hit_coverages(mixed_hit, 200, 200, dom_ievalue_cutoff=1e-3)
    assert n_pass == 1
    assert hcov == pytest.approx(0.40)
    assert scov == pytest.approx(0.40)
    assert best_ie == pytest.approx(1e-8)


def test_bias_guard_thresholds_for_regular_and_short_hmms():
    """Regular HMMs (M>=120) reject bias_ratio>=0.50; short HMMs (M<120) relax to 0.70."""
    # Regular HMM (M=220)
    assert _passes_bias_guard(score=60.0, bias=40.0, hmm_len=220, max_bias_ratio=0.50) is True   # 0.40
    assert _passes_bias_guard(score=40.0, bias=40.0, hmm_len=220, max_bias_ratio=0.50) is False  # 0.50
    assert _passes_bias_guard(score=30.0, bias=50.0, hmm_len=220, max_bias_ratio=0.50) is False  # 0.625

    # Short transmembrane HMM (M=75 < 120) relaxes ceiling to 0.70
    assert _passes_bias_guard(score=30.0, bias=40.0, hmm_len=75, max_bias_ratio=0.50) is True    # 0.571 < 0.70
    assert _passes_bias_guard(score=25.0, bias=60.0, hmm_len=75, max_bias_ratio=0.50) is False   # 0.706 >= 0.70

    # Disabled when max_bias_ratio == 1.0
    assert _passes_bias_guard(score=10.0, bias=90.0, hmm_len=220, max_bias_ratio=1.0) is True


def test_searcher_and_cli_parameter_validation(tmp_path):
    with pytest.raises(ValueError, match="search_space_z"):
        MagnetosomeSearcher(search_space_z=-1)
    with pytest.raises(ValueError, match="dom_ievalue_cutoff"):
        MagnetosomeSearcher(dom_ievalue_cutoff=-1e-5)
    with pytest.raises(ValueError, match="max_bias_ratio"):
        MagnetosomeSearcher(max_bias_ratio=0.0)
    with pytest.raises(ValueError, match="max_bias_ratio"):
        MagnetosomeSearcher(max_bias_ratio=1.1)

    faa = tmp_path / "one.faa"
    faa.write_text(f">g1\n{MAMK_SEQ}\n", encoding="utf-8")

    # Invalid CLI --max-bias-ratio 0 fails with exit code 2
    res_bad = RUNNER.invoke(app, ["run", str(faa), "-o", str(tmp_path / "bad"), "--max-bias-ratio", "0", "--no-plot"])
    assert res_bad.exit_code == 2

    # Valid run writes 16-column TSV with dom_ievalue, bias & tier and logs parameters
    out_dir = tmp_path / "ok"
    res_ok = RUNNER.invoke(
        app,
        [
            "run", str(faa), "-o", str(out_dir), "--no-plot",
            "--search-space-z", "4000", "--dom-ievalue", "1e-3", "--max-bias-ratio", "0.5",
        ],
    )
    assert res_ok.exit_code == 0, res_ok.output
    lines = (out_dir / "one_mgc_genes.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0].endswith("\thmm_cov\tseq_cov\tdom_ievalue\tbias\ttier")
    cols = lines[1].split("\t")
    assert len(cols) == 16
    assert float(cols[13]) <= DEFAULT_DOM_IEVALUE_CUTOFF
    assert float(cols[14]) >= 0.0
    assert cols[15] == "strict"

    log_txt = (out_dir / "magcluster.log").read_text(encoding="utf-8")
    assert "search_space_z: 4000" in log_txt
    assert "dom_ievalue: 0.001" in log_txt
    assert f"max_bias_ratio: {DEFAULT_MAX_BIAS_RATIO:g}" in log_txt
