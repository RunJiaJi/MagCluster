"""Tests for Step 3 calibrated dual (GA_seq, GA_dom) cutoffs and GA-anchored MGC synteny rescue."""

from pathlib import Path
from typer.testing import CliRunner

from magcluster.cli import app
from magcluster.core.cluster import ClusterEngine
from magcluster.core.predict import PredictedGene
from magcluster.core.search import MagnetosomeHit, MagnetosomeSearcher

RUNNER = CliRunner()
TESTS_DIR = Path(__file__).resolve().parent
MAI_GZ = TESTS_DIR / "data" / "MSR-1_MAI90kb.fna.gz"


def _make_gene(idx: int, contig: str = "ctg1") -> PredictedGene:
    start = idx * 1000 + 1
    return PredictedGene(
        gene_id=f"g{idx}",
        contig_id=contig,
        start=start,
        end=start + 800,
        strand=1,
        gene_index=idx,
        translation="M" * 200,
    )


def _make_hit(
    idx: int,
    profile: str,
    family: str,
    role: str = "core",
    score: float = 200.0,
    tier: str = "strict",
    contig: str = "ctg1",
) -> MagnetosomeHit:
    start = idx * 1000 + 1
    return MagnetosomeHit(
        gene_id=f"g{idx}",
        contig_id=contig,
        profile=profile,
        parent_family=family,
        score=score,
        evalue=1e-40,
        role=role,
        lineage="Alpha_classical",
        color="#E63946",
        start=start,
        end=start + 800,
        strand=1,
        gene_index=idx,
        translation="M" * 200,
        hmm_cov=0.85,
        seq_cov=0.85,
        best_dom_ievalue=1e-35,
        bias=1.0,
        best_dom_score=score,
        tier=tier,
    )


def test_ga_anchored_synteny_rescue_recovers_neighbors_and_rejects_unanchored_clusters():
    """Sub-GA hits are rescued ONLY inside clusters anchored by >= threshold strict non-Feo families."""
    genes = [_make_gene(i) for i in range(40)]
    engine = ClusterEngine(max_intergenic_genes=5, min_distinct_families=3, flank_genes=2)

    # Region 1 (g2..g6): 3 strict families (MamA, MamI, MamP) + 2 divergent sub-GA core genes (MamB, MamE_full)
    # Region 2 (g25..g29): 0 strict anchors, 4 sub-GA hits -> MUST NOT form a false MGC!
    # Region 3 (g35): 1 distant sub-GA hit -> MUST NOT be rescued!
    strict_hits = {
        "g2": _make_hit(2, "MamA", "MamA", score=220.0, tier="strict"),
        "g4": _make_hit(4, "MamI", "MamI", score=75.0, tier="strict"),
        "g6": _make_hit(6, "MamP", "MamP", score=180.0, tier="strict"),
    }
    rescue_hits = {
        "g3": _make_hit(3, "MamB", "MamB", score=190.0, tier="context_rescued"),
        "g5": _make_hit(5, "MamE_full", "MamE", score=310.0, tier="context_rescued"),
        "g25": _make_hit(25, "MamB", "MamB", score=180.0, tier="context_rescued"),
        "g26": _make_hit(26, "MamM", "MamM", score=150.0, tier="context_rescued"),
        "g27": _make_hit(27, "MamK", "MamK", score=160.0, tier="context_rescued"),
        "g28": _make_hit(28, "MamA", "MamA", score=95.0, tier="context_rescued"),
        "g35": _make_hit(35, "MamQ", "MamQ", score=120.0, tier="context_rescued"),
    }

    clusters = engine.cluster_genome("test_mag", genes, strict_hits, rescue_hits=rescue_hits)
    assert len(clusters) == 1
    c = clusters[0]
    assert len(c.subclusters) == 1
    # All 5 syntenic genes in Region 1 (3 strict + 2 rescued) are kept; Region 2 & 3 are rejected
    assert c.clustered_hit_ids == {"g2", "g3", "g4", "g5", "g6"}
    assert c.distinct_magnetosome_families == {"MamA", "MamB", "MamI", "MamE", "MamP"}
    tiers = {h.gene_id: h.tier for h in c.core_hits}
    assert tiers == {
        "g2": "strict",
        "g3": "context_rescued",
        "g4": "strict",
        "g5": "context_rescued",
        "g6": "strict",
    }

    # With only 2 strict families + 3 sub-GA hits in Region 1, anchor gate rejects the cluster
    two_strict = {"g2": strict_hits["g2"], "g4": strict_hits["g4"]}
    assert engine.cluster_genome("test_mag", genes, two_strict, rescue_hits=rescue_hits) == []

    # Secondary subcluster (>=2 strict + >=1 rescued = >=3 total) is admitted ONLY when the
    # genome already has a primary anchor (>=3 strict families) elsewhere.
    strict_with_sec = {
        **strict_hits,
        "g25": _make_hit(25, "MamV", "MamV", role="accessory", score=400.0, tier="strict"),
        "g26": _make_hit(26, "MamR", "MamR", role="accessory", score=100.0, tier="strict"),
    }
    rescue_with_sec = {
        "g3": rescue_hits["g3"],
        "g27": _make_hit(27, "MamM", "MamM", score=124.0, tier="context_rescued"),
    }
    cl_sec = engine.cluster_genome("test_mag", genes, strict_with_sec, rescue_hits=rescue_with_sec)
    assert len(cl_sec) == 1 and len(cl_sec[0].subclusters) == 2
    assert cl_sec[0].clustered_hit_ids == {"g2", "g3", "g4", "g6", "g25", "g26", "g27"}
    # Without the primary anchor (Region 1), the 2-strict+1-rescued locus alone is STILL rejected
    only_sec_strict = {"g25": strict_with_sec["g25"], "g26": strict_with_sec["g26"]}
    assert engine.cluster_genome("test_mag", genes, only_sec_strict, rescue_hits={"g27": rescue_with_sec["g27"]}) == []


def test_dual_ga_dom_enforcement_on_calibrated_searcher():
    """Searcher loads both GA_seq and GA_dom from rules.yaml and respects -s override."""
    s = MagnetosomeSearcher()
    # MamA uses 2D (GA_seq=116.5, GA_dom=116.5) to block multi-TPR non-MTB repeats
    assert s.min_score_for("MamA") == 116.5
    assert s.min_dom_score_for("MamA") == 116.5
    assert s.rescue_score_for("MamA") == 52.4
    assert s.rescue_dom_score_for("MamA") == 52.4

    # Short unique profile with GA_seq < 25 keeps its lower GA_seq as rescue floor too
    assert s.min_score_for("MamI_5_greigite") == 18.0
    assert s.rescue_score_for("MamI_5_greigite") == 18.0

    # Explicit global -s override replaces GA_seq and disables GA_dom
    s_override = MagnetosomeSearcher(score_cutoff=30.0)
    assert s_override.min_score_for("MamA") == 30.0
    assert s_override.min_dom_score_for("MamA") == 0.0
    assert s_override.rescue_score_for("MamA") == 30.0


def test_cli_db_shows_ga_cutoffs_and_no_context_rescue_flag(tmp_path):
    res_db = RUNNER.invoke(app, ["db"])
    assert res_db.exit_code == 0
    assert "GA (seq/dom)" in res_db.output
    assert "MamO_Nter" in res_db.output and "MamO_Cter" in res_db.output

    out_strict = tmp_path / "strict_only"
    res_run = RUNNER.invoke(
        app,
        ["run", str(MAI_GZ), "-o", str(out_strict), "--no-plot", "--no-context-rescue"],
    )
    assert res_run.exit_code == 0, res_run.output
    log_txt = (out_strict / "magcluster.log").read_text(encoding="utf-8")
    assert "context_rescue: disabled (--no-context-rescue)" in log_txt
    tsv_lines = (out_strict / "MSR-1_MAI90kb_mgc_genes.tsv").read_text(encoding="utf-8").splitlines()
    assert tsv_lines[0].endswith("\ttier")
    assert all(line.split("\t")[15] == "strict" for line in tsv_lines[1:])
