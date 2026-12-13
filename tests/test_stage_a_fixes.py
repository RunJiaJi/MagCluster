"""Unit and integration tests for Stage A fixes:
  A1: Decoupled same-family subtype competition (no GA-asymmetry hijacking)
  A2: GA/NC-aware synteny rescue floors (block DmeF / low-score paralogs)
  A3: Tiered bidirectional coverage (--min-seq-cov) & short transmembrane HMM coverage
  A4: FeoAB syntenic bridging & companion operon absorption inside confirmed MGCs
  A5: Linear contig-edge truncated gene HMM coverage exemption
"""

import pytest
from typer.testing import CliRunner

from magcluster.cli import app
from magcluster.core.cluster import ClusterEngine
from magcluster.core.predict import PredictedGene
from magcluster.core.scoring import ClusterScorer
from magcluster.core.search import (
    DEFAULT_SEQ_COV_CUTOFF,
    MagnetosomeHit,
    MagnetosomeSearcher,
    _select_best_family_hit,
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

MAMA_SEQ = (
    "MGKPKRDTGQLAALGQVLARHGKIDEALQALDRALELNPDNPLLLGAAYARAGRYEEALR"
    "LLDQALELDPDNPLLLGAAYARAGRYEEALRLLDQALELDPDNPLLLGAAYARAGRYEEA"
    "LRLLDQALELDPDNPLLLGAAYARAGRYEEALRLLDQALELDPDNPLLLGAAYARAGRYE"
    "EALRLLDQALELDPDNPLLLGAAYARAGRYEEALRLLD"
)


def _hit(
    gid: str,
    profile: str,
    family: str,
    *,
    role: str = "core",
    lineage: str = "Alpha_classical",
    score: float = 200.0,
    hmm_cov: float = 0.85,
    seq_cov: float = 0.85,
    tier: str = "strict",
    idx: int = 0,
    aa_len: int = 300,
    contig: str = "ctg1",
) -> MagnetosomeHit:
    st = idx * 1000 + 1
    return MagnetosomeHit(
        gene_id=gid,
        contig_id=contig,
        profile=profile,
        parent_family=family,
        score=score,
        evalue=1e-40,
        role=role,
        lineage=lineage,
        color="#E63946",
        start=st,
        end=st + 800,
        strand=1,
        gene_index=idx,
        translation="M" * aa_len,
        hmm_cov=hmm_cov,
        seq_cov=seq_cov,
        best_dom_ievalue=1e-35,
        bias=1.0,
        best_dom_score=score,
        tier=tier,
    )


def _gene(idx: int, contig: str = "ctg1", seq: str = "M" * 200, partial: bool = False) -> PredictedGene:
    st = idx * 1000 + 1
    return PredictedGene(
        gene_id=f"{contig}_g{idx}",
        contig_id=contig,
        start=st,
        end=st + 800,
        strand=1,
        gene_index=idx,
        translation=seq,
        partial=partial,
    )


# --------------------------------------------------------------------------
# A1: Decoupled same-family subtype competition
# --------------------------------------------------------------------------
def test_a1_no_low_ga_subtype_hijacking_for_full_or_peer_profiles():
    """Higher-scoring MamE_full / MamE_Nter must not be hijacked by lower-GA MamE_Nter_greigite,
    and higher-scoring MamA_greigite must not be hijacked by lower-GA MamA."""
    # Case 1: Omnitrophota 462-aa full MamE (MamE_full=361.1 hc=0.64 R, MamE_Nter=226.4 R, MamE_Nter_greigite=217.7 S)
    cands_omni = [
        (_hit("g1", "MamE_full", "MamE", score=361.1, hmm_cov=0.64, seq_cov=0.98, tier="context_rescued", aa_len=462), 694),
        (_hit("g1", "MamE_Nter", "MamE", score=226.4, hmm_cov=0.82, seq_cov=0.56, tier="context_rescued", aa_len=462), 298),
        (_hit("g1", "MamE_Nter_greigite", "MamE", lineage="Desulfo_greigite", score=217.7, hmm_cov=0.81, seq_cov=0.55, tier="strict", aa_len=462), 309),
    ]
    winner = _select_best_family_hit(cands_omni)
    assert winner.profile == "MamE_full"
    assert winner.tier == "strict"

    # Case 2: Peer split subtypes (MamE_Nter=226.4 R vs MamE_Nter_greigite=215.0 S)
    cands_peer = [
        (_hit("g2", "MamE_Nter", "MamE", score=226.4, hmm_cov=0.90, seq_cov=0.90, tier="context_rescued", aa_len=300), 298),
        (_hit("g2", "MamE_Nter_greigite", "MamE", lineage="Desulfo_greigite", score=215.0, hmm_cov=0.88, seq_cov=0.90, tier="strict", aa_len=300), 309),
    ]
    w_peer = _select_best_family_hit(cands_peer)
    assert w_peer.profile == "MamE_Nter"
    assert w_peer.tier == "strict"

    # Case 3: Reverse direction (MamA_greigite=165.0 R vs MamA=150.0 S)
    cands_rev = [
        (_hit("g3", "MamA_greigite", "MamA", lineage="Desulfo_greigite", score=165.0, hmm_cov=0.90, seq_cov=0.92, tier="context_rescued", aa_len=225), 228),
        (_hit("g3", "MamA", "MamA", score=150.0, hmm_cov=0.89, seq_cov=0.91, tier="strict", aa_len=225), 217),
    ]
    w_rev = _select_best_family_hit(cands_rev)
    assert w_rev.profile == "MamA_greigite"
    assert w_rev.tier == "strict"

    # Case 4: Exception preserved — short 310-aa split MamE_Nter barely matching MamE_full (hc=0.51 R)
    # while MamE_Nter passes strict -> MamE_Nter still wins!
    cands_split = [
        (_hit("g4", "MamE_full", "MamE", score=295.0, hmm_cov=0.51, seq_cov=0.95, tier="context_rescued", aa_len=310), 694),
        (_hit("g4", "MamE_Nter", "MamE", score=285.0, hmm_cov=0.95, seq_cov=0.94, tier="strict", aa_len=310), 298),
    ]
    w_split = _select_best_family_hit(cands_split)
    assert w_split.profile == "MamE_Nter"
    assert w_split.tier == "strict"


# --------------------------------------------------------------------------
# A2: GA/NC-aware rescue floors
# --------------------------------------------------------------------------
def test_a2_ga_nc_aware_rescue_floors():
    """High-GA families scale rescue_score proportionally (0.45 * GA_seq) to block DmeF while
    retaining divergent true core proteins such as MSR-1 MamM_like (124.2)."""
    s = MagnetosomeSearcher()
    assert s.rescue_score_for("MamB_greigite") == 135.3  # 0.60 * GA_seq (blocks DmeF & weak cross-hits)
    assert s.rescue_score_for("MamM") == 114.5           # blocks 45 bit DmeF, keeps 119-136 MamM_like
    assert s.rescue_score_for("MamB") == 127.6
    assert s.rescue_score_for("MamE_Cter_greigite") == 108.6  # 0.60 * GA_seq
    assert s.rescue_score_for("MamA") == 52.4
    assert s.rescue_dom_score_for("MamA") == 52.4
    assert s.rescue_dom_score_for("MamE_full") == 83.2   # 0.30 * GA_dom for dual-domain *_full
    # Short MamI / MamL stay at 25.0 so deep-branching short cores (e.g. MamL 36-37) stay rescuable
    assert s.rescue_score_for("MamI") == 25.0
    assert s.rescue_score_for("MamL") == 25.0
    # Short low-GA profile keeps its lower GA_seq
    assert s.rescue_score_for("MamI_5_greigite") == 18.0
    # Explicit global -s override still overrides rescue floors cleanly
    s_ov = MagnetosomeSearcher(score_cutoff=30.0)
    assert s_ov.rescue_score_for("MamM") == 30.0
    assert s_ov.rescue_dom_score_for("MamA") == 0.0


# --------------------------------------------------------------------------
# A3: Bidirectional coverage (--min-seq-cov) & short HMM coverage tightening
# --------------------------------------------------------------------------
def test_a3_seq_cov_filters_giant_multidomain_protein_and_cli_option(tmp_path):
    """Giant protein embedding MamK (seq_cov ~0.29 < 0.45) is rejected by default --min-seq-cov
    and recovered when --min-seq-cov 0 is supplied."""
    with pytest.raises(ValueError, match="seq_cov_cutoff"):
        MagnetosomeSearcher(seq_cov_cutoff=-0.1)
    with pytest.raises(ValueError, match="seq_cov_cutoff"):
        MagnetosomeSearcher(seq_cov_cutoff=1.2)

    s = MagnetosomeSearcher()
    assert s.seq_cov_cutoff == DEFAULT_SEQ_COV_CUTOFF == 0.40
    assert s.min_seq_cov_for("MamA") == 0.40
    assert s.min_seq_cov_for("MamE_Nter") == 0.25
    assert s.min_seq_cov_for("MamO_Cter") == 0.25
    assert s.min_seq_cov_for("MamE_Cter_greigite") == 0.40
    assert s.min_seq_cov_for("MamE_Nter_greigite") == 0.40
    assert s.min_seq_cov_for("FeoA_1") == 0.20
    assert s.min_seq_cov_for("FeoA_2") == 0.40
    assert s.hmm_cov_cutoff == 0.50

    giant_mamk = ("A" * 450) + MAMK_SEQ + ("G" * 450)  # len=1248, seq_cov ~ 0.28
    g_norm = PredictedGene("norm_mamK", "c", 1, 3 * len(MAMK_SEQ), 1, 0, MAMK_SEQ)
    g_giant = PredictedGene("giant_mamK", "c", 2000, 2000 + 3 * len(giant_mamk), 1, 1, giant_mamk)

    hits_def = s.search_genes([g_norm, g_giant])
    assert set(hits_def.keys()) == {"norm_mamK"}

    hits_disabled = MagnetosomeSearcher(seq_cov_cutoff=0.0).search_genes([g_norm, g_giant])
    assert set(hits_disabled.keys()) == {"norm_mamK", "giant_mamK"}

    # CLI validation and logging of --min-seq-cov
    faa = tmp_path / "giant.faa"
    faa.write_text(f">norm_mamK\n{MAMK_SEQ}\n>giant_mamK\n{giant_mamk}\n", encoding="utf-8")
    res_bad = RUNNER.invoke(app, ["run", str(faa), "-o", str(tmp_path / "bad"), "--min-seq-cov", "1.5", "--no-plot"])
    assert res_bad.exit_code == 2

    out_ok = tmp_path / "ok"
    res_ok = RUNNER.invoke(app, ["run", str(faa), "-o", str(out_ok), "--no-plot"])
    assert res_ok.exit_code == 0
    rows = (out_ok / "giant_mgc_genes.tsv").read_text(encoding="utf-8").splitlines()[1:]
    assert [r.split("\t")[1] for r in rows] == ["norm_mamK"]
    assert "min_seq_cov: 0.4" in (out_ok / "magcluster.log").read_text(encoding="utf-8")


# --------------------------------------------------------------------------
# A4: FeoAB syntenic bridging & companion operon absorption
# --------------------------------------------------------------------------
def test_a4_feoab_bridging_and_companion_operon_absorption():
    """Inside a GA-anchored MGC, FeoAB bridges MamXYZ--FeoAB--MamF-MamG (AMB-1 layout) and
    absorbs separate FeoAB-MamF-MamG_2_Mms5 operons (MSR-1 layout), without ever allowing
    FeoAB alone or FeoAB+2 families to create a false MGC in non-MTB genomes."""
    engine = ClusterEngine(max_intergenic_genes=5, min_distinct_families=3, flank_genes=2)

    # 1. AMB-1 layout: MamZ(2)-MamX(3)-MamY(4) -- [4 hyp: 5..8] -- FeoA(9)-FeoB(10) -- [1 hyp: 11] -- MamF(12)-MamG(13)
    genes_amb = [_gene(i, "chr") for i in range(20)]
    hits_amb = {
        "chr_g2": _hit("chr_g2", "MamZ", "MamZ", role="accessory", idx=2, contig="chr"),
        "chr_g3": _hit("chr_g3", "MamX", "MamX", role="accessory", idx=3, contig="chr"),
        "chr_g4": _hit("chr_g4", "MamY", "MamY", role="accessory", idx=4, contig="chr"),
        "chr_g9": _hit("chr_g9", "FeoA", "FeoA", role="iron_context", lineage="Iron_context", idx=9, contig="chr"),
        "chr_g10": _hit("chr_g10", "FeoB", "FeoB", role="iron_context", lineage="Iron_context", idx=10, contig="chr"),
        "chr_g12": _hit("chr_g12", "MamF", "MamF", role="accessory", idx=12, contig="chr"),
        "chr_g13": _hit("chr_g13", "MamG_2_Mms5", "MamG", role="accessory", idx=13, contig="chr"),
    }
    cl_amb = engine.cluster_genome("amb1", genes_amb, hits_amb)
    assert len(cl_amb) == 1
    assert len(cl_amb[0].subclusters) == 1
    assert cl_amb[0].clustered_hit_ids == set(hits_amb.keys())
    assert cl_amb[0].distinct_magnetosome_families == {"MamZ", "MamX", "MamY", "MamF", "MamG"}
    assert {h.parent_family for h in cl_amb[0].iron_hits} == {"FeoA", "FeoB"}

    # 2. MSR-1 layout: MamG(2)-MamF(3)-[1 hyp]-FeoB(5)-FeoA(6) ... [8 hyp: 7..14] ... MamY(15)-MamX(16)-MamZ(17)
    genes_msr = [_gene(i, "chr") for i in range(25)]
    hits_msr = {
        "chr_g2": _hit("chr_g2", "MamG_2_Mms5", "MamG", role="accessory", idx=2, contig="chr"),
        "chr_g3": _hit("chr_g3", "MamF", "MamF", role="accessory", idx=3, contig="chr"),
        "chr_g5": _hit("chr_g5", "FeoB", "FeoB", role="iron_context", lineage="Iron_context", idx=5, contig="chr"),
        "chr_g6": _hit("chr_g6", "FeoA", "FeoA", role="iron_context", lineage="Iron_context", idx=6, contig="chr"),
        "chr_g15": _hit("chr_g15", "MamY", "MamY", role="accessory", idx=15, contig="chr"),
        "chr_g16": _hit("chr_g16", "MamX", "MamX", role="accessory", idx=16, contig="chr"),
        "chr_g17": _hit("chr_g17", "MamZ", "MamZ", role="accessory", idx=17, contig="chr"),
    }
    cl_msr = engine.cluster_genome("msr1", genes_msr, hits_msr)
    assert len(cl_msr) == 1
    assert len(cl_msr[0].subclusters) == 2
    assert cl_msr[0].clustered_hit_ids == set(hits_msr.keys())
    assert cl_msr[0].distinct_magnetosome_families == {"MamG", "MamF", "MamY", "MamX", "MamZ"}

    # 3. Safety gate: FeoAB + 2 non-Feo families WITHOUT a primary >=3 non-Feo anchor MUST NOT form an MGC!
    only_companion = {k: hits_msr[k] for k in ("chr_g2", "chr_g3", "chr_g5", "chr_g6")}
    assert engine.cluster_genome("non_mtb", genes_msr, only_companion) == []

    # 4. Contig_Edge stays based on non-Feo magnetosome genes (FeoA at index 0 does not trigger Contig_Edge)
    genes_edge = [_gene(i, "ctg") for i in range(12)]
    hits_edge = {
        "ctg_g0": _hit("ctg_g0", "FeoA", "FeoA", role="iron_context", lineage="Iron_context", idx=0, contig="ctg"),
        "ctg_g2": _hit("ctg_g2", "MamA", "MamA", idx=2, contig="ctg"),
        "ctg_g3": _hit("ctg_g3", "MamB", "MamB", idx=3, contig="ctg"),
        "ctg_g4": _hit("ctg_g4", "MamE_full", "MamE", idx=4, contig="ctg"),
    }
    cl_edge = engine.cluster_genome("edge_test", genes_edge, hits_edge)[0]
    assert cl_edge.subclusters[0].on_edge is False
    assert "Contig_Edge" not in ClusterScorer.score_cluster(cl_edge).flags


# --------------------------------------------------------------------------
# A5: Linear contig-edge truncated gene exemption
# --------------------------------------------------------------------------
def test_a5_contig_edge_truncated_gene_exemption():
    """Truncated MamK fragment (120 aa, hmm_cov ~0.35, seq_cov ~0.95) is recovered at a contig
    edge (or partial=True) while rejected in the contig interior."""
    frag = MAMK_SEQ[:120]
    filler = "ACDEFGHIKLMNPQRSTVWY" * 10
    s = MagnetosomeSearcher()

    # Interior position (index 1 of 3 genes, partial=False) -> rejected by hmm_cov < 0.50
    genes_interior = [
        PredictedGene("g0", "ctg1", 1, 600, 1, 0, filler),
        PredictedGene("g1_frag", "ctg1", 700, 1060, 1, 1, frag, partial=False),
        PredictedGene("g2", "ctg1", 1200, 1800, 1, 2, filler),
    ]
    st_int, res_int = s.search_genes_tiered(genes_interior)
    assert "g1_frag" not in st_int and "g1_frag" not in res_int

    # Edge position (index 0 of 3 genes) -> exempted into rescue/strict pool!
    genes_edge = [
        PredictedGene("g0_frag", "ctg1", 1, 360, 1, 0, frag, partial=False),
        PredictedGene("g1", "ctg1", 700, 1300, 1, 1, filler),
        PredictedGene("g2", "ctg1", 1400, 2000, 1, 2, filler),
    ]
    st_edge, res_edge = s.search_genes_tiered(genes_edge)
    found = {**res_edge, **st_edge}
    assert "g0_frag" in found
    assert found["g0_frag"].parent_family == "MamK"
    assert 0.25 <= found["g0_frag"].hmm_cov < 0.50
    assert found["g0_frag"].seq_cov >= 0.70


# --------------------------------------------------------------------------
# A6: Coverage-failing partial chimeric hits must never shadow valid hits
# --------------------------------------------------------------------------
def test_a6_coverage_failing_chimera_never_shadows_valid_hit():
    """A full-length Mms6 whose conserved C-terminus scores slightly higher against
    the longer MamD HMM at hmm_cov < 0.50 must still be annotated as strict Mms6."""
    mms6_it1 = (
        "MPLPPPPASPQPTAAKGGQNAAAAQKPLPNELEGAAAKKALAAMTCPVATKGGAVKAGAK"
        "GATAPCPNADPAMMKALQNGEWEAPEGAPKAKAAAKGKAAVAAPGAPKAAGAKANAAAQP"
        "VAMTQPAIDPAPAAKATVNGAKASAAAGTIWTGSGTSLGLGLGLGAWGPVLLLGAAAALG"
        "AGAYYYLKRNKADNALEEAVS"
    )
    filler = "ACDEFGHIKLMNPQRSTVWY" * 10
    genes = [
        PredictedGene("g0", "ctg1", 1, 600, 1, 0, filler),
        PredictedGene("g1_mms6", "ctg1", 700, 1303, 1, 1, mms6_it1),
        PredictedGene("g2", "ctg1", 1400, 2000, 1, 2, filler),
    ]
    s = MagnetosomeSearcher()
    st, _ = s.search_genes_tiered(genes)
    assert "g1_mms6" in st
    assert st["g1_mms6"].profile == "Mms6"
    assert st["g1_mms6"].parent_family == "Mms6"
    assert st["g1_mms6"].hmm_cov >= 0.50 and st["g1_mms6"].seq_cov >= 0.40


# --------------------------------------------------------------------------
# A7: Rejected low-score paralogs must never leak into weaker low-GA profiles
# --------------------------------------------------------------------------
def test_a7_rejected_low_score_paralog_never_leaks_to_weaker_family():
    """A 60-bit non-magnetosome CDF rejected by MamM/MamB's elevated rescue floor
    must NOT fall through to a weaker 31-bit Mae6 hit."""
    low_cdf = (
        "MMSACGEPQIPGVGCTRSAACSKRIKLWAVLMSLALALVKGLVGIFGWSEALVADGLYSL"
        "FQSFVFGRALVNNEEASGEDPSLGFVALVAGFIFLIGIIDVLGNAVWRLVMAAHGFSVVP"
        "NPFAIMAAGLSIAGNWLLYEYATCVSQQPNVKNMKELRRGFQTSMGISAVAMISVVLSRL"
        "LWAGVDELAVTWSPTRTDAESPMGMETST"
    )
    filler = "ACDEFGHIKLMNPQRSTVWY" * 10
    genes = [
        PredictedGene("g0", "ctg1", 1, 600, 1, 0, filler),
        PredictedGene("g1_cdf", "ctg1", 700, 1327, 1, 1, low_cdf),
        PredictedGene("g2", "ctg1", 1400, 2000, 1, 2, filler),
    ]
    s = MagnetosomeSearcher()
    st, res = s.search_genes_tiered(genes)
    assert "g1_cdf" not in st
    assert "g1_cdf" not in res


# --------------------------------------------------------------------------
# v1.3.1: Greigite subtype hygiene & giant HMM short-isoform recovery
# --------------------------------------------------------------------------
def test_v131_cross_lineage_promotion_and_isolated_rescued_greigite_guards():
    """Low-GA non-greigite strict MamE_Cter must not promote weak MamE_Cter_greigite to strict,
    and isolated sub-GA Desulfo_greigite rescue hits must be suppressed in pure Magnetite MGCs."""
    # 1. Cross-lineage promotion guard in _select_best_family_hit
    cands = [
        (_hit("g1", "MamE_Cter", "MamE", score=86.0, hmm_cov=0.55, seq_cov=0.95, tier="strict", aa_len=174), 572),
        (_hit("g1", "MamE_Cter_greigite", "MamE", lineage="Desulfo_greigite", score=91.2, hmm_cov=0.55, seq_cov=0.97, tier="context_rescued", aa_len=174), 335),
    ]
    winner = _select_best_family_hit(cands, ga_lookup={"MamE_Cter": 25.0, "MamE_Cter_greigite": 181.0})
    assert winner.profile == "MamE_Cter"
    assert winner.tier == "strict"

    # 2. Isolated context_rescued Desulfo_greigite hit suppressed inside Magnetite MGC
    engine = ClusterEngine(max_intergenic_genes=5, min_distinct_families=3, flank_genes=2)
    genes = [_gene(i, "ctg") for i in range(12)]
    strict_h = {
        "ctg_g2": _hit("ctg_g2", "MamA", "MamA", idx=2, contig="ctg"),
        "ctg_g3": _hit("ctg_g3", "MamB", "MamB", idx=3, contig="ctg"),
        "ctg_g4": _hit("ctg_g4", "MamK", "MamK", idx=4, contig="ctg"),
    }
    rescue_h = {
        "ctg_g5": _hit(
            "ctg_g5", "MamE_Cter_greigite", "MamE", lineage="Desulfo_greigite",
            score=111.5, tier="context_rescued", idx=5, contig="ctg",
        ),
    }
    cl = engine.cluster_genome("mag_clean", genes, strict_h, rescue_hits=rescue_h)
    assert len(cl) == 1
    assert "ctg_g5" not in cl[0].clustered_hit_ids
    assert cl[0].distinct_magnetosome_families == {"MamA", "MamB", "MamK"}

    # 3. Inside a real Greigite MGC (has strict greigite hit), rescued greigite hit IS preserved!
    strict_g = {
        "ctg_g2": _hit("ctg_g2", "MamA_greigite", "MamA", lineage="Desulfo_greigite", idx=2, contig="ctg"),
        "ctg_g3": _hit("ctg_g3", "MamB_greigite", "MamB", lineage="Desulfo_greigite", idx=3, contig="ctg"),
        "ctg_g4": _hit("ctg_g4", "MamQ_greigite", "MamQ", lineage="Desulfo_greigite", idx=4, contig="ctg"),
    }
    cl_g = engine.cluster_genome("greig_clean", genes, strict_g, rescue_hits=rescue_h)
    assert len(cl_g) == 1
    assert "ctg_g5" in cl_g[0].clustered_hit_ids
