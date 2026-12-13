"""High-performance profile-HMM homology search using PyHMMER."""

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import pyhmmer
from ..data import get_hmm_path, load_rules
from .predict import PredictedGene

#: Bit-score cutoff used for a profile that has no ``ga_seq`` / ``trusted_cutoff`` in rules.yaml.
DEFAULT_SCORE_CUTOFF = 25.0
#: Absolute floor bit-score used for synteny-rescued hits inside a GA-anchored MGC.
DEFAULT_RESCUE_SCORE_CUTOFF = 25.0
#: Fraction of per-profile GA_seq / GA_dom required for synteny-rescued hits (prevents low-score
#: housekeeping paralogs such as DmeF from entering confirmed MGCs while retaining divergent cores).
DEFAULT_RESCUE_GA_FRACTION = 0.45
#: Stricter rescue fraction for high-GA Desulfo_greigite profiles (GA_seq >= 100) to prevent
#: weak magnetite MamE/MamB homologs from being misannotated as *_greigite via synteny rescue.
DEFAULT_GREIGITE_RESCUE_GA_FRACTION = 0.60
#: Relaxed single-domain rescue fraction for multi-domain *_full profiles (GA_seq - GA_dom >= 50)
#: whose score splits across two domains (e.g. divergent full-length MamE).
FULL_MULTIDOMAIN_RESCUE_DOM_FRACTION = 0.30
#: Default minimum fraction of the HMM profile covered by the alignment (0-1).
DEFAULT_HMM_COV_CUTOFF = 0.5
#: Default minimum fraction of the target protein sequence covered by the alignment (0-1).
DEFAULT_SEQ_COV_CUTOFF = 0.40
#: Relaxed sequence-coverage cap for non-greigite split-domain sub-profiles (*_Nter, *_Cter) matching longer full-length proteins.
DOMAIN_SUBPROFILE_SEQ_COV_CAP = 0.25
#: Relaxed sequence-coverage cap for short iron_context FeoA_1 (~80 aa) matching longer multi-domain FeoA variants.
FEOA_SEQ_COV_CAP = 0.20
#: Contig-edge truncation exemption thresholds (recover partial genes truncated at linear contig ends).
EDGE_MIN_HMM_COV = 0.25
EDGE_MIN_SEQ_COV = 0.70
EDGE_MAX_DOM_IEVALUE = 1e-6
EDGE_MIN_SCORE = 35.0
#: High-score full-sequence-coverage exemption for giant fusion HMMs (M >= 600, e.g. 1200 aa MamT_greigite)
#: so bona fide shorter isoforms (~650 aa, score >= 300, seq_cov >= 0.90) are not misrouted to sub-profiles.
GIANT_HMM_MIN_LEN = 600
GIANT_HMM_MIN_COV = 0.35
GIANT_HMM_MIN_SEQ_COV = 0.90
GIANT_HMM_MIN_SCORE = 300.0
GIANT_HMM_MAX_DOM_IEVALUE = 1e-10
#: Minimum fraction of a greigite profile's GA_seq required before a non-greigite strict hit in the
#: same parent_family can promote it to strict (blocks low-GA MamE_Cter from promoting weak MamE_Cter_greigite).
CROSS_LINEAGE_GREIGITE_PROMOTE_FRAC = 0.75
#: Default fixed equivalent bacterial proteome search space (Z / domZ) for slice-invariant E-values.
#: Set to 0 to revert to HMMER's dynamic target-sequence count.
DEFAULT_SEARCH_SPACE_Z = 4000
#: Default per-domain independent E-value cutoff (MacSyFinder v2 standard) preventing weak repeat summation.
DEFAULT_DOM_IEVALUE_CUTOFF = 1e-3
#: Default maximum composition-bias fraction ``bias / (score + bias)`` for profiles with M >= 120.
DEFAULT_MAX_BIAS_RATIO = 0.50
#: Relaxed composition-bias ceiling for short hydrophobic/transmembrane profiles (M < 120).
SHORT_HMM_LEN_THRESHOLD = 120
SHORT_HMM_MAX_BIAS_RATIO = 0.70
#: Chimeric fusion profiles whose incomplete matches (hc < 0.60, len < 0.60*M) yield to strict *_Nter/*_Cter sub-profiles.
FUSION_PROFILES = {"MamEO"}


def _is_domain_subprofile(profile_name: str) -> bool:
    """True when *profile_name* models a non-greigite split N- or C-terminal domain
    that has a corresponding full-length profile (MamE/MamO/Man5 *_Nter/*_Cter).

    Standalone greigite split profiles (MamE_Nter_greigite, MamE_Cter_greigite) have
    no full-length counterpart and therefore retain the standard ``seq_cov`` threshold.
    """
    low = profile_name.lower()
    return ("_nter" in low or "_cter" in low) and "greigite" not in low


def _is_full_or_fusion_profile(profile_name: str) -> bool:
    """True when *profile_name* is a full-length or chimeric fusion profile (e.g. MamE_full, MamEO)."""
    return profile_name.endswith("_full") or profile_name in FUSION_PROFILES


def _select_best_family_hit(
    candidates: List[Tuple["MagnetosomeHit", int]],
    ga_lookup: Optional[Dict[str, float]] = None,
) -> "MagnetosomeHit":
    """Select the winning hit among coverage-passing profiles of the same ``parent_family``.

    Decouples family-level strict GA qualification from mineral/subtype assignment:
    if any candidate in the family passes ``strict``, the family hit is confirmed
    ``strict`` and the highest-scoring subtype wins (preventing a lower-GA subtype such
    as ``MamE_Nter_greigite`` from hijacking higher-scoring ``MamE_full`` / ``MamE_Nter``,
    or low-GA ``MamA`` from hijacking higher-scoring ``MamA_greigite``).

    Two safety guardrails apply:
    1. Split-domain architecture specificity: when the highest-scoring candidate is an
       incomplete sub-GA ``*_full`` / fusion match (``hmm_cov < 0.60`` and
       ``len(protein) < 0.60 * hmm.M``) while a domain sub-profile passes ``strict``,
       the highest-scoring domain sub-profile wins as ``strict``.
    2. Cross-lineage promotion guard: a non-greigite ``strict`` hit (e.g. low-GA ``MamE_Cter``)
       cannot promote a far-below-GA ``Desulfo_greigite`` hit (``score < 0.75 * GA_seq``)
       to ``strict``; the highest-scoring non-greigite candidate wins instead.
    """
    strict_cands = [(h, m) for h, m in candidates if h.tier == "strict"]
    top_hit, top_m = max(candidates, key=lambda hm: hm[0].score)

    if strict_cands and top_hit.tier != "strict":
        if (
            _is_full_or_fusion_profile(top_hit.profile)
            and top_m > 0
            and top_hit.hmm_cov < 0.60
            and len(top_hit.translation) < 0.60 * top_m
        ):
            strict_dom_sub = [(h, m) for h, m in strict_cands if "_nter" in h.profile.lower() or "_cter" in h.profile.lower()]
            if strict_dom_sub:
                all_dom_sub = [(h, m) for h, m in candidates if "_nter" in h.profile.lower() or "_cter" in h.profile.lower()]
                best_dom_hit, _ = max(all_dom_sub, key=lambda hm: hm[0].score)
                best_dom_hit.tier = "strict"
                return best_dom_hit
        if (
            top_hit.lineage == "Desulfo_greigite"
            and all(h.lineage != "Desulfo_greigite" for h, _ in strict_cands)
            and ga_lookup is not None
            and top_hit.profile in ga_lookup
            and top_hit.score < CROSS_LINEAGE_GREIGITE_PROMOTE_FRAC * ga_lookup[top_hit.profile]
        ):
            non_g = [(h, m) for h, m in candidates if h.lineage != "Desulfo_greigite"]
            if non_g:
                best_non_g, _ = max(non_g, key=lambda hm: hm[0].score)
                best_non_g.tier = "strict"
                return best_non_g
        top_hit.tier = "strict"
        return top_hit

    return top_hit


def _merged_span_length(intervals: List[Tuple[int, int]]) -> int:
    """Return total covered length of 1-based closed intervals after merging overlaps."""
    valid = sorted((min(a, b), max(a, b)) for a, b in intervals if a > 0 and b > 0)
    if not valid:
        return 0
    cur_s, cur_e = valid[0]
    total = 0
    for s, e in valid[1:]:
        if s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    total += cur_e - cur_s + 1
    return total


def _compute_hit_coverages(
    hit,
    hmm_len: int,
    seq_len: int,
    dom_ievalue_cutoff: float = DEFAULT_DOM_IEVALUE_CUTOFF,
) -> Tuple[float, float, float, int]:
    """Compute ``(hmm_cov, seq_cov, best_dom_ievalue, n_passing_domains)`` for *hit*.

    Only domains with an alignment and ``domain.i_evalue <= dom_ievalue_cutoff`` are
    included in the coverage calculation; weak sub-threshold domains are never used as
    a fallback.
    """
    passing_domains = [
        d
        for d in hit.domains
        if d.alignment is not None and float(d.i_evalue) <= dom_ievalue_cutoff
    ]
    if not passing_domains:
        return 0.0, 0.0, 1.0, 0

    hmm_intervals: List[Tuple[int, int]] = []
    seq_intervals: List[Tuple[int, int]] = []
    eff_hmm_len = hmm_len
    eff_seq_len = seq_len
    best_dom_ievalue = min(float(d.i_evalue) for d in passing_domains)

    for d in passing_domains:
        aln = d.alignment
        hmm_intervals.append((int(aln.hmm_from), int(aln.hmm_to)))
        seq_intervals.append((int(aln.target_from), int(aln.target_to)))
        if not eff_hmm_len and getattr(aln, "hmm_length", 0):
            eff_hmm_len = int(aln.hmm_length)
        if not eff_seq_len and getattr(aln, "target_length", 0):
            eff_seq_len = int(aln.target_length)

    hmm_cov = min(1.0, _merged_span_length(hmm_intervals) / eff_hmm_len) if eff_hmm_len > 0 else 0.0
    seq_cov = min(1.0, _merged_span_length(seq_intervals) / eff_seq_len) if eff_seq_len > 0 else 0.0
    return hmm_cov, seq_cov, best_dom_ievalue, len(passing_domains)


def _best_passing_dom_score(
    hit,
    dom_ievalue_cutoff: float = DEFAULT_DOM_IEVALUE_CUTOFF,
) -> float:
    """Return the highest single-domain bit score among domains passing *dom_ievalue_cutoff*."""
    return max(
        (
            float(d.score)
            for d in hit.domains
            if d.alignment is not None and float(d.i_evalue) <= dom_ievalue_cutoff
        ),
        default=0.0,
    )


def _passes_bias_guard(
    score: float,
    bias: float,
    hmm_len: int,
    max_bias_ratio: float,
) -> bool:
    """Return True when composition bias does not dominate the reported HMM score.

    HMMER's reported ``score`` already subtracts ``bias``, so the composition-bias
    fraction of the raw forward score is ``bias / (score + bias)``.
    Setting ``max_bias_ratio >= 1.0`` disables the guard.
    """
    if max_bias_ratio >= 1.0 or bias <= 0.0:
        return True
    denom = score + bias
    if denom <= 0.0:
        return False
    bias_ratio = bias / denom
    eff_limit = (
        max(max_bias_ratio, SHORT_HMM_MAX_BIAS_RATIO)
        if 0 < hmm_len < SHORT_HMM_LEN_THRESHOLD
        else max_bias_ratio
    )
    return bias_ratio < eff_limit


@dataclass
class MagnetosomeHit:
    """Represents a significant HMM match for a gene."""
    gene_id: str
    contig_id: str
    profile: str
    parent_family: str
    score: float
    evalue: float
    role: str               # 'core', 'accessory', 'iron_context'
    lineage: str            # 'Alpha_classical', 'Desulfo_Mad', etc.
    color: str
    start: int
    end: int
    strand: int
    gene_index: int
    translation: str
    hmm_cov: float = 1.0
    seq_cov: float = 1.0
    best_dom_ievalue: float = 0.0
    bias: float = 0.0
    best_dom_score: float = 0.0
    tier: str = "strict"    # 'strict' (passes GA_seq/GA_dom or -s) or 'context_rescued' (MGC synteny rescue)


class MagnetosomeSearcher:
    """Orchestrates PyHMMER searches against the Magnetosome HMM library."""

    def __init__(
        self,
        hmm_path: Optional[Path] = None,
        rules_path: Optional[Path] = None,
        evalue_cutoff: float = 1e-5,
        score_cutoff: Optional[float] = None,
        hmm_cov_cutoff: float = DEFAULT_HMM_COV_CUTOFF,
        seq_cov_cutoff: float = DEFAULT_SEQ_COV_CUTOFF,
        search_space_z: int = DEFAULT_SEARCH_SPACE_Z,
        dom_ievalue_cutoff: float = DEFAULT_DOM_IEVALUE_CUTOFF,
        max_bias_ratio: float = DEFAULT_MAX_BIAS_RATIO,
        cpus: int = 0
    ):
        """
        Args:
            evalue_cutoff: maximum full-sequence E-value of a reported hit.
            score_cutoff: global minimum bit score.  ``None`` (default) uses each
                profile's ``trusted_cutoff`` from rules.yaml; an explicit value
                replaces the per-profile cutoffs for every profile.
            hmm_cov_cutoff: minimum fraction (0-1) of the HMM model covered by passing domain(s).
            seq_cov_cutoff: minimum fraction (0-1) of the target protein sequence covered by
                passing domain(s) (default 0.40; split-domain ``*_Nter``/``*_Cter`` profiles relax
                to at most 0.25 and ``FeoA`` to at most 0.20; set to ``0.0`` to disable).
            search_space_z: fixed equivalent proteome size passed as ``Z`` and ``domZ``
                to PyHMMER (default 4000). Set to ``0`` to use the dynamic input gene count.
            dom_ievalue_cutoff: maximum independent domain E-value (``domain.i_evalue``)
                for a domain to be accepted and counted toward coverage (default 1e-3).
            max_bias_ratio: maximum allowed ``bias / (score + bias)`` fraction for
                profiles with ``M >= 120`` (short profiles ``M < 120`` relax to at least
                ``0.70``; set to ``1.0`` to disable).
            cpus: worker threads for PyHMMER (0 = all available cores).
        """
        if not (0.0 <= hmm_cov_cutoff <= 1.0):
            raise ValueError("hmm_cov_cutoff must be between 0.0 and 1.0")
        if not (0.0 <= seq_cov_cutoff <= 1.0):
            raise ValueError("seq_cov_cutoff must be between 0.0 and 1.0")
        if search_space_z < 0:
            raise ValueError("search_space_z must be >= 0")
        if dom_ievalue_cutoff < 0.0:
            raise ValueError("dom_ievalue_cutoff must be >= 0.0")
        if not (0.0 < max_bias_ratio <= 1.0):
            raise ValueError("max_bias_ratio must be in (0.0, 1.0]")

        self.hmm_path = hmm_path or get_hmm_path()
        self.rules = load_rules(rules_path)
        self.evalue_cutoff = evalue_cutoff
        self.score_cutoff = score_cutoff
        self.hmm_cov_cutoff = float(hmm_cov_cutoff)
        self.seq_cov_cutoff = float(seq_cov_cutoff)
        self.search_space_z = int(search_space_z)
        self.dom_ievalue_cutoff = float(dom_ievalue_cutoff)
        self.max_bias_ratio = float(max_bias_ratio)
        self.cpus = cpus

        # Load HMMs into memory and cache native GA cutoffs & lengths from HMM headers
        self.alphabet = pyhmmer.easel.Alphabet.amino()
        self.hmms = []
        self._hmm_ga: Dict[str, Tuple[float, float]] = {}
        self._hmm_m: Dict[str, int] = {}
        with pyhmmer.plan7.HMMFile(str(self.hmm_path)) as hmm_file:
            self.hmms = list(hmm_file)
        for hmm in self.hmms:
            pname = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            self._hmm_m[pname] = int(getattr(hmm, "M", 0))
            cutoffs = getattr(hmm, "cutoffs", None)
            ga = getattr(cutoffs, "gathering", None)
            if ga is not None:
                self._hmm_ga[pname] = (float(ga[0]), float(ga[1]))

        # Profile metadata lookup from rules
        self.profile_meta = self.rules.get("profiles", {})

    def min_score_for(self, profile_name: str) -> float:
        """Effective full-sequence bit-score cutoff (GA_seq) for *profile_name*.

        An explicit ``score_cutoff`` (``-s/--score``) always wins; otherwise the
        profile's ``ga_seq`` / ``trusted_cutoff`` from rules.yaml (or native HMM GA) is used.
        """
        if self.score_cutoff is not None:
            return float(self.score_cutoff)
        meta = self.profile_meta.get(profile_name, {})
        if "ga_seq" in meta:
            return float(meta["ga_seq"])
        if "trusted_cutoff" in meta:
            return float(meta["trusted_cutoff"])
        if profile_name in self._hmm_ga:
            return self._hmm_ga[profile_name][0]
        return DEFAULT_SCORE_CUTOFF

    def min_dom_score_for(self, profile_name: str) -> float:
        """Effective single-domain bit-score cutoff (GA_dom) for *profile_name*.

        Disabled (0.0) when an explicit global ``-s/--score`` override is supplied;
        otherwise reads ``ga_dom`` from rules.yaml (or native HMM GA).
        """
        if self.score_cutoff is not None:
            return 0.0
        meta = self.profile_meta.get(profile_name, {})
        if "ga_dom" in meta:
            return float(meta["ga_dom"])
        if profile_name in self._hmm_ga:
            return self._hmm_ga[profile_name][1]
        return 0.0

    def rescue_score_for(self, profile_name: str) -> float:
        """Minimum sequence bit-score eligible for synteny rescue inside a GA-anchored MGC.

        Scales proportionally with each profile's calibrated ``GA_seq`` (``0.45 * GA_seq``,
        or ``0.60 * GA_seq`` for high-GA ``Desulfo_greigite`` profiles, floored at 25.0 and
        capped at ``GA_seq``) so low-scoring housekeeping paralogs (e.g. DmeF) and weak
        magnetite cross-hits to ``*_greigite`` models are never pulled into MGCs while
        deep-branching core proteins (e.g. Planctomycetota MamL/MamM) remain recoverable.
        """
        if self.score_cutoff is not None:
            return float(self.score_cutoff)
        ga_seq = self.min_score_for(profile_name)
        lineage = self.profile_meta.get(profile_name, {}).get("lineage", "")
        frac = (
            DEFAULT_GREIGITE_RESCUE_GA_FRACTION
            if lineage == "Desulfo_greigite" and ga_seq >= 100.0
            else DEFAULT_RESCUE_GA_FRACTION
        )
        base = max(DEFAULT_RESCUE_SCORE_CUTOFF, frac * ga_seq)
        return round(min(ga_seq, base), 1)

    def rescue_dom_score_for(self, profile_name: str) -> float:
        """Minimum single-domain bit-score eligible for synteny rescue inside a GA-anchored MGC."""
        if self.score_cutoff is not None:
            return 0.0
        ga_dom = self.min_dom_score_for(profile_name)
        if ga_dom <= DEFAULT_RESCUE_SCORE_CUTOFF:
            return 0.0
        ga_seq = self.min_score_for(profile_name)
        frac = (
            FULL_MULTIDOMAIN_RESCUE_DOM_FRACTION
            if _is_full_or_fusion_profile(profile_name) and (ga_seq - ga_dom) >= 50.0
            else DEFAULT_RESCUE_GA_FRACTION
        )
        return round(min(ga_dom, frac * ga_dom), 1)

    def min_seq_cov_for(self, profile_name: str) -> float:
        """Effective minimum target sequence coverage for *profile_name*."""
        if self.seq_cov_cutoff <= 0.0:
            return 0.0
        if _is_domain_subprofile(profile_name):
            return min(self.seq_cov_cutoff, DOMAIN_SUBPROFILE_SEQ_COV_CAP)
        if profile_name in ("FeoA", "FeoA_1"):
            return min(self.seq_cov_cutoff, FEOA_SEQ_COV_CAP)
        return self.seq_cov_cutoff

    def search_genes(self, genes: List[PredictedGene]) -> Dict[str, MagnetosomeHit]:
        """Search genes against magnetosome HMMs, returning strict GA-passing best hit per gene."""
        strict_hits, _ = self.search_genes_tiered(genes)
        return strict_hits

    def search_genes_tiered(
        self,
        genes: List[PredictedGene],
    ) -> Tuple[Dict[str, MagnetosomeHit], Dict[str, MagnetosomeHit]]:
        """Run a single PyHMMER pass and partition winning hits into ``(strict_hits, rescue_hits)``.

        - ``strict_hits`` pass per-profile ``(GA_seq, GA_dom)`` (or explicit ``-s/--score``)
          plus all Step 2 statistical guards (``Z/domZ``, ``dom_ievalue``, ``bias``, ``hmm_cov``).
        - ``rescue_hits`` pass all Step 2 statistical guards and ``score >= rescue_score_for(profile)``
          but fall below ``(GA_seq, GA_dom)``; they are eligible ONLY for syntenic rescue inside
          an MGC independently anchored by strict hits.
        """
        if not genes or not self.hmms:
            return {}, {}

        # Convert genes to digitized easel sequences and detect contig-edge / partial genes
        # eligible for truncated-gene HMM coverage exemption.
        easel_seqs = []
        gene_lookup = {}
        edge_gene_ids = set()
        contig_coord_genes: Dict[str, List[PredictedGene]] = {}
        for g in genes:
            gene_lookup[g.gene_id] = g
            if getattr(g, "partial", False):
                edge_gene_ids.add(g.gene_id)
            if g.start > 0 and g.end > 0:
                contig_coord_genes.setdefault(g.contig_id, []).append(g)
            text_seq = pyhmmer.easel.TextSequence(
                name=g.gene_id.encode(),
                sequence=g.translation
            )
            easel_seqs.append(text_seq.digitize(self.alphabet))

        for ctg_genes in contig_coord_genes.values():
            if len(ctg_genes) >= 2:
                ordered = sorted(ctg_genes, key=lambda x: (x.start, x.end))
                edge_gene_ids.add(ordered[0].gene_id)
                edge_gene_ids.add(ordered[-1].gene_id)

        # Run hmmsearch with fixed Z/domZ (when search_space_z > 0) for slice-invariant E-values
        search_kwargs = {
            "cpus": self.cpus,
            "E": self.evalue_cutoff,
        }
        if self.search_space_z > 0:
            search_kwargs["Z"] = self.search_space_z
            search_kwargs["domZ"] = self.search_space_z

        search_results = list(
            pyhmmer.hmmer.hmmsearch(
                self.hmms,
                easel_seqs,
                **search_kwargs,
            )
        )

        # Process hits: filter by E-value, rescue floors, bias, single-domain i-Evalue, and
        # bidirectional coverage (with contig-edge truncation exemption). Only coverage-passing
        # hits compete for the gene's winning parent_family (preventing a partial low-coverage
        # hit to a giant chimeric profile such as MamT_greigite or MamD from shadowing a valid
        # full-length MamP/Mms6 hit), while same-family subtype selection decouples family
        # strictness from subtype bit-score.
        best_family_by_gene: Dict[str, Tuple[float, str]] = {}
        passing_by_gene_fam: Dict[Tuple[str, str], List[Tuple[MagnetosomeHit, int]]] = {}

        for hmm, top_hits in zip(self.hmms, search_results):
            prof_name = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            meta = self.profile_meta.get(prof_name, {})
            parent_fam = meta.get("parent_family", prof_name)
            role = meta.get("role", "accessory")
            lineage = meta.get("lineage", "Other")
            color = meta.get("color", "#A8DADC")
            rescue_floor = self.rescue_score_for(prof_name)
            rescue_dom_floor = self.rescue_dom_score_for(prof_name)
            compete_floor = (
                float(self.score_cutoff)
                if self.score_cutoff is not None
                else min(DEFAULT_RESCUE_SCORE_CUTOFF, rescue_floor)
            )
            hmm_len = int(getattr(hmm, "M", 0))
            eff_seq_cov = self.min_seq_cov_for(prof_name)
            ga_seq_p = self.min_score_for(prof_name)
            ga_dom_p = self.min_dom_score_for(prof_name)

            for hit in top_hits:
                g_id = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
                score = float(hit.score)
                evalue = float(hit.evalue)
                bias = float(getattr(hit, "bias", 0.0))

                if evalue > self.evalue_cutoff or score < compete_floor:
                    continue

                if not _passes_bias_guard(score, bias, hmm_len, self.max_bias_ratio):
                    continue

                g_info = gene_lookup[g_id]
                hmm_cov, seq_cov, best_dom_ie, n_pass_doms = _compute_hit_coverages(
                    hit, hmm_len, len(g_info.translation), self.dom_ievalue_cutoff
                )
                if n_pass_doms == 0:
                    continue

                passes_cov = (hmm_cov >= self.hmm_cov_cutoff) and (seq_cov >= eff_seq_cov)
                if not passes_cov and hmm_len >= GIANT_HMM_MIN_LEN and self.hmm_cov_cutoff > 0.0:
                    if (
                        hmm_cov >= GIANT_HMM_MIN_COV
                        and seq_cov >= GIANT_HMM_MIN_SEQ_COV
                        and best_dom_ie <= GIANT_HMM_MAX_DOM_IEVALUE
                        and score >= max(GIANT_HMM_MIN_SCORE, rescue_floor)
                    ):
                        passes_cov = True
                if not passes_cov and g_id in edge_gene_ids and self.hmm_cov_cutoff > 0.0:
                    if (
                        hmm_cov >= EDGE_MIN_HMM_COV
                        and seq_cov >= EDGE_MIN_SEQ_COV
                        and best_dom_ie <= EDGE_MAX_DOM_IEVALUE
                        and score >= max(EDGE_MIN_SCORE, rescue_floor)
                    ):
                        passes_cov = True
                if not passes_cov:
                    continue

                # Lock winning parent_family across all coverage-passing hits BEFORE applying
                # per-family elevated rescue_floor / rescue_dom_floor so a rejected low-score
                # paralog (e.g. 60-75 bit CDF vs MamB/MamM) cannot leak through to a weaker
                # low-GA profile (e.g. 26-31 bit Mae6).
                if g_id not in best_family_by_gene or score > best_family_by_gene[g_id][0]:
                    best_family_by_gene[g_id] = (score, parent_fam)

                best_dom_sc = _best_passing_dom_score(hit, self.dom_ievalue_cutoff)
                if score < rescue_floor or best_dom_sc < rescue_dom_floor:
                    continue

                is_strict_cand = score >= ga_seq_p and best_dom_sc >= ga_dom_p
                cand_tier = "strict" if is_strict_cand else "context_rescued"

                passing_by_gene_fam.setdefault((g_id, parent_fam), []).append((
                    MagnetosomeHit(
                        gene_id=g_id,
                        contig_id=g_info.contig_id,
                        profile=prof_name,
                        parent_family=parent_fam,
                        score=score,
                        evalue=evalue,
                        role=role,
                        lineage=lineage,
                        color=color,
                        start=g_info.start,
                        end=g_info.end,
                        strand=g_info.strand,
                        gene_index=g_info.gene_index,
                        translation=g_info.translation,
                        hmm_cov=hmm_cov,
                        seq_cov=seq_cov,
                        best_dom_ievalue=best_dom_ie,
                        bias=bias,
                        best_dom_score=best_dom_sc,
                        tier=cand_tier,
                    ),
                    hmm_len,
                ))

        ga_lookup = {
            (h.name.decode() if isinstance(h.name, bytes) else str(h.name)): self.min_score_for(
                h.name.decode() if isinstance(h.name, bytes) else str(h.name)
            )
            for h in self.hmms
        }
        strict_hits: Dict[str, MagnetosomeHit] = {}
        rescue_hits: Dict[str, MagnetosomeHit] = {}
        for g_id, (_, winning_fam) in best_family_by_gene.items():
            fam_cands = passing_by_gene_fam.get((g_id, winning_fam))
            if not fam_cands:
                continue
            best_hit = _select_best_family_hit(fam_cands, ga_lookup=ga_lookup)
            if best_hit.tier == "strict":
                strict_hits[g_id] = best_hit
            else:
                rescue_hits[g_id] = best_hit

        return strict_hits, rescue_hits
