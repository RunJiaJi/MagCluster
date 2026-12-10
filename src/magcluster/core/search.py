"""High-performance profile-HMM homology search using PyHMMER."""

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import pyhmmer
from ..data import get_hmm_path, load_rules
from .predict import PredictedGene

#: Bit-score cutoff used for a profile that has no ``ga_seq`` / ``trusted_cutoff`` in rules.yaml.
DEFAULT_SCORE_CUTOFF = 25.0
#: Floor bit-score used for synteny-rescued hits inside a GA-anchored MGC (capped by profile GA_seq).
DEFAULT_RESCUE_SCORE_CUTOFF = 25.0
#: Default minimum fraction of the HMM profile covered by the alignment (0-1).
DEFAULT_HMM_COV_CUTOFF = 0.5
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
#: Chimeric fusion profiles allowed to fall back to either constituent parent family
#: when the fusion profile itself fails hmm_cov (e.g. single-domain MamO hitting MamEO).
FUSION_PROFILE_FAMILIES = {"MamEO": ("MamE", "MamO")}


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
        self.search_space_z = int(search_space_z)
        self.dom_ievalue_cutoff = float(dom_ievalue_cutoff)
        self.max_bias_ratio = float(max_bias_ratio)
        self.cpus = cpus

        # Load HMMs into memory and cache any native GA (seq, dom) cutoffs from HMM headers
        self.alphabet = pyhmmer.easel.Alphabet.amino()
        self.hmms = []
        self._hmm_ga: Dict[str, Tuple[float, float]] = {}
        with pyhmmer.plan7.HMMFile(str(self.hmm_path)) as hmm_file:
            self.hmms = list(hmm_file)
        for hmm in self.hmms:
            pname = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            ga = getattr(getattr(hmm, "cutoffs", None), "gathering", None)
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
        """Minimum sequence bit-score eligible for synteny rescue inside a GA-anchored MGC."""
        if self.score_cutoff is not None:
            return float(self.score_cutoff)
        return min(self.min_score_for(profile_name), DEFAULT_RESCUE_SCORE_CUTOFF)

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

        # Convert genes to digitized easel sequences
        easel_seqs = []
        gene_lookup = {}
        for g in genes:
            gene_lookup[g.gene_id] = g
            text_seq = pyhmmer.easel.TextSequence(
                name=g.gene_id.encode(),
                sequence=g.translation
            )
            easel_seqs.append(text_seq.digitize(self.alphabet))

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

        # Process hits: for each gene, track (1) highest bit-score across all statistically
        # valid profiles (passing E-value, rescue floor, bias guard, and single-domain i-Evalue)
        # to lock the winning parent_family, and (2) best coverage-passing hit within each
        # parent_family (so domain sub-profiles like MamO_Cter/MamO_Nter can win when MamO_full
        # fails hmm_cov, and high-scoring non-strict paralogs like divergent MamE cannot spill
        # over into unrelated lower-cutoff families like MamP).
        best_family_by_gene: Dict[str, Tuple[float, str, str]] = {}
        best_passing_by_gene_fam: Dict[Tuple[str, str], MagnetosomeHit] = {}

        for hmm, top_hits in zip(self.hmms, search_results):
            prof_name = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            meta = self.profile_meta.get(prof_name, {})
            parent_fam = meta.get("parent_family", prof_name)
            role = meta.get("role", "accessory")
            lineage = meta.get("lineage", "Other")
            color = meta.get("color", "#A8DADC")
            rescue_floor = self.rescue_score_for(prof_name)
            hmm_len = int(getattr(hmm, "M", 0))

            for hit in top_hits:
                g_id = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
                score = float(hit.score)
                evalue = float(hit.evalue)
                bias = float(getattr(hit, "bias", 0.0))

                if evalue > self.evalue_cutoff or score < rescue_floor:
                    continue

                if not _passes_bias_guard(score, bias, hmm_len, self.max_bias_ratio):
                    continue

                g_info = gene_lookup[g_id]
                hmm_cov, seq_cov, best_dom_ie, n_pass_doms = _compute_hit_coverages(
                    hit, hmm_len, len(g_info.translation), self.dom_ievalue_cutoff
                )
                if n_pass_doms == 0:
                    continue

                if g_id not in best_family_by_gene or score > best_family_by_gene[g_id][0]:
                    best_family_by_gene[g_id] = (score, parent_fam, prof_name)

                if hmm_cov < self.hmm_cov_cutoff:
                    continue

                best_dom_sc = _best_passing_dom_score(hit, self.dom_ievalue_cutoff)
                ga_seq_p = self.min_score_for(prof_name)
                ga_dom_p = self.min_dom_score_for(prof_name)
                is_strict_cand = score >= ga_seq_p and best_dom_sc >= ga_dom_p
                cand_tier = "strict" if is_strict_cand else "context_rescued"

                fam_key = (g_id, parent_fam)
                prev = best_passing_by_gene_fam.get(fam_key)
                if prev is not None:
                    prev_strict = prev.tier == "strict"
                    # Within the same parent_family, a strict GA-passing sub-profile always beats
                    # a sub-GA sub-profile (e.g. strict MamE_Nter beats sub-GA MamE_full); break
                    # ties within the same tier by bit score.
                    if (is_strict_cand, score) <= (prev_strict, prev.score):
                        continue

                best_passing_by_gene_fam[fam_key] = MagnetosomeHit(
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
                )

        strict_hits: Dict[str, MagnetosomeHit] = {}
        rescue_hits: Dict[str, MagnetosomeHit] = {}
        for g_id, (_, winning_fam, winning_prof) in best_family_by_gene.items():
            candidate_fams = FUSION_PROFILE_FAMILIES.get(winning_prof, (winning_fam,))
            best_hit: Optional[MagnetosomeHit] = None
            for fam in candidate_fams:
                cand = best_passing_by_gene_fam.get((g_id, fam))
                if cand is not None and (
                    best_hit is None
                    or (cand.tier == "strict", cand.score) > (best_hit.tier == "strict", best_hit.score)
                ):
                    best_hit = cand
            if best_hit is None:
                continue

            if best_hit.tier == "strict":
                strict_hits[g_id] = best_hit
            else:
                rescue_hits[g_id] = best_hit

        return strict_hits, rescue_hits
