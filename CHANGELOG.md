# Changelog

All notable changes to MagCluster are documented here.

## [1.3.1] - 2026-12-13

Precision refinement release following full 717-MTB genome evaluation of `v1.3.0`: standardizes short/long `FeoA` profile naming (`FeoA_1` / `FeoA_2`), eliminates bimodal super-long `MamE_Cter_greigite` fusion hits and isolated sub-GA `MamE_Cter_greigite` calls in pure Magnetite MGCs, and recovers shorter high-scoring `MamT_greigite` isoforms (~685 aa).

### Changed
- **Standardized `FeoA` profile naming**: Renamed short `FeoA` (`M=79`) to **`FeoA_1`** and long `FeoA_long` (`M=246`) to **`FeoA_2`** (matching existing `Mad10_1`/`Mad10_2` and `MamG_1`/`MamG_2_Mms5` short/long conventions; canonical core `MamI` retains its name).
- **Scoped split-domain `seq_cov` relaxation strictly to non-greigite profiles**: `_is_domain_subprofile` now applies `<= 0.25` relaxation only to split profiles that have a full-length counterpart (`MamE`/`MamO`/`Man5` `*_Nter`/`*_Cter`), restoring standard `--min-seq-cov` (`0.40`) on standalone `MamE_Cter_greigite` / `MamE_Nter_greigite` to filter 850–983 aa fusion proteins (`seq_cov ~ 0.29`).
- **Eliminated isolated `MamE_Cter_greigite` cross-annotations in Magnetite MGCs**:
  - Raised synteny rescue floor for high-GA `Desulfo_greigite` profiles (`GA_seq >= 100`) to `0.60 × GA_seq` (`MamE_Cter_greigite`: `81.5 → 108.6`; `MamB_greigite`: `101.5 → 135.3`).
  - Added cross-lineage promotion guard in `_select_best_family_hit` so a low-GA non-greigite `strict` hit (e.g. `MamE_Cter`) cannot promote a far-below-GA `Desulfo_greigite` hit (`< 0.75 × GA_seq`) to `strict`.
  - Relaxed single-domain rescue floor for multi-domain `*_full` profiles (`GA_seq - GA_dom >= 50`, e.g. `MamE_full`) to `0.30 × GA_dom`, preventing divergent two-domain full-length `MamE` from falling back to `MamE_Cter_greigite`.
  - Added biological consistency guard in `ClusterEngine` suppressing isolated sub-GA (`context_rescued`) `Desulfo_greigite` hits inside MGCs that have zero `strict` greigite hits and no other greigite family.
- **Giant fusion HMM short-isoform recovery**: Added high-score full-sequence-coverage exemption (`hmm.M >= 600`, `score >= 300`, `seq_cov >= 0.90`, `hmm_cov >= 0.35`, `dom_ievalue <= 1e-10`) so bona fide ~685 aa `MamT_greigite` isoforms (`score ~ 839`, `seq_cov = 0.99`) are annotated cleanly as `strict` `MamT_greigite` instead of falling back to `MamE_Cter_greigite`.

## [1.3.0] - 2026-12-13

Real-world 717-MTB benchmark refinement release combining search/clustering rule upgrades with an expanded **98-profile compact magnetosome HMM library** (970 curated reference proteins) and hard-negative recalibration. Across 706 multi-phylum MTB MGC benchmarks, increases `FeoA`/`FeoA_long` recall alongside `FeoB` from **30.7% → 84.4%**, eliminates **100%** of low-score CDF/DmeF (`<100` bits) and super-long `MamI` false positives, cuts non-greigite `MamE_Nter_greigite` cross-annotation by **97.3%**, boosts Planctomycetota greigite subtype consistency (+41.1%) and deep-branching core recall (`Bdellovibrionota` +1.41 strict core families/MGC), while maintaining **0.075 FP/genome** (3 FPs across 171,258 proteins, **0/40** false MGCs) on 40 non-MTB RefSeq complete proteomes.

### Added
- **Expanded 98-profile compact HMM database** (970 curated reference proteins; +148 verified cross-phylum sequences across 76 parent families; 100% pass `[0.80×, 1.25×]` compactness QC and `368/368` (100%) magnetite vs. greigite subtype purity QC):
  - Added dedicated **`FeoA_long`** (`M=246`, 21 sequences) alongside expanded short **`FeoA`** (`+11`), raising `FeoA` recall alongside `FeoB` from 30.7% to 84.4%.
  - Expanded verified singleton models (**`Mad3`** `1→7`, **`Mad18`** `1→2`, **`Mae1`** `1→2`), Planctomycetota greigite representatives (`+19`), and deep-branching magnetite core proteins (`+89` across `Omnitrophota`, `Hydrogenedentota`, `Myxococcota_A`, `Bdellovibrionota`, `Elusimicrobiota`, `Nitrospinota_A`, and `Planctomycetota`).
  - Recalibrated all 98 `(GA_seq, GA_dom)`, `TC`, and `NC` cutoffs against 40 non-MTB RefSeq proteomes plus verified `DmeF` hard negatives, with wider clean-separation safety margins (up to `+25 bits`) for housekeeping-domain families.
- **Bidirectional sequence coverage guard (`--min-seq-cov`, default `0.40`)**:
  - Rejects giant multi-domain false positives (e.g., 600–1200 aa TPR `MamA`-like proteins and super-long `MamI`), while automatically relaxing split-domain sub-profiles (`*_Nter`/`*_Cter`) to `<= 0.25` and short `FeoA` to `<= 0.20` (`0.0` disables).
- **Linear contig-edge truncated gene exemption**:
  - Recovers partial magnetosome genes truncated at linear contig boundaries (`gene_index == 0 / N-1`) or flagged `partial=True` by Pyrodigal when `hmm_cov >= 0.25`, `seq_cov >= 0.70`, `dom_ievalue <= 1e-6`, and `score >= max(35.0, rescue_floor)`.

### Changed
- **Decoupled same-family subtype competition**: Within a winning `parent_family`, once any coverage-passing sub-profile meets `strict` GA, the highest-scoring subtype wins as `strict` (preventing lower-GA subtypes such as `MamE_Nter_greigite` from hijacking higher-scoring `MamE_full`/`MamE_Nter`, while preserving split-domain priority over incomplete `*_full` matches).
- **Coverage-first, leak-proof cross-family locking**: Only coverage-passing hits compete for the gene's winning `parent_family` (stopping low-coverage partial hits to giant chimeric HMMs such as `MamT_greigite` or `MamD` from shadowing valid full-length `MamP`/`Mms6` hits), while locking `parent_family` prior to elevated per-family rescue floors (preventing rejected low-score CDFs from leaking into low-GA singleton `Mae6`).
- **GA-scaled synteny rescue floors**: `rescue_score_for` scales at `0.45 × GA_seq` (and `0.45 × GA_dom` when `GA_dom > 25.0`), floored at `25.0` and capped at `GA_seq`, blocking `DmeF`/low-score CDFs inside MGCs while retaining divergent core proteins (e.g., `MSR-1 MamM_like` and Planctomycetota `MamL`/`MamM`).
- **`FeoAB` syntenic bridging & companion operon absorption**: Strict `FeoA`/`FeoA_long`/`FeoB` hits now bridge adjacent sub-operons (`MamXYZ–FeoAB–MamF–MamG`) and allow companion `>= 2` non-Feo + `FeoAB` operons (e.g., `MSR-1` `FeoAB–MamF–MamG_2_Mms5`) to enter confirmed GA-anchored MGCs without ever relaxing the primary non-Feo MGC anchor gate or altering `Contig_Edge` semantics.

## [1.2.0] - 2026-12-10

Major homology-threshold, HMM database, and synteny-aware rescue release. Reduces whole-genome non-MTB single-protein false positives by **99.78%** (33.60 → 0.075 FP/genome across 40 non-MTB RefSeq complete proteomes, 171,258 proteins; 0/40 false MGCs) while preserving **100%** core-family recall across 22 independent multi-phylum MTB genomes, eliminating slice-dependent E-value drift (`36.07×` → `1.000000×`), and running 1.4–1.8× faster with zero new dependencies.

### Added
- **Curated 97-profile compact magnetosome HMM library** (rebuilt from 822 domain-verified reference proteins across 43 strains and 76 parent families):
  - Trimmed sparse MSA columns (`occupancy >= 0.30` for `n >= 4` profiles) so all 97 HMMs satisfy `0.80 <= hmm.M / median_length <= 1.25` (resolving 3–4× length bloat in `MamA`, `MamT_greigite`, and `FeoA`).
  - Split chimeric `MamO_domain` into domain-pure **`MamO_Nter`** (N-terminal serine-protease domain) and **`MamO_Cter`** (C-terminal TauE/SafE domain); removed fragmented chimeric `MamT_greigite_partial` and deprecated `MamE_greigite` / `MamP_greigite`; added curated split/subfamily models (`MamG_1`, `MamG_2_Mms5`, `Mad10_1`, `Mad10_2`, `MamI_4_greigite`, `MamI_5_greigite`, `MamB_greigite`, `MamMB_greigite`, expanded `MamEO`/`MamE_Nter`/`MamE_Cter` and greigite core models).
- **Calibrated per-profile dual bit-score thresholds (`GA_seq`, `GA_dom`) embedded natively in `magnetosome.hmm` and `rules.yaml`**:
  - Calibrated via sequence-deduplicated 3-fold / leave-one-out cross-validation against 40 phylogenetically diverse non-MTB RefSeq proteomes (171,258 proteins), storing Pfam-style `GA`, `TC`, and `NC` sequence/domain cutoffs in every HMM header and in `rules.yaml`.
  - 2D `(GA_seq, GA_dom)` filtering eliminates tandem-repeat false positives (e.g. `MamA` TPR hits: 622 → 0) and widespread housekeeping paralogs (`DegQ`, `CDF`, `MreB`, `ClpB`, `ArsB`, `DAG kinase`).
  - Passing an explicit `-s / --score` continues to override per-profile cutoffs globally (and disables per-profile `GA_dom`) for 100% CLI backward compatibility.
- **Statistical search guards & slice-invariant E-values**:
  - `--search-space-z` (default `4000`, `0` = dynamic input gene count): passes fixed `Z` and `domZ` to PyHMMER so full genomes and single-contig slices yield identical E-values.
  - `--dom-ievalue` (default `1e-3`): requires passing domains (`domain.i_evalue <= 1e-3`) for hit acceptance and coverage calculation (MacSyFinder v2 standard; removes weak-domain fallback).
  - `--max-bias-ratio` (default `0.50`, relaxed to `>= 0.70` for short transmembrane profiles `M < 120`, `1.0` disables): rejects composition-bias-dominated hits where `bias / (score + bias)` exceeds the ceiling.
- **Two-tier GA-anchored MGC synteny rescue (`--no-context-rescue` to disable)**:
  - Single-pass `MagnetosomeSearcher.search_genes_tiered()` separates winning hits into `strict` (passing per-profile `GA_seq` and `GA_dom`) and `context_rescued` (passing all Step 2 statistical guards and rescue floor `min(GA_seq, 25.0)`).
  - `ClusterEngine.cluster_genome()` admits a genome as MGC-positive **only** when at least one primary syntenic subcluster is independently anchored by `>= threshold` distinct `strict` non-Feo families; inside confirmed MGCs, syntenic `context_rescued` neighbors (and secondary subclusters with `>= 2` strict families + rescued neighbors) are recovered while unclustered output remains strictly GA-filtered.
- **Expanded per-genome TSV schema & `magcluster db` display**:
  - `{genome}_mgc_genes.tsv` now has 16 columns, adding `dom_ievalue`, `bias`, and `tier` (`strict` or `context_rescued`).
  - Sliced GenBank CDS `/note` qualifiers now append `Tier=strict` or `Tier=context_rescued`.
  - `magcluster db` now displays the calibrated `GA (seq/dom)` column for all 97 profiles.

### Changed
- `hmm_cov` is now computed directly against each compact HMM's true model length `hmm.M` rather than `min(hmm.M, median_length)`.
- Within the winning `parent_family`, a `strict` GA-passing sub-profile now takes precedence over a sub-GA sub-profile of the same family.

## [1.1.4] - 2026-11-25

Quality-flag refinement (`Contig_Edge`, `Multi_Contig`), 5-class mineral type classification, and edge-case correctness release. Detection outputs on the standard MSR-1 benchmark remain byte-identical to `v1.1.3`.

### Changed
- **`Contig_Edge` decoupled from `--flank` and restricted to linear contigs**:
  - `MGCSubcluster.on_edge` now triggers strictly when a clustered magnetosome protein sits directly at the first (`index == 0`) or last (`index == N - 1`) gene of a **linear** contig, independent of `--flank`.
  - Complete circular replicons are never flagged as `Contig_Edge`, eliminating contradictory `Contig_Edge,Spans_Origin` combinations.
- **Per-subcluster `Contig_Edge` reporting and new `Multi_Contig` flag**:
  - Removed coarse genome-wide `any()` aggregation of `on_edge` for multi-subcluster MGCs. Single-subcluster edge hits continue to report `Contig_Edge`, whereas multi-subcluster MGCs report the exact affected subcluster(s) (e.g. `Contig_Edge(loc2)` or `Contig_Edge(loc1;loc3)`).
  - Added the `Multi_Contig` flag whenever an MGC's subclusters span more than one contig, and unified `Spans_Origin` emission inside `ClusterScorer.score_cluster()`.
- **Upgraded 5-class `mineral_type` classification (`Magnetite` / `Greigite` / `Both` / `Putative_Greigite` / `Unknown`)**:
  - Replaced raw greigite hit counting with deduplicated distinct-family evaluation using structured `lineage` metadata (`Desulfo_greigite`, with profile-name fallback), preventing split genes (e.g. `MamE_Nter_greigite` + `MamE_Cter_greigite`) or tandem duplicates from double-counting.
  - Jointly evaluates distinct greigite-associated families (`G`, including `MamT_greigite`), distinct non-greigite core families excluding shared `MamK` and single split-gene complementary halves (`M`), core regular + `_greigite` dual-copy co-occurrence, magnetite-specific core families (`MamL`/`MamM`), and total non-greigite core family count (`M_all`):
    - `Both`: `G >= 3` and ((core dual-copy co-occurrence with `M >= 2`) or (`MamL`/`MamM` present with `M >= 3`))
    - `Greigite`: `G >= 3` (otherwise; prevents tandem `MamT` paralogs or single-copy divergent greigite MGCs lacking `MamL`/`MamM` from falsely triggering `Both`)
    - `Magnetite`: `1 <= G <= 2` and `M >= 3`, or `G == 0` and `M_all >= 3`
    - `Putative_Greigite`: `1 <= G <= 2` and `M < 3`
    - `Unknown`: `G == 0` and `M_all < 3`

### Fixed
- **Decoupled `--flank` from MGC membership & bounded flank expansion**: distant unclustered magnetosome hits that fall inside flanking context regions are no longer pulled into `core_hits`/`accessory_hits`, `cluster_id=MGC` tables, `n_clustered_hits`, or `mineral_type` scoring; flank expansion and slice merging now stop at gaps `> 25 kb` (e.g. scaffold N-gaps), and `write_genome_cluster_tables()` deduplicates gene IDs consistently with FASTA export and works cleanly when called via Python API without manually setting `g.genome_name`.
- **Preserved native GenBank/Prodigal gene IDs in TSV/FAA**: removed `_short_gene_id()`, so Prokka/Bakta `locus_tag` values starting with `{genome_name}_` (e.g. `AMB1_0001`) stay consistent across `.tsv`, `.faa`, and `.gbk` instead of being rewritten to `gene_0001`.
- **GenBank, FASTA, & Pyrodigal edge cases**: handled CDS features with `strand=None`, `UndefinedSequence` (`ORIGIN`-less GenBank records), trailing `*` and stop-only/empty translations, empty `/locus_tag`, corrupted gzip streams (`zlib.error`), circular origin-wrapping `CompoundLocation` CDSs, overlapping/nested CDS slice boundaries (`max(g.end)`), and Pyrodigal meta-mode per-model translation tables.
- **Circular origin clustering, multi-island coordinates, & FASTA topology detection**: rescued MGCs split across the 0 bp origin on complete circular replicons (including retaining `Spans_Origin` when another replicon also holds a subcluster), synced `cluster_core_start`/`end` and `origin_gap` math for accurate `core_span_bp`, avoided collapsing distant independent islands (`>= 3` subclusters or `> 25 kb` across origin), partitioned overlapping interior flanks of origin-bridged slices on small circular replicons so no genes are duplicated and `span_bp <= contig_length`, excluded `linear`/`partial`/`non-circular`/`circular=false` FASTA headers while recognizing `is_circular=true`, and skipped coordinate-less (`0..0`) genes in mixed `.faa` files.
- **HMM search (`MamEO` fusion fallback)**: allowed chimeric `MamEO` profile hits that fail `hmm_cov` to fall back to constituent `MamO` hits (e.g. `MamO_domain`) instead of silently dropping valid `MamO` proteins.
- **GenBank accession extraction, Clinker HTML, run log, & CLI polish**: tightened `_ACCESSION_RE` in `clinker_export.py` so ordinary genome names like `AMB-1`, `BACTERIUM_01`, or `FRESHWATER_MAG12` are never misparsed as INSDC accessions and truncated in `.gbk` headers; fixed `customize_clinker_html()` so ordinary external GenBank `/note` qualifiers no longer short-circuit coordinate fallback and `strand: null` no longer raises `TypeError`; fixed `inspect_genbank_for_clinker()` so external GenBank files titled `"Magnetosome Gene Cluster"` still get HMM-annotated; ensured `magcluster clinker --force` validates `-l/--list` matches before deleting old HTMLs; fixed `PlainFormatter` so `[contig edge]` and bracketed paths are preserved in `magcluster.log`; unified `static_plot.py` colors/coordinates with Clinker; fixed `_read_gbk_record_names()` to prefer `VERSION` over `ACCESSION` and support `.gz`; surfaced `--static-plot` summary in console output; and cleaned unused helper methods and redundant variables.

## [1.1.3] - 2026-11-09

HMM / sequence coverage reporting and `--min-hmm-cov` significance filtering release.

### Added
- **HMM and protein sequence coverage in `{genome}_mgc_genes.tsv`**:
  - Added `hmm_cov` (fraction of the HMM profile covered by aligned domain intervals, `0.00–1.00`)
    and `seq_cov` (fraction of the target protein covered by aligned domain intervals, `0.00–1.00`)
    to `MagnetosomeHit` and per-genome `{genome}_mgc_genes.tsv` tables, while keeping
    `{genome}_magnetosome_proteins.faa` headers concise.
- **Minimum HMM coverage threshold (`--min-hmm-cov`, default `0.5`)**:
  - Added `--min-hmm-cov` (`0.0–1.0`, default `0.5`) to `magcluster run` alongside `-e/--evalue`
    (`1e-5`) and `-s/--score` (`25.0`) to filter out spurious partial-motif matches (e.g. generic
    TPR/ATPase/protease short motif hits covering < 50% of the HMM model) and accurately assign
    single-domain proteins to domain profiles (such as `MamO_domain` vs `MamO_full`).

## [1.1.2] - 2026-11-09

Concise, non-redundant per-genome output formatting release. MGC calling rules, HMM profiles and
thresholds are unchanged.

### Changed
- **Concise, non-redundant per-genome TSV and FASTA outputs**:
  - Removed the redundant `genome` column from per-genome `{genome}_mgc_genes.tsv` tables
    (whose file names already carry the full genome name), shortened `cluster_id` inside
    per-genome tables and FASTA headers from `{genome}_MGC` to `MGC` (or `unclustered`), and
    dropped `[genome]` from `{genome}_magnetosome_proteins.faa` headers.
  - Pyrodigal-predicted gene IDs now use concise `gene_00001` numbering rather than repeating
    the full `{genome}_00001` prefix across `.tsv`, `.faa`, and `.gbk` `/locus_tag` qualifiers.

## [1.1.1] - 2026-11-07

Bug-fix and UX polish release following real-world user testing of v1.1.0. MGC calling rules,
HMM profiles and thresholds are unchanged.

### Fixed
- **Protein FASTA files with `.fasta`/`.fa` extensions**: files containing amino acid
  sequences (rather than DNA/RNA contigs) under `.fasta`, `.fa`, `.fna` or extensionless
  names are now automatically detected and parsed as protein FASTA with a notice, instead of
  being fed to Pyrodigal as nucleotide contigs and silently reporting `0` hits.
- **Duplicate sequence / locus IDs**: FASTA headers that share the same first whitespace
  token (e.g. `>genbankID| Magnetosome protein ... AGG16234.1 [FH-1]`) as well as duplicate
  contig IDs or duplicate GenBank `locus_tag` qualifiers are now automatically disambiguated
  and deduplicated with a warning, preventing hits from overwriting one another.
- **GenBank `Partial codon` BiopythonWarning**: `parse_genbank()` now skips untranslated
  `/pseudo` pseudogene CDS features, honours `codon_start` / `transl_table`, and trims
  trailing partial codons before *in silico* translation so NCBI `.gbff` files never trigger
  `BiopythonWarning: Partial codon, len(sequence) not a multiple of three`.
- **Multi-subcluster coordinate display & `_locN` numbering**:
  - `MGCCluster.format_coordinates()` now lists individual subcluster intervals whenever an
    MGC has multiple discrete subclusters—including multiple subclusters on the same
    chromosome (such as AMB-1's magnetosome island and magnetosome islet)—instead of
    reporting a chromosome-wide bounding span.
  - Fixed multi-contig `subcluster_id` numbering in `ClusterEngine.cluster_genome()` so
    subclusters across different contigs are numbered sequentially (`_loc1`, `_loc2`, ...) in
    `magcluster.log`, matching `.gbk` slices.
- **GenBank header consistency & Clinker locus labels**:
  - Genomes carrying a standard INSDC/RefSeq accession (e.g. `GCF_000009985.1_ASM998v1_genomic`)
    now consistently use that accession in `.gbk` `ACCESSION`/`VERSION`/`LOCUS` headers even
    when the full file name is under 68 characters; single-locus `DEFINITION` lines no longer
    repeat the word `cluster`.
  - `customize_clinker_html()` now populates untruncated, unique `ACCESSION` locus names
    (e.g. `GCF_000009985.1_loc1`..`loc4`, `MSR-1_genome_loc1`..`loc4`) in Clinker's HTML
    JSON instead of 16-character truncated `LOCUS` prefixes.
- **Rich markup stripping on batch progress lines**: escaped batch progress labels in
  `magcluster run` and `magcluster clinker` (`(batch 1/2, 50 clusters: first .. last)`) so
  Rich no longer strips `[batch ...]` as an unknown style tag.
- **No stray `magcluster_clinker.log` when `-o` targets an `.html` file**: passing a direct
  HTML file path (`magcluster clinker ... -o figure.html`) no longer drops an unrequested
  `magcluster_clinker.log` into the current working directory unless `--log` is explicitly
  provided (directory targets `-o <outdir>` continue writing `<outdir>/magcluster_clinker.log`).

### Added
- **Batch membership manifest (`MGC_align_batches.tsv`)**: whenever Clinker splits clusters
  into multiple HTML files (`n_batches > 1`), a companion TSV mapping each `cluster_id` to
  its `batch` number and `html_file` is written automatically (and cleaned up by `--force`).
- **Actionable Clinker diagnostics**:
  - Passing `-l/--list` with bare cluster/genome IDs without an input directory now hints to
    supply the GenBank/results directory alongside `-l`.
  - Passing an unsliced whole-genome GenBank file (`> 500` CDSs) to `magcluster clinker`
    emits a warning recommending `magcluster run` to slice MGC loci first.
  - When a generated Clinker HTML exceeds 30 MB due to dense pairwise alignments, a tip
    suggests lowering `--batch-size` (e.g. `-b 20`) or passing `--clinker-opts "-na"`.

## [1.1.0] - 2026-11-06

Feature and usability release for repository-scale MGC screening and standalone Clinker
visualization. MGC detection rules, HMM search parameters and output contents for normal
short genome names remain identical to 1.0.1.

### Added
- Standalone `magcluster clinker` subcommand: generate interactive Clinker HTML figures
  directly from sliced MGC GenBank files (`clusters_gbk/*.gbk`, `.gbff`, `.gbk.gz`),
  directories (including a `magcluster run` results folder, where `clusters_gbk/` is
  auto-detected), or a custom ordered list (`-l/--list FILE`). MagCluster's 8-family color
  palette and domain labels (`MamE_Cter`, `MamQ_greigite`, stripped `_full` suffixes) are
  restored automatically from embedded GenBank `/note` metadata without needing the original
  genomes or TSV tables; external third-party GenBank files are annotated on the fly with the
  built-in 92 magnetosome HMMs.
- Automatic Clinker batching (`-b/--batch-size`, default `50`; `0` disables splitting) in
  both `magcluster run` and `magcluster clinker`: when more than `--batch-size` MGC clusters
  are plotted, clusters are partitioned sequentially in input file order into
  `MGC_align_batch01.html`, `MGC_align_batch02.html`, ... so pairwise alignments stay fast
  and browser SVG rendering remains responsive. Runs with at most `--batch-size` MGC clusters
  continue to write a single `MGC_align.html`.
- Cohort summary table (`mgc_summary.tsv`) written to the output directory on every
  `magcluster run`, with one row per input genome reporting detection status, total genes,
  total and clustered HMM hits, cluster ID, subcluster count, coordinates, distinct family
  count, predicted mineral type (`Magnetite`, `Greigite`, `Putative/Mixed`), flags
  (`Contig_Edge`, `Spans_Origin`), family list, and sliced `.gbk` path.

### Fixed
- Long genome names (> 68 characters with `_MGC` or `_locN`) no longer trigger
  `BiopythonWarning: Annotation '...' too long for 'ACCESSION'/'VERSION' line` during GenBank
  export. While the `.gbk` file name (and thus Clinker's displayed cluster title) stays
  unchanged, internal GenBank `ACCESSION`/`VERSION`/`LOCUS` headers now retain only the
  extracted assembly/sequence accession (e.g. `GCA_002753255.1_loc1`, falling back to safe
  truncation when no standard accession is present), and `LOCUS` names preserve `_locN`
  suffixes across multi-locus slices. Full genome names remain recorded in `DEFINITION`
  (soft-wrapped across lines when exceeding 68 characters) and `/organism`.
- Multi-contig MGCs were displayed in console/log summaries with global `min(start)-max(end)`
  appended to a comma-joined contig list (e.g. `ctg1,ctg2,ctg3:3-7681`). Coordinates are now
  formatted per subcluster (`ctg1:s1-e1, ctg2:s2-e2, ...`) whenever an MGC spans multiple
  contigs.
- Default `--threads 0` on HPC schedulers (SLURM/PBS cgroups) now resolves the effective
  CPU affinity count via `os.sched_getaffinity(0)` and passes that concrete integer to both
  PyHMMER and Clinker (`-j`), preventing Clinker's `multiprocessing.Pool` from spawning
  workers for all physical host CPUs.

### Changed
- Terminal output at the end of large batch runs (> 10 genomes with hits or > 10 Clinker
  HTML batches) folds per-file path listings into concise summary counts while still
  recording every file path in `magcluster.log`.

## [1.0.1] - 2026-10-21

Bug-fix release. MGC detection (gene prediction, HMM search, clustering rules and
thresholds) is unchanged. With default options, the result tables, protein FASTA and
GenBank slices are byte-identical to 1.0.0 for the same genome ID (see "Changed" for
how genome IDs are now derived).

### Fixed
- `-s/--score` had no effect: the per-profile `trusted_cutoff` (25.0) in `rules.yaml`
  always took precedence. An explicit `-s` value now applies to all profiles (including values
  below 25). Without `-s`, the per-profile cutoffs are used as before.
- Genome-name collisions: the genome ID was the file name up to the first `.`, so
  `A/genomic.gbff` and `B/genomic.gbff` (NCBI Datasets layout) were merged into one MGC.
  `strainX.v1.fna` and `strainX.v2.fna` also overwrote each other's genes. Genome IDs are now
  unique (see "Changed"). Hits and genes are kept per genome, so identical gene IDs in
  different genomes no longer mix.
- A directory containing a non-genome file (e.g. `README.txt`) crashed the whole batch and
  wrote no output. Only files with genome extensions are now read from directories; other
  files are skipped with a warning. A file that cannot be parsed is reported and skipped.
  Each genome's outputs are written as soon as it is processed.
- File names with spaces crashed GenBank/HTML writing (`Invalid whitespace ... LOCUS`).
  Genome IDs are now sanitised; the original path is recorded in the run log.
- Dependency floors: `typer>=0.16.0` and `pyhmmer>=0.10.1` (0.10.0 is yanked). typer
  <= 0.15.3 crashes (`TypeError ... make_metavar()`) together with click >= 8.2, which pip and
  conda install by default. typer 0.15.4 avoids this only through its own `click<8.2` pin.
  0.16.0 is the first release that works with every click version, and it was tested with
  click 8.0.0, 8.1.8, 8.2.0 and 8.5.0. The unused `pandas` and `pyfamsa` runtime
  dependencies were removed; `pyfamsa` is now the optional extra `magcluster[build-db]`,
  needed only by `scripts/build_database.py`.
- `--force` now removes the outputs of the previous run in that folder (tables, FASTA,
  `MGC_align.html`, `clusters_gbk/*.gbk`, `figures/*.svg`, `magcluster.log`) before
  writing. Other files are kept.
- A Clinker failure (e.g. a bad `--clinker-opts`) is now reported as an error with exit
  code 1. The run no longer claims that `MGC_align.html` was generated.
- Numeric options are validated with clear errors (exit code 2): `--threads >= 0`
  (values above the available cores are capped with a warning), `--evalue >= 0`,
  `--max-gap >= 0`, `--threshold >= 1`, `--flank >= 0`, `0 <= --identity <= 1`. Before,
  `-un -2` raised an IndexError and the other values were silently accepted.
- Clear one-line errors instead of Python tracebacks: empty, text or binary files given as
  FASTA; GFF3 input (not supported, and no longer documented as supported); unbalanced quotes
  in `--clinker-opts`; `-o` pointing to an existing file.
- `--single` on less than 20 kb of sequence crashed in Pyrodigal training. It now falls back
  to metagenome mode with a warning.
- MGCs on a complete circular replicon whose subclusters lie on both sides of the origin
  were reported with an almost genome-wide range (e.g. `5378-4365795`). They are now
  reported as the shortest arc (`start > end`, marked "spans origin"). Which genes belong to
  the MGC is unchanged.
- The same input listed twice (or a file plus its folder) is processed once. Before, its
  rows appeared twice in the table.
- `-h` now works as an alias of `--help`.
- `magcluster db --help` printed a blank usage line (and `run --help` omitted
  `[OPTIONS]`) with recent typer releases (e.g. 0.27); both usage lines are complete again.
- `--clinker-help` showed "alignment scores ." because Rich swallowed `[default: 2]`.
- matplotlib and pyGenomeViz are imported only when `--static-plot` is used, and their font
  cache / font_manager messages are silenced. `--help`, `--version` and `--no-plot` runs
  print nothing from matplotlib. The root logger is no longer configured by MagCluster.
- Duplicate "(default: 3)" text removed from `--help`.
- `--meta/--single` now prints a notice when it is ignored because the input already has
  CDS annotations.
- Relative output paths in `--clinker-opts` (e.g. `-mo matrix.tsv`) are written inside the
  output directory instead of the current working directory.

### Added
- Run log: every `magcluster run` writes `magcluster.log` to the output directory
  (overwritten on re-runs). `--log FILE` writes it elsewhere. The log records the timestamp,
  MagCluster/Python/dependency versions, the full command line, all effective parameters,
  the genome ID of each input, per-genome progress, timings and results (including subcluster
  coordinates and families), and every warning or error (including skipped files). Console
  output is unchanged apart from a final "Run Log:" line.
- Python 3.13 in CI and package classifiers.
- Regression tests for all of the above, using a 90 kb MSR-1 magnetosome-island test genome
  (`tests/data/`).

### Changed
- Genome ID = file name minus `.gz` and one known genome extension, e.g.
  `GCF_000513295.1.fna` -> `GCF_000513295.1` (was `GCF_000513295`) and `strainX.v1.fna` ->
  `strainX.v1`. Whitespace and characters other than letters, digits, `.`, `-` and `_` become
  `_`. When two inputs give the same ID (compared case-insensitively), later ones get `_2`,
  `_3`, ... and a warning is printed. **Output file names, the `genome`/`cluster_id` columns and
  Pyrodigal gene IDs (`{genome}_00001`) change for inputs whose names contain extra dots or
  special characters.**
- Exit code 1 if any input could not be processed or Clinker failed. The results of the other
  genomes are still written.
- Directory inputs are processed in sorted file-name order.
- The `clinker` executable next to the running Python interpreter is preferred over `PATH`.

### Documentation
- Note on platforms: on Apple silicon (arm64), HMMER's SIMD code can change the last printed
  digit of an E-value compared with Linux x86_64 (e.g. `6.43e-194` vs `6.44e-194`). Hits,
  coordinates, scores and clusters are the same. The tests compare the 1.0.0 reference
  outputs byte for byte on Linux x86_64 and with a float tolerance elsewhere.
- Tests check CLI output independently of terminal colour and width, so they also pass on
  GitHub Actions, where Rich/typer force colour output.
- README: install with `pip install magcluster` or
  `conda install -c conda-forge -c bioconda magcluster`. The logo now uses an absolute URL so
  it renders on PyPI. Option aliases (`--min-families`, `--unmag-num`, `-h`), all outputs
  (including `figures/` and `magcluster.log`) and the `-s` semantics are documented.
- README: corrected the MGC rule. An MGC needs at least `--threshold` (default 3) distinct
  magnetosome families, and **any non-Feo family counts**. It was described as "3 of the 10
  core families". The `clustering_params` and per-profile `evalue_cutoff` keys in `rules.yaml`
  are documented as informational (not read). They are left unchanged to avoid any behaviour
  change.

## [1.0.0] - 2026-10-19
- Prokka/BLAST-free rewrite: Pyrodigal gene prediction, PyHMMER search with 92 curated
  magnetosome HMM profiles, synteny-aware subcluster slicing, Clinker visualisation.
