# MagCluster <img src='https://raw.githubusercontent.com/RunJiaJi/MagCluster/main/docs/_static/logo_new.svg' align='right' width=220 alt="MagCluster Logo" />

[![PyPI Version](https://img.shields.io/pypi/v/magcluster?style=flat-square&logo=pypi&logoColor=white&label=PyPI)](https://pypi.org/project/magcluster/)
[![PyPI Downloads](https://img.shields.io/pepy/dt/magcluster?style=flat-square&logo=pypi&logoColor=white&label=PyPI%20downloads)](https://pepy.tech/project/magcluster)
[![Bioconda Version](https://img.shields.io/conda/vn/bioconda/magcluster?style=flat-square&logo=anaconda&logoColor=white&label=Bioconda)](https://anaconda.org/bioconda/magcluster)
[![Bioconda Downloads](https://img.shields.io/conda/dn/bioconda/magcluster?style=flat-square&logo=anaconda&logoColor=white&label=Bioconda%20downloads)](https://anaconda.org/bioconda/magcluster)
[![Python Version](https://img.shields.io/badge/python-3.10%2B-blue?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-green.svg?style=flat-square)](https://www.gnu.org/licenses/gpl-3.0)
[![DOI](https://img.shields.io/badge/DOI-10.1128%2Fmra.01031--21-blue?style=flat-square)](https://doi.org/10.1128/mra.01031-21)
[![Citations](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.crossref.org%2Fworks%2F10.1128%2Fmra.01031-21&query=%24.message.is-referenced-by-count&label=Citations&color=blue&style=flat-square)](https://doi.org/10.1128/mra.01031-21)

[English](https://github.com/RunJiaJi/MagCluster/blob/main/README.md) | [中文说明](https://github.com/RunJiaJi/MagCluster/blob/main/README_zh.md)

**MagCluster** is a tool for finding, annotating, and visualizing magnetosome gene clusters (MGCs) in bacterial genomes.

---

## What's New in v1.3

- **98 compact domain-curated magnetosome HMMs** (970 verified cross-phylum reference proteins): adds dedicated short/long **`FeoA_1` / `FeoA_2`** models (raising `FeoA` recall alongside `FeoB` from **30.7% → 92.8%** across 717 MTB genomes), expands Planctomycetota greigite representatives, verified singletons (`Mad3`, `Mad18`, `Mae1`), and deep-branching core proteins (recovering **710/717 = 99.02%** MTB genomes with `368/368` 100% magnetite/greigite subtype purity).
- **Bidirectional coverage & subtype hygiene (`--min-seq-cov 0.40`)**: eliminates giant multi-domain false positives (super-long `MamI` and 600–1200 aa TPR `MamA`) and bimodal `MamE_Cter_greigite` fusion hits, decouples same-family subtype competition, blocks low-score CDF/DmeF via GA-scaled rescue floors, and suppresses isolated sub-GA greigite calls in pure Magnetite MGCs.
- **Truncated-gene, short-isoform & `FeoAB` companion-operon recovery**: recovers partial genes at linear contig edges, ~685 aa high-scoring `MamT_greigite` isoforms, and `FeoAB`-bridged / companion operons (e.g. *Magnetospirillum* `FeoAB–MamF–MamG_2_Mms5`) inside GA-anchored MGCs.
- **Calibrated per-profile `GA / TC / NC` thresholds + statistical search guards** (v1.2): empirically calibrated `(GA_seq, GA_dom)` thresholds with fixed search space (`--search-space-z 4000`), `--dom-ievalue 1e-3`, `--max-bias-ratio 0.50`, and GA-anchored synteny rescue (`--no-context-rescue` disables), maintaining **0.075 FP/genome** (3 FPs across 171,258 proteins; **0/40** false MGCs) on 40 non-MTB RefSeq complete proteomes.
- **Standalone `magcluster clinker`, auto-batching (`--batch-size 50`), and `mgc_summary.tsv`** (v1.1): re-plot sliced `.gbk` clusters anytime, auto-split large cohorts, and inspect 5-class mineral calls (`Magnetite` / `Greigite` / `Both` / `Putative_Greigite` / `Unknown`) and quality flags (`Contig_Edge`, `Multi_Contig`, `Spans_Origin`).
- **One-step Prokka-free pipeline** (v1.0): native [Pyrodigal](https://github.com/althonos/pyrodigal) gene prediction + in-memory [PyHMMER](https://github.com/althonos/pyhmmer) search across GenBank (`.gbk`/`.gbff`), nucleotide FASTA (`.fasta`/`.fna`/`.fa`), and protein FASTA (`.faa`), including `.gz`, with full provenance in `magcluster.log`. See [CHANGELOG.md](https://github.com/RunJiaJi/MagCluster/blob/main/CHANGELOG.md).


---

## Installation

MagCluster requires Python 3.10 or newer.

### Option A: pip (PyPI)

```bash
pip install magcluster
```

### Option B: conda / mamba (Bioconda)

```bash
conda create -n magcluster -c conda-forge -c bioconda magcluster
conda activate magcluster
```

To add it to an existing environment: `conda install -c conda-forge -c bioconda magcluster`.
List `conda-forge` before `bioconda` as shown. If your conda is configured with strict channel priority, `conda install -c bioconda magcluster` alone can fail to solve.

### Option C: development version from GitHub

```bash
pip install git+https://github.com/RunJiaJi/MagCluster.git
# or, from a local clone:
git clone https://github.com/RunJiaJi/MagCluster.git
cd MagCluster
pip install -e ".[dev]"
```

Verify the installation:
```bash
magcluster --version
magcluster run --help      # -h works too
```

---

## Quick Start

### 1. Annotated GenBank file (`.gbff` / `.gbk`)
```bash
magcluster run genome.gbff -o results/
```

### 2. Unannotated FASTA contigs (`.fasta` / `.fna` / `.fa`)
MagCluster automatically predicts genes and uses all CPU cores by default:
```bash
magcluster run contigs.fasta -o results/ -t 8
```

### 3. Multiple genomes in a folder
```bash
magcluster run genomes_dir/ -o results/
```

### 4. Protein FASTA (`.faa` / `.pep`)
Prodigal-style headers (`>id # start # end # strand # ...`) keep the genomic coordinates, so clusters are detected and plotted. If your input contains protein sequences without coordinates, MagCluster will annotate magnetosome proteins and output TSV table and FASTA files without plotting the gene cluster:
```bash
magcluster run proteins.faa -o results/
```

### 5. High-throughput screening + standalone Clinker plotting
```bash
# Step 1: fast screening on hundreds of genomes without plotting
magcluster run genomes_dir/ -o results/ --no-plot -t 16

# Step 2: plot all or selected MGC slices anytime with `magcluster clinker`
magcluster clinker results/ -o plots/
```

### 6. Overwrite an existing output folder
```bash
magcluster run genome.gbff -o results/ --force
```

---

## Commands & Options

### `magcluster run`

```bash
magcluster run [OPTIONS] INPUTS...
```

`INPUTS` can be files or folders. In a folder, only files with a genome extension are used (`.gbk`, `.gbff`, `.gbf`, `.gb`, `.fa`, `.fasta`, `.fna`, `.fsa`, `.fsa_nt`, `.faa`, `.pep`, each optionally `.gz`). Other non-hidden files (e.g. `README.txt`) are skipped with a warning, and hidden files (starting with `.`) are skipped silently. A file given explicitly is used even without an extension; its format is detected from the first line. GFF3 files are not supported because they contain no sequences. Use the matching GenBank/GBFF, FASTA or Prodigal `.faa` file instead.

| Option | Aliases | Default | Description |
| :--- | :--- | :--- | :--- |
| `--outdir` | `-o` | `magcluster_results` | Output directory (must not be an existing file) |
| `--force` | `-f` | `False` | Allow a non-empty output directory. Outputs of a previous MagCluster run there (`mgc_summary.tsv`, per-genome tables, FASTA, `MGC_align*.html`, `MGC_align_batches.tsv`, `clusters_gbk/`, `figures/`, `magcluster*.log`) are deleted first; other files are kept |
| `--threads` | `-t` | `0` | Number of CPU threads (`0` = all available cores; values above the available cores are capped) |
| `--evalue` | `-e` | `1e-5` | Full-sequence HMM search E-value cutoff (≥ 0) |
| `--score` | `-s` | per-profile `GA (seq/dom)` | Minimum HMM bit score. If omitted, each profile's calibrated `(ga_seq, ga_dom)` from `rules.yaml` / `magnetosome.hmm` is used. An explicit value replaces it globally for every profile (and disables `ga_dom`) |
| `--min-hmm-cov` | | `0.5` | Minimum fraction of the HMM profile covered by passing domain(s) (`0.0–1.0`) |
| `--min-seq-cov` | | `0.4` | Minimum fraction of the target protein covered by passing domain(s) (`0.0–1.0`; non-greigite `*_Nter`/`*_Cter` relax to `<= 0.25`; `0` disables) |
| `--search-space-z` | | `4000` | Fixed equivalent proteome search space (`Z` / `domZ`) for slice-invariant E-values (`0` = dynamic input gene count) |
| `--dom-ievalue` | | `1e-3` | Maximum per-domain independent E-value (`i-Evalue`) required to accept a domain and count it toward coverage |
| `--max-bias-ratio` | | `0.5` | Maximum composition-bias fraction `bias / (score + bias)` for profiles with `M >= 120` (short profiles `M < 120` relax to `>= 0.70`; `1.0` disables) |
| `--no-context-rescue` | | `False` | Disable synteny-aware rescue of sub-GA magnetosome hits inside GA-anchored MGCs (strict per-profile GA only) |
| `--max-gap` | | `5` | Maximum non-magnetosome genes allowed between hits in a cluster (≥ 0). Hits must also be ≤ 25 kb apart (fixed) |
| `--threshold` | `-th`, `--min-families` | `3` | Minimum number of distinct magnetosome families (any non-Feo family) required to call an MGC (≥ 1) |
| `--flank` | `-un`, `--unmag-num` | `3` | Number of non-magnetosome flanking genes to keep on each side (≥ 0) |
| `--meta / --single` | | Auto | Force metagenome or single-genome mode for gene prediction. Auto uses meta mode for inputs < 100 kb or with > 200 contigs all < 20 kb. `--single` falls back to meta mode (with a warning) when there is too little sequence (< 20 kb) to train. Ignored for inputs that already contain CDS/proteins |
| `--identity` | `-i` | `0.3` | Minimum sequence identity cutoff for Clinker alignments (0.0–1.0) |
| `--batch-size` | `-b` | `50` | Maximum number of MGC clusters plotted per Clinker HTML file in input order (`0` = plot all clusters in a single `MGC_align.html`) |
| `--clinker-opts` | | `None` | Extra arguments passed to Clinker (e.g. `"-na -ufo"`). Relative output paths such as `-mo matrix.tsv` are written inside the output directory |
| `--clinker-help` | | | Show available Clinker options guide and exit |
| `--static-plot` | | `False` | Also generate static SVG figures in `figures/` |
| `--no-plot` | | `False` | Skip Clinker visualization (tables and GenBank slices only) |
| `--log` | | `<outdir>/magcluster.log` | Write the run log to another file |
| `--help` | `-h` | | Show help and exit |

Global options: `magcluster --version` (`-v`) and `magcluster --help` (`-h`).

Genome IDs (used in output file names and `mgc_summary.tsv`) are taken from the input file name minus `.gz` and the genome extension, e.g. `GCF_000513295.1.fna` → `GCF_000513295.1` and `strainX.v1.fna` → `strainX.v1`. Spaces and special characters are replaced by `_` (e.g. `my strain.fna` → `my_strain`). If two inputs give the same ID (e.g. NCBI Datasets' `genomic.gbff`), the later one gets a suffix (`genomic_2`) and a warning is printed. The same input file listed twice is used once.

Exit status: `0` on success. `1` if no inputs were found, any input could not be read, Clinker or `--static-plot` failed, or the output directory cannot be used. Results of the other genomes are still written. `2` for invalid command-line options.

### `magcluster clinker`

Generate interactive Clinker gene cluster comparison HTML figures directly from sliced MGC GenBank files (`clusters_gbk/*.gbk`) or external GenBank loci, without re-running gene prediction or HMM search:

```bash
magcluster clinker [OPTIONS] [INPUTS]...
```

`INPUTS` can be individual `.gbk`/`.gbff` files (including `.gz`), a `clusters_gbk/` directory, or a `magcluster run` results directory (its `clusters_gbk/` subfolder is detected automatically). MagCluster's 8-family color palette and domain labels are restored from embedded GenBank `/note` metadata; external GenBank files are annotated automatically with the built-in 98 magnetosome HMMs.

| Option | Aliases | Default | Description |
| :--- | :--- | :--- | :--- |
| `--outdir` | `-o`, `--output` | `clinker_results` | Output directory (writes `MGC_align.html` or `MGC_align_batch*.html`), or a specific `.html` file path (e.g. `-o custom.html`) |
| `--list` | `-l` | `None` | Plain-text file listing `.gbk` paths, file names, or cluster/genome IDs (one per line) in the exact top-to-bottom plotting order |
| `--batch-size` | `-b` | `50` | Maximum number of clusters per Clinker HTML file in input order (`0` = plot all clusters in a single HTML) |
| `--identity` | `-i` | `0.3` | Minimum sequence identity cutoff for Clinker alignments (0.0–1.0) |
| `--threads` | `-t` | `0` | Number of CPU threads (`0` = all available cores) |
| `--clinker-opts` | | `None` | Extra arguments passed to Clinker (e.g. `"-na -ufo"`) |
| `--clinker-help` | | | Show available Clinker options guide and exit |
| `--force` | `-f` | `False` | Overwrite existing Clinker HTML output file(s) (never deletes TSV/FASTA/GBK files) |
| `--log` | | `<outdir>/magcluster_clinker.log` (omitted when `-o` is `.html`) | Write the Clinker run log to a specific file |
| `--help` | `-h` | | Show help and exit |

Examples:
```bash
# Plot all MGC slices from a previous `magcluster run --no-plot` output directory:
magcluster clinker results/ -o results/

# Compare specific GenBank files into a single named HTML:
magcluster clinker AMB-1_MGC.gbk MSR-1_MGC.gbk -o amb1_vs_msr1.html

# Plot a selected subset in exact custom order (e.g. matching a phylogenetic tree):
magcluster clinker results/ -l tree_order.txt -o tree_mgc.html --clinker-opts "-ufo"
```

### `magcluster db`

View the built-in reference database, the 10 core defining families, and all 98 HMM profiles with reference sequence counts, median lengths, and calibrated `GA (seq/dom)` cutoffs:

```bash
magcluster db
```

---

## Output Files

Running `magcluster run <inputs> -o results/` produces:

```text
results/
├── mgc_summary.tsv                     # Cohort summary table (1 row per input genome)
├── {genome}_mgc_genes.tsv              # Table of all identified magnetosome gene hits (clustered + unclustered)
├── {genome}_magnetosome_proteins.faa   # Extracted magnetosome protein sequences
├── MGC_align.html                      # Interactive gene cluster map (or MGC_align_batch01.html, ... when >50 MGCs)
├── MGC_align_batches.tsv               # Batch membership index (only when >1 Clinker HTML batch is generated)
├── magcluster.log                      # Run log (see below)
├── clusters_gbk/                       # Sliced GenBank file for each cluster
│   └── {cluster_id}.gbk
└── figures/                            # Only with --static-plot
    └── {cluster_id}.svg                # Static cluster map (pyGenomeViz)
```

Genomes without any magnetosome hit produce no per-genome table or FASTA file, while genomes with only isolated homologs (`unclustered`, `status = no_MGC` in `mgc_summary.tsv`) still write `{genome}_mgc_genes.tsv` and `{genome}_magnetosome_proteins.faa` so scattered hits are not lost. Every input genome is recorded in `mgc_summary.tsv` and `magcluster.log`.

### 0. Cohort summary (`mgc_summary.tsv`)

One row per input genome, making it easy to filter MGC-positive genomes, mineral types, and `.gbk` paths across large batches:

| Column | Meaning |
| :--- | :--- |
| `genome`, `input_file` | Sanitized genome ID and original file name |
| `status` | `MGC_detected`, `no_MGC`, `no_coordinates`, `no_genes`, or `failed` |
| `n_genes`, `n_hits`, `n_clustered_hits` | Total CDSs, total HMM hits, and hits inside the MGC |
| `cluster_id`, `n_subclusters`, `coordinates` | MGC identifier, number of syntenic slices, and genomic coordinates |
| `n_distinct_families`, `families` | Count and sorted list of distinct non-Feo magnetosome families in the MGC |
| `mineral_type`, `flags` | `Magnetite` / `Greigite` / `Both` / `Putative_Greigite` / `Unknown`, and quality flags (`Contig_Edge` or `Contig_Edge(loc1;loc3)`, `Multi_Contig`, `Spans_Origin`) |
| `gbk_file` | Relative path to the sliced GenBank file (`clusters_gbk/{cluster_id}.gbk`) |

### 1. Gene table (`{genome}_mgc_genes.tsv`)

| Column | Meaning |
| :--- | :--- |
| `cluster_id` | `MGC` for clustered genes, or `unclustered` for isolated genes |
| `gene_id` | Locus tag or predicted gene identifier (e.g. `gene_00405`) |
| `contig` | Contig or scaffold name |
| `start`, `end` | Gene coordinates (1-based) |
| `strand` | Strand (`+` or `-`) |
| `profile` | Best matching HMM profile (e.g. `MamE_full`, `MamE_Cter`, `MamQ_greigite`) |
| `parent_family` | Family name (e.g. `MamE`, `MamQ`) |
| `role` | `core`, `accessory`, or `iron_context` |
| `score`, `evalue` | HMM match score and E-value |
| `hmm_cov`, `seq_cov` | Fraction (`0.00–1.00`) of the HMM model and target protein sequence covered by passing domain(s) |
| `dom_ievalue`, `bias` | Best passing domain independent E-value (`i-Evalue`) and HMMER composition-bias score |
| `tier` | `strict` (passes per-profile `GA_seq` & `GA_dom`, or explicit `-s`) or `context_rescued` (sub-GA hit syntenically rescued inside a GA-anchored MGC) |

### 2. Protein sequences (`{genome}_magnetosome_proteins.faa`)

Amino acid sequences of all magnetosome proteins found in that genome, with concise header metadata:
```text
>gene_00405 cluster=MGC family=MamK profile=MamK score=448.8 evalue=2.40e-135
MSEGEGQAKNRL...
```

### 3. Interactive visualization (`MGC_align.html`)

Open this file in your webbrowser:

- **Gene labels**: Arrows show specific domain annotations like `MamE_Cter`, `MamE_Nter`, and `MamQ_greigite`.
- **Family colors**:
  - Red: `mam` family
  - Yellow: `mms` family
  - Green: `mad` family
  - Blue: `man` family
  - Gold: `feo` family
  - Purple: `mae` family
  - Teal: `maq` family
  - Pink: `mca` family
  - Grey: Other neighboring non-magnetosome genes
- **Customizable**: Drag genes, change colors, re-align, and export publication-ready **SVG** figures directly from the browser.

### 4. Run log (`magcluster.log`)

A plain-text log of the run, overwritten on each run into the same folder (e.g. with `--force`). It contains:

- the start and end time, MagCluster, Python and dependency versions;
- the full command line and every effective parameter;
- the genome ID assigned to each input file;
- per-genome progress, timings and results (genes, hits, MGC coordinates, subclusters with their families, mineral type);
- all warnings and errors, including skipped files.

Use `--log FILE` to write it somewhere else.

### 5. Static figures (`figures/{cluster_id}.svg`)

Written with `--static-plot`: one SVG per MGC (one track per subcluster), drawn with pyGenomeViz.

---

## Helpful Tips

### Faster Clinker plotting & HTML size on large datasets
With pairwise sequence alignments enabled (the default), Clinker stores gene-to-gene alignment links for all cluster pairs, so HTML file size grows roughly quadratically (`O(N^2)`) with the number of homologous clusters per batch—especially when comparing closely related strains that share 50+ conserved genes. While `--batch-size 50` (default) keeps diverse datasets manageable (and writes `MGC_align_batches.tsv` when multiple batches are created), you can make large or closely related comparisons much lighter with `--batch-size` and `--clinker-opts`:

```bash
# Use smaller batches (e.g. 20 clusters per HTML) for closely related strain sets:
magcluster clinker results/ -o plots/ -b 20

# Skip pairwise sequence alignment (reduces HTML size ~10x and runs in <1s):
magcluster run *.gbff -o results/ --clinker-opts "-na"

# Keep the original file order instead of automatic reordering:
magcluster run *.gbff -o results/ --clinker-opts "-ufo"

# Both:
magcluster run *.gbff -o results/ --clinker-opts "-na -ufo"
```

To see all Clinker visualization options, run:
```bash
magcluster run --clinker-help
# or
magcluster clinker --clinker-help
```

---

## How an MGC is called

1. Magnetosome HMM hits on the same contig are grouped when at most `--max-gap` (default 5) non-magnetosome genes and at most 25 kb separate consecutive hits. Feo (iron-transport) hits do not start or extend a group.
2. A group is kept if it contains at least `--threshold` (default 3) distinct magnetosome families. **Any non-Feo family counts** (core Mam families as well as accessory families such as Mad, Mms, Man, Mae, Maq, Mca). Feo families never count.
3. Each kept group is extended by `--flank` (default 3) genes on each side (stopping at gaps > 25 kb); adjacent or overlapping flanking slices within 25 kb are merged into one subcluster without pulling distant unclustered hits into MGC membership. All kept groups of one genome are reported together as one MGC (`{genome}_MGC`) with one subcluster (`loc1`, `loc2`, …) per slice.
4. On a complete circular replicon (GenBank `circular` topology, or a FASTA header indicating "complete genome", "complete sequence", `circular=true`/`is_circular=true`, or `circular`, excluding `linear`, `partial`, `non-circular`, and `circular=false`), an MGC whose boundary subclusters bridge across the 0 bp origin within 25 kb is reported with `start > end`, marked "(spans origin)", and flagged `Spans_Origin` (splitting 2+2 across the origin within `--max-gap` and 25 kb is also rescued).
5. **Quality flags**:
   - `Contig_Edge` (or `Contig_Edge(loc2)` / `Contig_Edge(loc1;loc3)` when an MGC has multiple subclusters): set strictly when a clustered magnetosome protein sits directly at the first or last gene of a **linear** contig (independent of `--flank`; never set on complete circular replicons).
   - `Multi_Contig`: set when an MGC's subclusters span more than one contig.
6. **Mineral type prediction (`mineral_type`)**: evaluated from deduplicated distinct families in the MGC—greigite-associated families (`G`, `Desulfo_greigite` profiles including `MamT_greigite`), non-greigite core families excluding shared `MamK` and single split-gene halves (`M`), regular + `_greigite` core dual-copy co-occurrence, magnetite-specific core families (`MamL` / `MamM`), and total non-greigite core families (`M_all`):
   - `Both`: `G ≥ 3` and ((core dual-copy co-occurrence with `M ≥ 2`) or (`MamL`/`MamM` present with `M ≥ 3`))
   - `Greigite`: `G ≥ 3` (otherwise)
   - `Magnetite`: (`G = 0` and `M_all ≥ 3`) or (`1 ≤ G ≤ 2` and `M ≥ 3`)
   - `Putative_Greigite`: `1 ≤ G ≤ 2` and `M < 3`
   - `Unknown`: `G = 0` and `M_all < 3` (insufficient core mineral evidence)

The 10 core defining families shown by `magcluster db` are:

`MamA`, `MamB`, `MamE`, `MamI`, `MamK`, `MamL`, `MamM`, `MamO`, `MamP`, `MamQ`

They are listed for reference; MGC calling does not require them.

---

## Citation

If you use MagCluster, please cite:

> Runjia Ji, Wensi Zhang, Yongxin Pan, and Wei Lin. (2022).  
> **MagCluster: a Tool for Identification, Annotation, and Visualization of Magnetosome Gene Clusters.**  
> *Microbiology Resource Announcements*, 11:e01031-21.  
> [https://doi.org/10.1128/mra.01031-21](https://doi.org/10.1128/mra.01031-21)

Dependencies used by MagCluster:
- **Pyrodigal**: [doi:10.21105/joss.04296](https://doi.org/10.21105/joss.04296)
- **PyHMMER**: [doi:10.1093/bioinformatics/btad214](https://doi.org/10.1093/bioinformatics/btad214)
- **Clinker**: [doi:10.1093/bioinformatics/btab007](https://doi.org/10.1093/bioinformatics/btab007)

---

## Contact

Questions or suggestions? Feel free to reach out:
- **GitHub Issues**: [Open an issue](https://github.com/RunJiaJi/MagCluster/issues)
- **Email**: Runjia Ji (`jirunjia@gmail.com`) or Wei Lin (`weilin@mail.iggcas.ac.cn`)
