"""Command-line interface for MagCluster using Typer and Rich."""

import logging
import os
import platform
import shlex
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import typer
from rich.markup import escape
from rich.table import Table
from . import __version__
from .core.cluster import ClusterEngine
from .core.parser import (
    InputFormatError,
    genome_name_from_path,
    is_genome_file,
    parse_input,
    sanitize_genome_name,
)
from .core.predict import GenePredictor
from .core.scoring import ClusterScorer
from .core.search import (
    DEFAULT_DOM_IEVALUE_CUTOFF,
    DEFAULT_HMM_COV_CUTOFF,
    DEFAULT_MAX_BIAS_RATIO,
    DEFAULT_SCORE_CUTOFF,
    DEFAULT_SEARCH_SPACE_Z,
    DEFAULT_SEQ_COV_CUTOFF,
    MagnetosomeSearcher,
)
from .data import get_hmm_path, load_rules
from .utils.io import (
    GenomeSummaryRow,
    export_genome_magnetosome_fasta,
    write_cohort_summary_table,
    write_genome_cluster_tables,
)
from .utils.logger import attach_log_file, console, detach_log_file, detail, say
from .viz.clinker_export import (
    DEFAULT_CLINKER_BATCH_SIZE,
    LARGE_HTML_MB_THRESHOLD,
    ClinkerError,
    batch_index_path,
    export_cluster_to_genbank,
    parse_clinker_opts,
    run_clinker_batches,
)

HELP_TEXT = f"MagCluster (v{__version__}): Magnetosome Gene Cluster (MGC) identification & visualization."

EPILOG_TEXT = """
Examples:
  # Run full MGC pipeline on a single GenBank/GBFF genome:
  $ magcluster run genome.gbff -o results/

  # Run MGC screening on a folder of genomes without Clinker plotting:
  $ magcluster run genomes_dir/ -o results/ --no-plot -t 8

  # Run standalone Clinker visualization on sliced MGC GenBank files:
  $ magcluster clinker results/clusters_gbk/ -o plots/

  # Inspect built-in Magnetosome HMM database and reference family summary:
  $ magcluster db
"""

CONTEXT_SETTINGS = {"help_option_names": ["-h", "--help"]}

app = typer.Typer(
    name="magcluster",
    help=HELP_TEXT,
    epilog=EPILOG_TEXT,
    options_metavar="",
    add_completion=False,
    no_args_is_help=True,
    context_settings=CONTEXT_SETTINGS,
)

def version_callback(value: bool):
    if value:
        console.print(f"[bold cyan]MagCluster[/bold cyan] version [bold green]{__version__}[/bold green]")
        raise typer.Exit()

def show_clinker_help():
    """Display Clinker options guide for use with --clinker-opts."""
    console.print("[bold cyan]=== Clinker Options Guide (for use with --clinker-opts) ===[/bold cyan]\n")

    table = Table(title="Recommended Clinker Options for MagCluster", show_header=True)
    table.add_column("Option", style="bold green")
    table.add_column("Description", style="white")
    table.add_column("Example Usage in MagCluster", style="cyan")

    table.add_row(
        "-na, --no_align",
        "Do not align clusters (only plot gene tracks, fast & clean).",
        '--clinker-opts "-na"'
    )
    table.add_row(
        "-ufo, --use_file_order",
        "Display clusters in the exact order of input files (no tree reordering).",
        '--clinker-opts "-ufo"'
    )
    table.add_row(
        "-mo, --matrix_out <file>",
        "Save cluster similarity distance matrix to a file.",
        '--clinker-opts "-mo matrix.tsv"'
    )
    table.add_row(
        "-o, --output <file>",
        "Save pairwise protein alignment details to a file.",
        '--clinker-opts "-o alignments.tsv"'
    )
    table.add_row(
        "-asc, --all_subclusters",
        "Plot multiple subcluster loci of a genome on separate horizontal tracks.",
        '--clinker-opts "-asc"'
    )
    table.add_row(
        "-dc, --decimals <int>",
        "Number of decimal places in alignment scores \\[default: 2].",
        '--clinker-opts "-dc 4"'
    )
    console.print(table)

def clinker_help_callback(value: bool):
    if value:
        show_clinker_help()
        raise typer.Exit()

@app.callback()
def main_callback(
    version: Optional[bool] = typer.Option(
        None,
        "-v", "--version",
        help="Show MagCluster version and exit.",
        callback=version_callback,
        is_eager=True,
    )
):
    """MagCluster command-line entrypoint."""
    pass

# Output files and folders written by `magcluster run` (removed by --force before a re-run).
OWNED_FILE_PATTERNS = [
    "*_mgc_genes.tsv",
    "*_magnetosome_proteins.faa",
    "mgc_summary.tsv",
    "MGC_align.html",
    "MGC_align_batch*.html",
    "MGC_align_batches.tsv",
    "magcluster.log",
    "magcluster_clinker.log",
]
OWNED_DIRS = {"clusters_gbk": ["*.gbk"], "figures": ["*.svg"]}
MAX_CONSOLE_FILE_LIST = 10

LOG_DEPENDENCIES = [
    "biopython", "pyrodigal", "pyhmmer", "pyyaml", "typer", "click", "rich",
    "pygenomeviz", "matplotlib", "clinker", "numpy",
]


def _fail(msg: str, code: int = 1):
    console.print(f"[bold red]Error:[/bold red] {msg}")
    raise typer.Exit(code=code)


def _available_cpus() -> int:
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _clean_owned_outputs(outdir: Path) -> List[Path]:
    """Delete outputs of a previous `magcluster run` in *outdir* (used by --force)."""
    removed: List[Path] = []
    for pattern in OWNED_FILE_PATTERNS:
        for p in outdir.glob(pattern):
            if p.is_file() or p.is_symlink():
                p.unlink()
                removed.append(p)
    for sub, patterns in OWNED_DIRS.items():
        d = outdir / sub
        if not d.is_dir():
            continue
        for pattern in patterns:
            for p in d.glob(pattern):
                if p.is_file() or p.is_symlink():
                    p.unlink()
                    removed.append(p)
        try:
            d.rmdir()  # only succeeds if nothing else (user files) is left inside
        except OSError:
            pass
    return removed


def _dependency_versions() -> Dict[str, str]:
    from importlib import metadata
    out = {}
    for name in LOG_DEPENDENCIES:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = "not installed"
    return out


def _collect_inputs(inputs: List[Path]) -> Tuple[List[Path], List[Tuple[Path, str]], List[Path]]:
    """Expand directories, keep genome files, drop duplicates.

    Returns (files, skipped[(path, reason)], duplicates).
    """
    candidates: List[Path] = []
    skipped: List[Tuple[Path, str]] = []
    for inp in inputs:
        if inp.is_dir():
            for p in sorted(inp.iterdir(), key=lambda x: x.name):
                if p.name.startswith("."):
                    continue
                if not p.is_file():
                    continue
                if is_genome_file(p):
                    candidates.append(p)
                else:
                    skipped.append((p, "not a recognised genome file extension"))
        else:
            candidates.append(inp)

    files: List[Path] = []
    duplicates: List[Path] = []
    seen = set()
    for p in candidates:
        key = p.resolve()
        if key in seen:
            duplicates.append(p)
            continue
        seen.add(key)
        files.append(p)
    return files, skipped, duplicates


def _assign_genome_names(files: List[Path]) -> Tuple[List[str], List[str]]:
    """Unique, file-system safe genome IDs for *files*; returns (names, notices)."""
    names: List[str] = []
    notices: List[str] = []
    used: Dict[str, Path] = {}
    for p in files:
        raw = genome_name_from_path(p)
        safe = sanitize_genome_name(raw)
        if safe != raw:
            notices.append(
                f"Genome name '{raw}' contains spaces or special characters; using '{safe}' "
                f"(input: {p})."
            )
        name = safe
        n = 2
        while name.lower() in used:  # case-insensitive: output files must not collide on macOS/Windows
            name = f"{safe}_{n}"
            n += 1
        if name != safe:
            notices.append(
                f"Genome name '{safe}' is already used by {used[safe.lower()]}; "
                f"{p} will be reported as '{name}'."
            )
        used[name.lower()] = p
        names.append(name)
    return names, notices


@app.command(
    name="run",
    context_settings=CONTEXT_SETTINGS,
    options_metavar="[OPTIONS]",
    epilog="""
Examples:
  # Analyze a single GenBank/GBFF genome:
  $ magcluster run genome.gbff -o results/

  # Analyze FASTA contigs with 8 CPU threads:
  $ magcluster run contigs.fasta -o results/ -t 8

  # Batch process genomes in a directory:
  $ magcluster run genomes_dir/ -o results/

  # Pass custom options to Clinker (e.g. skip pairwise alignments or keep file order):
  $ magcluster run *.gbff -o results/ --clinker-opts "-na -ufo"

  # Force overwrite when output directory already exists:
  $ magcluster run *.gbff -o results/ --force

  # View available Clinker visualization options:
  $ magcluster run --clinker-help
"""
)
def run_pipeline(
    inputs: List[Path] = typer.Argument(
        ...,
        help="Input genome files (FASTA, GenBank/GBFF, FAA; optionally .gz) or directories.",
        exists=True
    ),
    outdir: Path = typer.Option(
        Path("magcluster_results"),
        "-o", "--outdir",
        help="Output directory."
    ),
    threads: int = typer.Option(
        0,
        "-t", "--threads",
        min=0,
        help="Number of CPU threads (0 = all available cores)."
    ),
    evalue: float = typer.Option(
        1e-5,
        "-e", "--evalue",
        min=0.0,
        help="HMM search E-value cutoff."
    ),
    score: Optional[float] = typer.Option(
        None,
        "-s", "--score",
        show_default=False,
        help="Minimum HMM bit score, applied to all profiles. If omitted, the per-profile "
             "trusted cutoffs from rules.yaml are used (25.0 for all built-in profiles).  "
             "\\[default: per-profile cutoff (25.0)]"
    ),
    min_hmm_cov: float = typer.Option(
        DEFAULT_HMM_COV_CUTOFF,
        "--min-hmm-cov",
        min=0.0, max=1.0,
        help="Minimum fraction of the HMM profile covered by the alignment (0-1)."
    ),
    min_seq_cov: float = typer.Option(
        DEFAULT_SEQ_COV_CUTOFF,
        "--min-seq-cov",
        min=0.0, max=1.0,
        help="Minimum fraction of the target protein covered by the alignment (0-1; split *_Nter/*_Cter relax to <=0.25; 0 disables)."
    ),
    search_space_z: int = typer.Option(
        DEFAULT_SEARCH_SPACE_Z,
        "--search-space-z",
        min=0,
        help="Fixed equivalent proteome search space (Z / domZ) for slice-invariant HMM E-values (0 = dynamic input gene count)."
    ),
    dom_ievalue: float = typer.Option(
        DEFAULT_DOM_IEVALUE_CUTOFF,
        "--dom-ievalue",
        min=0.0,
        help="Maximum per-domain independent E-value (i-Evalue) required to accept a domain and count it toward coverage."
    ),
    max_bias_ratio: float = typer.Option(
        DEFAULT_MAX_BIAS_RATIO,
        "--max-bias-ratio",
        min=0.0, max=1.0,
        help="Maximum composition-bias fraction bias/(score+bias) for profiles with M >= 120 (short profiles relax to >=0.70; 1.0 disables)."
    ),
    no_context_rescue: bool = typer.Option(
        False,
        "--no-context-rescue",
        help="Disable synteny-aware rescue of sub-GA magnetosome hits inside GA-anchored MGCs (strict per-profile GA only)."
    ),
    max_gap: int = typer.Option(
        5,
        "--max-gap",
        min=0,
        help="Maximum intergenic non-MGC genes allowed between cluster hits."
    ),
    threshold: int = typer.Option(
        3,
        "-th", "--threshold", "--min-families",
        min=1,
        help="Minimum number of distinct magnetosome families (any non-Feo family) required to define an MGC."
    ),
    flank: int = typer.Option(
        3,
        "-un", "--unmag-num", "--flank",
        min=0,
        help="Number of flanking non-MGC genes to reserve on each side of cluster."
    ),
    meta: Optional[bool] = typer.Option(
        None,
        "--meta/--single",
        help="Force metagenome mode vs single-genome mode in Pyrodigal (default: automatic)."
    ),
    identity: float = typer.Option(
        0.3,
        "-i", "--identity",
        min=0.0, max=1.0,
        help="Minimum alignment sequence identity for Clinker (0-1)."
    ),
    batch_size: int = typer.Option(
        DEFAULT_CLINKER_BATCH_SIZE,
        "-b", "--batch-size",
        min=0,
        help="Maximum number of MGC clusters plotted per Clinker HTML file (0 = all clusters in one HTML)."
    ),
    clinker_opts: Optional[str] = typer.Option(
        None,
        "--clinker-opts",
        help="Additional options passed directly to clinker (e.g. '--clinker-opts \"-na -ufo\"'). "
             "Relative output paths (e.g. -mo matrix.tsv) are written inside the output directory. "
             "Tip: use '--clinker-help' to see available clinker options."
    ),
    clinker_help: Optional[bool] = typer.Option(
        None,
        "--clinker-help",
        help="Display help and available options for Clinker, then exit.",
        callback=clinker_help_callback,
        is_eager=True,
    ),
    static_plot: bool = typer.Option(
        False,
        "--static-plot",
        help="Also render static vector figures (SVG) with pyGenomeViz into <outdir>/figures/."
    ),
    no_plot: bool = typer.Option(
        False,
        "--no-plot",
        help="Skip Clinker alignment and visualization."
    ),
    force: bool = typer.Option(
        False,
        "-f", "--force",
        help="Overwrite if the output directory already exists and is not empty "
             "(outputs of a previous run there are removed first)."
    ),
    log_path: Optional[Path] = typer.Option(
        None,
        "--log",
        dir_okay=False,
        help="Write the run log to this file instead of <outdir>/magcluster.log."
    ),
):
    """Run full pipeline: Predict -> Search -> Cluster -> Score Mineral -> Visualize with Clinker."""
    start_time = time.time()

    # --- Validate options that Typer cannot check by itself ------------------
    if max_bias_ratio <= 0.0:
        raise typer.BadParameter("must be > 0.0 (use 1.0 to disable)", param_hint="'--max-bias-ratio'")
    try:
        parse_clinker_opts(clinker_opts)
    except ValueError as e:
        raise typer.BadParameter(str(e), param_hint="'--clinker-opts'")

    console.print(f"[bold cyan]=== MagCluster v{__version__} Execution ===[/bold cyan]")
    console.print(f"[dim]Output directory: {escape(str(outdir.resolve()))}[/dim]\n")

    # --- Collect inputs ------------------------------------------------------
    expanded_files, skipped_files, duplicate_files = _collect_inputs(inputs)

    if not expanded_files:
        for p, reason in skipped_files:
            console.print(f"[yellow]! Skipped {escape(str(p))}: {reason}.[/yellow]")
        console.print("[bold red]No input files found![/bold red]")
        raise typer.Exit(code=1)

    # --- Output directory ----------------------------------------------------
    if outdir.exists() and not outdir.is_dir():
        _fail(f"Output path '[bold]{escape(str(outdir))}[/bold]' exists and is not a directory. "
              f"Please choose a directory with -o/--outdir.")
    removed: List[Path] = []
    if outdir.exists() and any(p for p in outdir.iterdir() if not p.name.startswith(".")):
        if not force:
            console.print(
                f"[bold red]Error:[/bold red] Output directory '[bold]{escape(str(outdir))}[/bold]' already exists and is not empty.\n"
                f"Please specify a different directory or use [bold cyan]--force[/bold cyan] (or [bold cyan]-f[/bold cyan]) to overwrite."
            )
            raise typer.Exit(code=1)
        removed = _clean_owned_outputs(outdir)

    console.print(f"Discovered [bold]{len(expanded_files)}[/bold] input file(s).")
    try:
        outdir.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        _fail(f"cannot create output directory '{escape(str(outdir))}': {e.strerror or e}")

    log_file = log_path if log_path is not None else outdir / "magcluster.log"
    try:
        log_handler = attach_log_file(log_file)
    except OSError as e:
        _fail(f"cannot write log file '{escape(str(log_file))}': {e.strerror or e}")

    try:
        exit_code = _run_genomes(
            start_time=start_time, inputs=inputs, expanded_files=expanded_files,
            skipped_files=skipped_files, duplicate_files=duplicate_files, removed=removed,
            outdir=outdir, log_file=log_file, threads=threads, evalue=evalue, score=score,
            min_hmm_cov=min_hmm_cov, min_seq_cov=min_seq_cov, search_space_z=search_space_z,
            dom_ievalue=dom_ievalue, max_bias_ratio=max_bias_ratio,
            no_context_rescue=no_context_rescue, max_gap=max_gap, threshold=threshold,
            flank=flank, meta=meta, identity=identity, batch_size=batch_size,
            clinker_opts=clinker_opts, static_plot=static_plot, no_plot=no_plot, force=force,
        )
    except BaseException as e:
        if not isinstance(e, (typer.Exit, SystemExit)):
            detail("Run aborted:\n" + traceback.format_exc(), logging.ERROR)
        raise
    finally:
        detach_log_file(log_handler)
    if exit_code:
        raise typer.Exit(code=exit_code)


def _run_genomes(
    *, start_time, inputs, expanded_files, skipped_files, duplicate_files, removed,
    outdir, log_file, threads, evalue, score, min_hmm_cov, min_seq_cov, search_space_z, dom_ievalue,
    max_bias_ratio, no_context_rescue, max_gap, threshold, flank, meta,
    identity, batch_size, clinker_opts, static_plot, no_plot, force,
) -> int:
    """Body of `magcluster run` after the output directory and log are ready."""
    # --- Run-log header (file only) ------------------------------------------
    detail(f"MagCluster v{__version__} run log")
    detail(f"Started: {datetime.now().astimezone().isoformat(timespec='seconds')}")
    detail(f"Command: {Path(sys.argv[0]).name} {shlex.join(sys.argv[1:])}")
    detail(f"Working directory: {Path.cwd()}")
    detail(f"Python: {platform.python_version()} ({sys.executable}) on {platform.platform()}")
    detail("Dependencies: " + ", ".join(f"{k} {v}" for k, v in _dependency_versions().items()))

    available = _available_cpus()
    eff_threads = available if threads == 0 else min(threads, available)
    detail("Effective parameters:")
    params = [
        ("inputs", ", ".join(str(p) for p in inputs)),
        ("outdir", str(outdir.resolve())),
        ("log", str(Path(log_file).resolve())),
        ("threads", f"{eff_threads} (0 = all {available} available cores)" if threads == 0 else str(eff_threads)),
        ("evalue", f"{evalue:g}"),
        ("score", f"{score:g} (explicit, applied to all profiles)" if score is not None
                  else f"per-profile calibrated GA (seq/dom) from rules.yaml (fallback {DEFAULT_SCORE_CUTOFF:g})"),
        ("min_hmm_cov", f"{min_hmm_cov:g}"),
        ("min_seq_cov", f"{min_seq_cov:g}" + (" (split *_Nter/*_Cter <=0.25)" if min_seq_cov > 0 else " (disabled)")),
        ("search_space_z", f"{search_space_z} (fixed Z/domZ)" if search_space_z > 0 else "0 (dynamic input gene count)"),
        ("dom_ievalue", f"{dom_ievalue:g}"),
        ("max_bias_ratio", f"{max_bias_ratio:g}" + (" (disabled)" if max_bias_ratio >= 1.0 else " (short M<120 relaxed to >=0.70)")),
        ("context_rescue", "disabled (--no-context-rescue)" if no_context_rescue else ("disabled (explicit --score)" if score is not None else "enabled (GA-anchored MGC synteny rescue)")),
        ("max_gap", str(max_gap)),
        ("max_distance_bp", "25000 (fixed)"),
        ("threshold (min distinct non-Feo families)", str(threshold)),
        ("flank (unmag-num)", str(flank)),
        ("gene prediction mode", "automatic" if meta is None else ("meta" if meta else "single")),
        ("identity (clinker)", f"{identity:g}"),
        ("batch_size (clinker)", f"{batch_size} (0 = single HTML)" if batch_size == 0 else str(batch_size)),
        ("clinker_opts", clinker_opts or "-"),
        ("static_plot", str(static_plot)),
        ("no_plot", str(no_plot)),
        ("force", str(force)),
    ]
    for k, v in params:
        detail(f"  {k}: {v}")
    if removed:
        detail(f"--force: removed {len(removed)} output file(s) of a previous run: "
               + ", ".join(str(p.relative_to(outdir)) for p in removed))

    for p, reason in skipped_files:
        say(f"[yellow]! Skipped {escape(str(p))}: {reason}.[/yellow]", logging.WARNING)
    for p in duplicate_files:
        say(f"[yellow]! Skipped duplicate input {escape(str(p))} (already listed).[/yellow]", logging.WARNING)
    if threads > available:
        say(f"[yellow]! --threads {threads} exceeds the {available} available CPU cores; using {available}.[/yellow]",
            logging.WARNING)

    genome_names, name_notices = _assign_genome_names(expanded_files)
    for msg in name_notices:
        say(f"[yellow]! {escape(msg)}[/yellow]", logging.WARNING)
    detail("Inputs (genome ID <- file):")
    for gname, p in zip(genome_names, expanded_files):
        detail(f"  {gname} <- {p.resolve()}")

    # Initialize engines
    predictor = GenePredictor(meta=meta)
    searcher = MagnetosomeSearcher(
        evalue_cutoff=evalue,
        score_cutoff=score,
        hmm_cov_cutoff=min_hmm_cov,
        seq_cov_cutoff=min_seq_cov,
        search_space_z=search_space_z,
        dom_ievalue_cutoff=dom_ievalue,
        max_bias_ratio=max_bias_ratio,
        cpus=eff_threads,
    )
    clusterer = ClusterEngine(
        max_intergenic_genes=max_gap,
        min_distinct_families=threshold,
        flank_genes=flank
    )

    all_clusters = []
    hits_by_genome: Dict[str, Dict] = {}
    gbk_files: List[Path] = []
    written_tsvs: List[Path] = []
    written_faas: List[Path] = []
    failed: List[Tuple[Path, str]] = []
    summary_rows: List[str] = []
    cohort_rows: List[GenomeSummaryRow] = []
    gbk_dir = outdir / "clusters_gbk"

    n_files = len(expanded_files)
    for idx, (f_path, genome_name) in enumerate(zip(expanded_files, genome_names), 1):
        say(f"[{idx}/{n_files}] Processing [bold green]{escape(f_path.name)}[/bold green]...")
        t0 = time.time()
        try:
            status = _process_one_genome(
                f_path, genome_name, predictor, searcher, clusterer, threshold, meta, outdir,
                gbk_dir, all_clusters, hits_by_genome, gbk_files, written_tsvs,
                written_faas, cohort_rows, no_context_rescue=no_context_rescue,
            )
        except InputFormatError as e:
            status = f"FAILED: {e}"
            failed.append((f_path, str(e)))
            cohort_rows.append(GenomeSummaryRow(genome=genome_name, input_file=f_path.name, status="failed"))
            say(f"  [bold red]Error:[/bold red] cannot read {escape(f_path.name)}: {escape(str(e))}. Skipped.",
                logging.ERROR)
        except Exception as e:  # keep the batch going; details go to the log
            status = f"FAILED: {type(e).__name__}: {e}"
            failed.append((f_path, f"{type(e).__name__}: {e}"))
            cohort_rows.append(GenomeSummaryRow(genome=genome_name, input_file=f_path.name, status="failed"))
            say(f"  [bold red]Error:[/bold red] failed to process {escape(f_path.name)} "
                f"({escape(type(e).__name__)}: {escape(str(e))}). Skipped; see the log for details.",
                logging.ERROR)
            detail(traceback.format_exc(), logging.ERROR)
        elapsed_g = time.time() - t0
        detail(f"  {genome_name}: {status} [{elapsed_g:.2f}s]")
        summary_rows.append(f"{genome_name}\t{f_path}\t{elapsed_g:.2f}\t{status}")

    # 5. Export cohort summary (per-genome tables, FASTA and GBK slices were written right after each genome)
    say("\n[bold cyan]Writing cohort summary table...[/bold cyan]")
    summary_tsv = write_cohort_summary_table(cohort_rows, outdir)

    clinker_htmls: List[Path] = []
    clinker_failed = False
    plot_failed = False
    figure_files: List[Path] = []
    # 6. Clinker visualization
    if all_clusters:
        if not no_plot:
            clinker_base_html = outdir / "MGC_align.html"
            hits_by_cluster = {c.cluster_id: hits_by_genome.get(c.genome_name, {}) for c in all_clusters}

            def _announce_batch(b_idx: int, n_batches: int, target_html: Path, batch_gbks: List[Path]):
                if n_batches == 1:
                    say(f"[dim]-> Running Clinker to generate interactive comparison: {escape(target_html.name)}...[/dim]")
                else:
                    first_id = Path(batch_gbks[0]).stem
                    last_id = Path(batch_gbks[-1]).stem
                    span_txt = first_id if len(batch_gbks) == 1 else f"{first_id} .. {last_id}"
                    unit = "cluster" if len(batch_gbks) == 1 else "clusters"
                    say(
                        f"[dim]-> Running Clinker (batch {b_idx}/{n_batches}, {len(batch_gbks)} {unit}: "
                        f"{escape(span_txt)}): {escape(target_html.name)}...[/dim]"
                    )

            try:
                clinker_htmls = run_clinker_batches(
                    gbk_files=gbk_files,
                    base_html=clinker_base_html,
                    hits={},
                    batch_size=batch_size,
                    jobs=eff_threads,
                    identity=identity,
                    clinker_opts=clinker_opts,
                    hits_by_cluster=hits_by_cluster,
                    cwd=outdir,
                    raise_on_error=True,
                    on_batch_start=_announce_batch,
                )
            except ClinkerError as e:
                clinker_failed = True
                say(f"  [bold red]Error:[/bold red] {escape(str(e))}", logging.ERROR)
            if clinker_htmls and not clinker_failed:
                if len(clinker_htmls) == 1:
                    say(f"  [bold green]✓ Clinker interactive alignment created: {escape(str(clinker_htmls[0]))}[/bold green]")
                else:
                    say(f"  [bold green]✓ Clinker interactive alignments created ({len(clinker_htmls)} batches): "
                        f"{escape(clinker_htmls[0].name)} .. {escape(clinker_htmls[-1].name)}[/bold green]")
                max_mb = max((p.stat().st_size for p in clinker_htmls if p.exists()), default=0) / (1024 * 1024)
                if max_mb >= LARGE_HTML_MB_THRESHOLD:
                    say(
                        f"  [yellow]! Tip: Clinker HTML output is {max_mb:.1f} MB due to dense pairwise alignments. "
                        f"If browser rendering feels slow, re-plot with a smaller --batch-size (e.g. -b 20) or "
                        f"--clinker-opts \"-na\".[/yellow]",
                        logging.INFO,
                    )

        if static_plot:
            say(f"[dim]-> Rendering static cluster maps with pyGenomeViz...[/dim]")
            try:
                from .viz.static_plot import plot_all_clusters
                figure_files = plot_all_clusters(all_clusters, {}, outdir / "figures", fmt="svg",
                                                 hits_by_genome=hits_by_genome)
            except Exception as e:
                plot_failed = True
                say(f"  [bold red]Error:[/bold red] static figure rendering failed "
                    f"({escape(type(e).__name__)}: {escape(str(e))}).", logging.ERROR)
                detail(traceback.format_exc(), logging.ERROR)

    elapsed = time.time() - start_time
    n_ok = n_files - len(failed)
    if failed and n_ok == 0:
        say(f"\n[bold red]✗ No input could be processed ({len(failed)} failed).[/bold red] See the log: {escape(str(log_file))}",
            logging.ERROR)
    elif failed or clinker_failed or plot_failed:
        problems = []
        if failed:
            problems.append(f"{len(failed)} of {n_files} input(s) failed")
        if clinker_failed:
            problems.append("Clinker failed")
        if plot_failed:
            problems.append("static plotting failed")
        say(f"\n[bold yellow]! Finished with errors in {elapsed:.1f}s ({'; '.join(problems)}).[/bold yellow] "
            f"Results saved to: [bold]{escape(str(outdir.resolve()))}[/bold]", logging.WARNING)
    else:
        say(f"\n[bold green]✓ Done in {elapsed:.1f}s![/bold green] Results saved to: [bold]{escape(str(outdir.resolve()))}[/bold]")

    say(f"  • Cohort Summary: [underline]{escape(str(summary_tsv))}[/underline]")
    if len(written_tsvs) <= MAX_CONSOLE_FILE_LIST:
        for tsv_p in written_tsvs:
            say(f"  • Magnetosome Genes: [underline]{escape(str(tsv_p))}[/underline]")
    else:
        say(f"  • Magnetosome Genes: {len(written_tsvs)} TSV files in [underline]{escape(str(outdir))}[/underline] (*_mgc_genes.tsv)")
        for tsv_p in written_tsvs:
            detail(f"  • Magnetosome Genes: {tsv_p}")

    if len(written_faas) <= MAX_CONSOLE_FILE_LIST:
        for faa_p in written_faas:
            say(f"  • Magnetosome Proteins: [underline]{escape(str(faa_p))}[/underline]")
    else:
        say(f"  • Magnetosome Proteins: {len(written_faas)} FASTA files in [underline]{escape(str(outdir))}[/underline] (*_magnetosome_proteins.faa)")
        for faa_p in written_faas:
            detail(f"  • Magnetosome Proteins: {faa_p}")

    if clinker_htmls and not clinker_failed:
        if len(clinker_htmls) == 1:
            say(f"  • Clinker Visualization: [underline]{escape(str(clinker_htmls[0]))}[/underline]")
        elif len(clinker_htmls) <= MAX_CONSOLE_FILE_LIST:
            for hp in clinker_htmls:
                say(f"  • Clinker Visualization: [underline]{escape(str(hp))}[/underline]")
        else:
            say(f"  • Clinker Visualization: {len(clinker_htmls)} HTML files "
                f"({escape(clinker_htmls[0].name)} .. {escape(clinker_htmls[-1].name)}) in [underline]{escape(str(outdir))}[/underline]")
            for hp in clinker_htmls:
                detail(f"  • Clinker Visualization: {hp}")
        if len(clinker_htmls) > 1:
            b_idx_tsv = batch_index_path(outdir / "MGC_align.html")
            if b_idx_tsv.exists():
                say(f"  • Clinker Batch Index: [underline]{escape(str(b_idx_tsv))}[/underline]")
    if figure_files and not plot_failed:
        fig_dir = outdir / "figures"
        unit = "SVG file" if len(figure_files) == 1 else "SVG files"
        say(f"  • Static Figures: [underline]{escape(str(fig_dir))}[/underline] ({len(figure_files)} {unit})")
        for fig in figure_files:
            detail(f"  • Static figure: {fig}")
    for p in gbk_files:
        detail(f"  • Cluster GenBank: {p}")
    console.print(f"  • Run Log: [underline]{escape(str(log_file))}[/underline]")

    detail("Per-genome summary (genome_id, input, seconds, result):")
    for row in summary_rows:
        detail("  " + row)
    for p, reason in failed:
        detail(f"Failed input: {p}: {reason}", logging.ERROR)
    code = 1 if (failed or clinker_failed or plot_failed) else 0
    detail(f"Finished: {datetime.now().astimezone().isoformat(timespec='seconds')} "
           f"(elapsed {elapsed:.1f}s, exit code {code})")
    return code


def _process_one_genome(
    f_path, genome_name, predictor, searcher, clusterer, threshold, meta, outdir, gbk_dir,
    all_clusters, hits_by_genome, gbk_files, written_tsvs, written_faas, cohort_rows,
    no_context_rescue: bool = False,
) -> str:
    """Parse, predict, search and cluster one input; write its outputs. Returns a status line."""
    # 1. Parse input
    parsed = parse_input(f_path, genome_name=genome_name)
    for msg in parsed.notices:
        say(f"  [yellow]! {escape(msg)}[/yellow]", logging.WARNING)
    n_bp = sum(len(r.seq) for r in parsed.contigs.values())
    detail(f"  {genome_name}: format={parsed.file_type}, records={len(parsed.contigs)}, bp={n_bp}")

    # 2. Predict genes if needed
    if parsed.needs_prediction:
        say(f"  [dim]-> Predicting genes with Pyrodigal...[/dim]")
        genes = predictor.predict_from_records(list(parsed.contigs.values()), genome_name=genome_name)
        detail(f"  {genome_name}: Pyrodigal mode={predictor.last_mode}, genes={len(genes)}")
        if predictor.last_fallback_reason and meta is False:
            say(f"  [yellow]! --single: {escape(predictor.last_fallback_reason)}.[/yellow]", logging.WARNING)
        elif predictor.last_fallback_reason:
            detail(f"  {genome_name}: {predictor.last_fallback_reason}")
    else:
        genes = parsed.genes
        say(f"  [dim]-> Found {len(genes)} pre-annotated CDS.[/dim]")
        if meta is not None:
            flag = "--meta" if meta else "--single"
            say(f"  [yellow]! {flag} ignored for {escape(f_path.name)}: it already contains CDS/protein "
                f"annotations, so no gene prediction is run.[/yellow]", logging.WARNING)

    genes_lookup = {}
    for g in genes:
        g.genome_name = genome_name
        genes_lookup[g.gene_id] = g

    if not genes:
        say(f"  [yellow]No genes found in {escape(f_path.name)}, skipping.[/yellow]", logging.WARNING)
        cohort_rows.append(GenomeSummaryRow(genome=genome_name, input_file=f_path.name, status="no_genes"))
        return "no genes found"

    # 3. Search HMMs (single pass yielding strict GA hits + sub-GA synteny rescue pool)
    say(f"  [dim]-> Searching {len(genes)} proteins against magnetosome HMM library...[/dim]")
    strict_hits, rescue_hits = searcher.search_genes_tiered(genes)
    if not strict_hits:
        hits_by_genome[genome_name] = {}
        say(f"  [dim]-> Identified 0 significant magnetosome gene hits.[/dim]")
        cohort_rows.append(GenomeSummaryRow(
            genome=genome_name, input_file=f_path.name, status="no_MGC", n_genes=len(genes), n_hits=0
        ))
        return f"{len(genes)} genes, 0 magnetosome hits"

    # 4. Cluster (GA-anchored synteny rescue when coordinates are available and rescue is enabled)
    clusters = []
    cluster_scores = {}
    hits = dict(strict_hits)
    n_rescued = 0
    if not parsed.has_coordinates:
        hits_by_genome[genome_name] = hits
        say(f"  [dim]-> Identified {len(hits)} significant magnetosome gene hits.[/dim]")
        say(f"  [yellow]! Input protein FASTA lacks genomic coordinates (contig/start/end).[/yellow]", logging.WARNING)
        say(f"    [dim]Identified {len(hits)} magnetosome protein(s); syntenic cluster detection and Clinker plotting skipped.[/dim]")
    else:
        contig_lengths = {cid: len(rec.seq) for cid, rec in parsed.contigs.items()}
        eff_rescue = None if no_context_rescue else (rescue_hits or None)
        clusters = clusterer.cluster_genome(
            genome_name, genes, strict_hits,
            contig_lengths=contig_lengths, circular_contigs=parsed.circular_contigs,
            rescue_hits=eff_rescue,
        )
        if eff_rescue and clusters:
            clustered_ids = {hid for c in clusters for hid in c.clustered_hit_ids}
            for gid in clustered_ids:
                if gid in eff_rescue and gid not in hits:
                    hits[gid] = eff_rescue[gid]
                    n_rescued += 1
        hits_by_genome[genome_name] = hits
        rescue_note = f" ({n_rescued} context-rescued in MGC)" if n_rescued else ""
        say(f"  [dim]-> Identified {len(hits)} significant magnetosome gene hits{rescue_note}.[/dim]")
        if clusters:
            say(f"  [bold cyan]-> Detected {len(clusters)} MGC cluster(s)![/bold cyan]")
            for c in clusters:
                score_obj = ClusterScorer.score_cluster(c)
                all_clusters.append(c)
                cluster_scores[c.cluster_id] = score_obj
                sub_count = len(c.subclusters) if getattr(c, "subclusters", None) else 1
                sub_info = f" ({sub_count} subclusters, {len(c.all_genes)} genes)" if sub_count > 1 else f" ({len(c.all_genes)} genes)"
                coord_display = c.format_coordinates(sep=", ")
                say(
                    f"     • [bold]{escape(c.cluster_id)}[/bold]{sub_info}: {escape(coord_display)} "
                    f"| Families: {score_obj.n_mag_families} "
                    f"| Mineral: [bold]{score_obj.mineral_type}[/bold]"
                )
                for sub in c.subclusters:
                    fams = sorted(sub.distinct_magnetosome_families)
                    detail(f"       {sub.subcluster_id}: {sub.contig_id}:{sub.start_bp}-{sub.end_bp} "
                           f"({len(sub.all_genes)} genes; {len(fams)} families: {', '.join(fams)})"
                           f"{' [contig edge]' if sub.on_edge else ''}")
                detail(f"       families: {', '.join(score_obj.magnetosome_families_found)}; "
                       f"flags: {', '.join(score_obj.flags) or '-'}")
        else:
            say(f"  [dim]-> No syntenic MGC clusters met the threshold criteria (>= {threshold} distinct magnetosome families).[/dim]")

    # Write this genome's outputs immediately, so later failures cannot lose them
    written_tsvs.append(write_genome_cluster_tables(genome_name, clusters, hits, outdir, genes_lookup=genes_lookup))
    written_faas.append(export_genome_magnetosome_fasta(genome_name, clusters, hits, outdir, genes_lookup=genes_lookup))
    for c in clusters:
        gbk_file = gbk_dir / f"{c.cluster_id}.gbk"
        export_cluster_to_genbank(c, parsed.contigs, hits, gbk_file)
        gbk_files.append(gbk_file)

    n_clustered = len({
        gid
        for c in clusters
        for gid in (c.clustered_hit_ids or {g.gene_id for g in c.all_genes if g.gene_id in hits})
        if gid in hits
    })
    if clusters:
        c = clusters[0]
        sc = cluster_scores[c.cluster_id]
        cohort_rows.append(GenomeSummaryRow(
            genome=genome_name,
            input_file=f_path.name,
            status="MGC_detected",
            n_genes=len(genes),
            n_hits=len(hits),
            n_clustered_hits=n_clustered,
            cluster_id=c.cluster_id,
            n_subclusters=len(c.subclusters) if c.subclusters else 1,
            coordinates=c.format_coordinates(sep=";"),
            n_distinct_families=sc.n_mag_families,
            mineral_type=sc.mineral_type,
            flags=",".join(sc.flags) if sc.flags else "-",
            families=",".join(sc.magnetosome_families_found) if sc.magnetosome_families_found else "-",
            gbk_file=f"clusters_gbk/{c.cluster_id}.gbk",
        ))
        return (f"{len(genes)} genes, {len(hits)} hits ({n_clustered} in MGC); MGC {c.cluster_id} "
                f"{c.format_coordinates(sep=', ')}, "
                f"{len(c.subclusters)} subcluster(s), {sc.n_mag_families} families, {sc.mineral_type}")
    if not parsed.has_coordinates:
        cohort_rows.append(GenomeSummaryRow(
            genome=genome_name, input_file=f_path.name, status="no_coordinates",
            n_genes=len(genes), n_hits=len(hits),
        ))
        return f"{len(genes)} proteins, {len(hits)} hits (no coordinates, clustering skipped)"
    cohort_rows.append(GenomeSummaryRow(
        genome=genome_name, input_file=f_path.name, status="no_MGC",
        n_genes=len(genes), n_hits=len(hits),
    ))
    return f"{len(genes)} genes, {len(hits)} hits, no MGC"


@app.command(
    name="clinker",
    context_settings=CONTEXT_SETTINGS,
    options_metavar="[OPTIONS]",
    epilog="""
Examples:
  # Plot all sliced MGC GenBank files in a folder (auto-batched at 50 clusters per HTML):
  $ magcluster clinker results/clusters_gbk/ -o plots/

  # Pass a MagCluster results folder directly and write HTML into it:
  $ magcluster clinker results/ -o results/

  # Plot specific GenBank files into a single named HTML file:
  $ magcluster clinker AMB-1_MGC.gbk MSR-1_MGC.gbk -o amb1_vs_msr1.html

  # Plot a custom ordered subset from a text list (one path/cluster ID per line):
  $ magcluster clinker results/ -l selected_clusters.txt -o custom.html --clinker-opts "-ufo"

  # Customize batch size (e.g. 30 per HTML, or 0 to disable batch splitting):
  $ magcluster clinker results/clusters_gbk/ -o plots/ --batch-size 30

  # View available Clinker alignment & layout options:
  $ magcluster clinker --clinker-help
""",
)
def clinker_cmd(
    inputs: Optional[List[Path]] = typer.Argument(
        None,
        help="Sliced MGC GenBank files (.gbk/.gbff, optionally .gz) or directories (e.g. clusters_gbk/ or a MagCluster results directory).",
        exists=True,
    ),
    output: Path = typer.Option(
        Path("clinker_results"),
        "-o", "--outdir", "--output",
        help="Output directory (writes MGC_align.html / MGC_align_batch*.html), or target HTML file path if ending with .html.",
    ),
    list_file: Optional[Path] = typer.Option(
        None,
        "-l", "--list",
        exists=True,
        dir_okay=False,
        help="Plain-text file listing GenBank paths, file names, or cluster/genome IDs (one per line) in desired plotting order.",
    ),
    batch_size: int = typer.Option(
        DEFAULT_CLINKER_BATCH_SIZE,
        "-b", "--batch-size",
        min=0,
        help="Maximum number of MGC clusters plotted per Clinker HTML file (0 = all clusters in one HTML).",
    ),
    identity: float = typer.Option(
        0.3,
        "-i", "--identity",
        min=0.0, max=1.0,
        help="Minimum alignment sequence identity for Clinker (0-1).",
    ),
    threads: int = typer.Option(
        0,
        "-t", "--threads",
        min=0,
        help="Number of CPU threads for Clinker alignments (0 = all available cores).",
    ),
    clinker_opts: Optional[str] = typer.Option(
        None,
        "--clinker-opts",
        help="Additional options passed directly to clinker (e.g. '--clinker-opts \"-na -ufo\"'). "
             "Relative output paths (e.g. -mo matrix.tsv) are written inside the output directory. "
             "Tip: use '--clinker-help' to see available clinker options.",
    ),
    clinker_help: Optional[bool] = typer.Option(
        None,
        "--clinker-help",
        help="Display help and available options for Clinker, then exit.",
        callback=clinker_help_callback,
        is_eager=True,
    ),
    force: bool = typer.Option(
        False,
        "-f", "--force",
        help="Overwrite existing Clinker HTML output file(s).",
    ),
    log_path: Optional[Path] = typer.Option(
        None,
        "--log",
        dir_okay=False,
        help="Write the Clinker run log to this file (default: <outdir>/magcluster_clinker.log when -o is a directory; omitted when -o is an .html file).",
    ),
):
    """Generate interactive Clinker gene cluster visualizations from GenBank (.gbk/.gbff) files."""
    from .viz.clinker_cli import run_clinker_subcommand
    run_clinker_subcommand(
        inputs=inputs,
        list_file=list_file,
        output=output,
        batch_size=batch_size,
        identity=identity,
        threads=threads,
        clinker_opts=clinker_opts,
        force=force,
        log_path=log_path,
        available_cpus=_available_cpus(),
        dep_versions=_dependency_versions(),
    )


@app.command(name="db", context_settings=CONTEXT_SETTINGS, options_metavar="[OPTIONS]")
def db_info():
    """Display information about the built-in Magnetosome HMM database and rules."""
    rules = load_rules()
    profiles = rules.get("profiles", {})
    user_db_path = get_hmm_path().resolve()

    console.print("[bold cyan]=== MagCluster Reference Database Info ===[/bold cyan]")
    console.print(f"Rules version: [bold green]{rules.get('version', 'unknown')}[/bold green]")
    console.print(f"HMM database path: [dim]{user_db_path}[/dim]")
    console.print(f"Total HMM profiles: [bold]{len(profiles)}[/bold]")
    console.print(f"Core defining families ({len(rules.get('core_families', []))}): [bold magenta]{', '.join(rules.get('core_families', []))}[/bold magenta]\n")

    if profiles:
        table = Table(title=f"Reference Magnetosome HMM Profiles ({len(profiles)})", show_header=True)
        table.add_column("Profile", style="bold cyan")
        table.add_column("Protein Family", style="bold green")
        table.add_column("Ref Seqs", justify="right", style="cyan")
        table.add_column("Median length (aa)", justify="right", style="magenta")
        table.add_column("GA (seq/dom)", justify="right", style="yellow")

        # Sort descending by Ref Seqs count, then alphabetically by Profile name
        sorted_profiles = sorted(
            profiles.items(),
            key=lambda kv: (-int(kv[1].get("n_reference_seqs", 0)), kv[0]),
        )

        for prof_name, info in sorted_profiles:
            ga_s = info.get("ga_seq", info.get("trusted_cutoff"))
            ga_d = info.get("ga_dom")
            ga_str = f"{float(ga_s):.1f}/{float(ga_d):.1f}" if ga_s is not None and ga_d is not None else (
                f"{float(ga_s):.1f}" if ga_s is not None else "-"
            )
            table.add_row(
                prof_name,
                str(info.get("parent_family", prof_name)),
                str(info.get("n_reference_seqs", "-")),
                str(info.get("median_length", "-")),
                ga_str,
            )

        console.print(table)

if __name__ == "__main__":
    app()
