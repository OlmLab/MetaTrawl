"""MetaTrawl command-line interface."""

from __future__ import annotations

import csv
from collections import deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, as_completed, wait
from dataclasses import replace
import json
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import click
import duckdb
from rich.console import Console
from rich.table import Table

from metatrawl import __version__
from metatrawl import cache
from metatrawl import db as registry
from metatrawl import genome_views
from metatrawl import healthcheck
from metatrawl import migration
from metatrawl import provenance
from metatrawl import viewer
from metatrawl import workflows
from metatrawl.config import MATRIX_COMPARE_KERNEL_CHOICES, WorkflowConfig, load_workflow_config, normalize_profile_backend
from metatrawl.alignment import get_alignment_engine
from metatrawl.gene_calling import get_gene_calling_engine
from metatrawl.references import LocalReferenceResolver
from metatrawl.execution import WorkflowRuntime
from metatrawl.logging import WorkflowLogger


class _Cli(click.Group):
    def invoke(self, ctx):
        try:
            return super().invoke(ctx)
        except provenance.DatabaseVersionError as exc:
            raise click.ClickException(str(exc)) from exc


@click.group(cls=_Cli)
@click.version_option(version=__version__, prog_name="metatrawl")
def cli() -> None:
    """Registry tooling for SRA-scale ZipStrain profiling projects."""


@cli.command("init")
@click.option("--scope", type=click.Choice(provenance.SCOPES), help="Immutable project scope (default: prokaryotic).")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option(
    "--profile-storage",
    type=click.Choice(["full", "allele-mask"]),
    default=None,
    help="Durable profile representation. New databases default to full.",
)
@click.option(
    "--profile-min-cov",
    type=click.IntRange(min=1),
    default=None,
    help="Fixed coverage threshold for allele-mask storage. Defaults to 5.",
)
def init(
    db_file: Path,
    scope: str | None,
    profile_storage: str | None,
    profile_min_cov: int | None,
) -> None:
    """Initialize a MetaTrawl project database."""
    try:
        with registry.connect(db_file, scope=scope) as conn:
            scope = provenance.database_scope(conn)
            if profile_storage is not None:
                storage = registry.configure_profile_storage(
                    conn,
                    mode=profile_storage,
                    min_cov=(
                        profile_min_cov
                        if profile_storage == "allele-mask" and profile_min_cov is not None
                        else 5
                        if profile_storage == "allele-mask"
                        else profile_min_cov
                    ),
                )
            else:
                if profile_min_cov is not None:
                    raise ValueError(
                        "--profile-min-cov requires --profile-storage allele-mask."
                    )
                storage = registry.profile_storage_config(conn)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    threshold = storage.min_cov if storage.min_cov is not None else "NA"
    click.echo(
        f"initialized={db_file} profile_storage={storage.mode} "
        f"profile_min_cov={threshold} scope={scope}"
    )


@cli.group("runs")
def runs_group() -> None:
    """Manage registered SRA run IDs."""


@runs_group.command("add")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.argument("run_ids", nargs=-1, required=True)
def runs_add(db_file: Path, run_ids: tuple[str, ...]) -> None:
    """Add SRA run IDs to the registry."""
    with registry.connect(db_file) as conn:
        added, reactivated = registry.add_sra_inputs(conn, list(run_ids))
    click.echo(f"added={added} reactivated={reactivated}")


@runs_group.command("list")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--include-deleted", is_flag=True, help="Show soft-deleted runs too.")
def runs_list(db_file: Path, include_deleted: bool) -> None:
    """List registered SRA runs."""
    with registry.connect_read_only(db_file) as conn:
        rows = registry.list_runs(conn, include_deleted=include_deleted)
    _print_rows(rows, columns=["run_id", "status", "deleted_at"], title="SRA runs")


@runs_group.command("delete")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.argument("run_ids", nargs=-1, required=True)
def runs_delete(db_file: Path, run_ids: tuple[str, ...]) -> None:
    """Soft-delete SRA run IDs from future work."""
    with registry.connect(db_file) as conn:
        deleted = registry.delete_runs(conn, list(run_ids))
    click.echo(f"deleted={deleted}")


@cli.group("samples")
def samples_group() -> None:
    """Register SRA or local-read sample inputs."""


@samples_group.command("add-sra-ids")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option(
    "--input-file",
    "input_file",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="CSV containing a Run column.",
)
def samples_add_sra_ids(db_file: Path, input_file: Path) -> None:
    """Register SRA runs from an SRA/ENA-compatible metadata CSV."""
    run_ids = _read_sra_input_csv(input_file)
    try:
        with registry.connect(db_file) as conn:
            added, reactivated = registry.add_sra_inputs(conn, run_ids)
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"input_type=sra rows={len(run_ids)} added={added} "
        f"reactivated={reactivated}"
    )


@samples_group.command("add-reads")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option(
    "--input-file",
    "input_file",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="CSV containing sample_id, read_1, and read_2 columns.",
)
def samples_add_reads(db_file: Path, input_file: Path) -> None:
    """Register local FASTQ paths without copying read data."""
    inputs = _read_local_read_input_csv(input_file)
    try:
        with registry.connect(db_file) as conn:
            added, reactivated = registry.add_local_read_inputs(conn, inputs)
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    paired = sum(item.read_2_file is not None for item in inputs)
    click.echo(
        f"input_type=local rows={len(inputs)} paired={paired} "
        f"single={len(inputs) - paired} added={added} reactivated={reactivated}"
    )


@cli.group("profiles")
def profiles_group() -> None:
    """Manage completed ZipStrain/Sylph profile imports."""


@profiles_group.command("remaining")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--output-file", "-o", type=click.Path(path_type=Path), help="CSV path for remaining SRA run IDs.")
def profiles_remaining(db_file: Path, output_file: Path | None) -> None:
    """Write active SRA run IDs that still need profile imports."""
    with registry.connect_read_only(db_file) as conn:
        run_ids = registry.remaining_runs(conn)
    if output_file is not None:
        _write_remaining_csv(output_file, run_ids)
        click.echo(f"wrote={output_file} remaining={len(run_ids)}")
    if not run_ids:
        click.echo("All added runs have complete profiles")
    elif output_file is None:
        for run_id in run_ids:
            click.echo(run_id)


@profiles_group.command("import")
@click.option("--gene-info-file", type=click.Path(path_type=Path), help="V2 gene_info.parquet catalog.")
@click.option("--reference-codons-file", type=click.Path(path_type=Path), help="Matching V2 reference_codons.parquet.")
@click.option("--codon-counts-file", type=click.Path(path_type=Path), help="Optional observed read-phased codons.")
@click.option("--allow-incompatible-profiles", is_flag=True, help="Acknowledge and record unknown or mismatched profiling provenance.")
@click.option("--provenance-file", type=click.Path(exists=True, path_type=Path), help="Bundle provenance JSON; otherwise discovered beside the profile.")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--run-id", required=True, help="SRA run ID / sample ID.")
@click.option("--profile-file", required=True, type=click.Path(path_type=Path), help="ZipStrain profile parquet.")
@click.option("--genome-stats-file", required=True, type=click.Path(path_type=Path), help="ZipStrain genome stats table.")
@click.option("--gene-stats-file", type=click.Path(path_type=Path), help="Optional ZipStrain gene stats table.")
@click.option("--sylph-abundance-file", required=True, type=click.Path(path_type=Path), help="Sylph abundance table.")
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path),
    help="Genome cache containing genomes/ACCESSION.fna; required by allele-mask imports.",
)
@click.option("--add-run", is_flag=True, help="Register run ID before importing if it is missing.")
def profiles_import(
    db_file: Path,
    run_id: str,
    profile_file: Path,
    genome_stats_file: Path,
    gene_stats_file: Path | None,
    sylph_abundance_file: Path,
    cache_dir: Path | None,
    add_run: bool,
    allow_incompatible_profiles: bool,
    provenance_file: Path | None,
    gene_info_file: Path | None,
    reference_codons_file: Path | None,
    codon_counts_file: Path | None,
) -> None:
    """Import profile rows, stats, and Sylph abundance into DuckDB."""
    bundle = registry.ProfileBundle(
        run_id=run_id,
        profile_file=profile_file,
        genome_stats_file=genome_stats_file,
        gene_stats_file=gene_stats_file,
        sylph_abundance_file=sylph_abundance_file,
        provenance_file=provenance_file,
        gene_info_file=gene_info_file,
        reference_codons_file=reference_codons_file,
        codon_counts_file=codon_counts_file,
    )
    try:
        with registry.connect(db_file) as conn:
            registry.import_profile_bundle(
                conn,
                bundle,
                add_run_if_missing=add_run,
                allow_incompatible_profiles=allow_incompatible_profiles,
                cache_dir=cache_dir,
            )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"imported={run_id}")


@profiles_group.command("add")
@click.option("--allow-incompatible-profiles", is_flag=True, help="Acknowledge and record unknown or mismatched profiling provenance.")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--manifest", required=True, type=click.Path(path_type=Path), help="Completed profile manifest CSV.")
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path),
    help="Genome cache containing genomes/ACCESSION.fna; required by allele-mask imports.",
)
@click.option("--add-runs", is_flag=True, help="Register unknown run IDs before adding profile bundles.")
def profiles_add(
    db_file: Path,
    manifest: Path,
    cache_dir: Path | None,
    add_runs: bool,
    allow_incompatible_profiles: bool,
) -> None:
    """Import completed profile bundles from a manifest CSV."""
    bundles = _read_profile_manifest(manifest)
    try:
        with registry.connect(db_file) as conn:
            imported = registry.add_profiles(
                conn,
                bundles,
                add_runs_if_missing=add_runs,
                allow_incompatible_profiles=allow_incompatible_profiles,
                cache_dir=cache_dir,
            )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"imported={imported}")


@profiles_group.command("list")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path), help="MetaTrawl DuckDB registry.")
def profiles_list(db_file: Path) -> None:
    """List imported profile bundles."""
    with registry.connect_read_only(db_file) as conn:
        rows = registry.list_profiles(conn)
    _print_rows(
        rows,
        columns=[
            "run_id",
            "profile_storage_mode",
            "profile_min_cov",
            "profile_file",
            "genome_stats_file",
            "gene_stats_file",
            "sylph_abundance_file",
        ],
        title="Profiles",
    )


@profiles_group.command("compact-database")
@click.option("--source-db", required=True, type=click.Path(path_type=Path), help="Existing full-profile MetaTrawl database.")
@click.option("--output-db", required=True, type=click.Path(path_type=Path), help="New or resumable allele-mask database.")
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="Genome cache containing genomes/ACCESSION.fna.")
@click.option("--min-cov", type=click.IntRange(min=1), default=5, show_default=True, help="Immutable allele-mask coverage threshold.")
def profiles_compact_database(
    source_db: Path,
    output_db: Path,
    cache_dir: Path,
    min_cov: int,
) -> None:
    """Create or resume an allele-mask copy of a full-profile database."""
    logger = WorkflowLogger()

    def report(event: dict[str, object]) -> None:
        payload = dict(event)
        status_value = str(payload.pop("phase", "progress"))
        sample_id = payload.pop("sample_id", None)
        logger.emit(
            sample=str(sample_id) if sample_id is not None else None,
            step="profile-compaction",
            status=status_value,
            **payload,
        )

    try:
        summary = migration.migrate_full_database(
            source_db=source_db,
            output_db=output_db,
            cache_dir=cache_dir,
            min_cov=min_cov,
            progress_callback=report,
        )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"profile-compaction total={summary.total_samples} "
        f"completed={summary.completed_samples} migrated={summary.migrated_samples} "
        f"failed={summary.failed_samples} output={output_db}"
    )
    if summary.failed_samples:
        raise click.ClickException(
            "Profile compaction completed with failed samples; rerun the same "
            "command after addressing the reported errors."
        )


@cli.group("cache")
def cache_group() -> None:
    """Prepare shared genome and annotation cache entries."""


def _cache_scope_options(command):
    command = click.option("--gene-calling-engine", help="Override the default caller for this scope.")(command)
    return click.option("--db", "db_file", type=click.Path(exists=True, path_type=Path),
                        help="Project defining the scope (default: prokaryotic).")(command)


def _selected_caller(db_file, gene_calling_engine):
    scope = "prokaryotic"
    if db_file:
        with registry.connect_read_only(db_file) as conn:
            scope = provenance.database_scope(conn)
    try:
        return get_gene_calling_engine(scope, gene_calling_engine)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc


def _cache_manager(cache_dir, db_file, gene_calling_engine, reference_dir):
    engine = _selected_caller(db_file, gene_calling_engine)
    bindings = {}
    if db_file:
        with registry.connect_read_only(db_file) as conn:
            if provenance.table_exists(conn, "reference_resolutions"):
                bindings = provenance.load_resolutions(conn)
    resolver = LocalReferenceResolver(reference_dir) if reference_dir else None
    return cache.GenomeCache(cache_dir, engine=engine, resolutions=bindings,
                             resolver=resolver)


@cache_group.command("prepare")
@_cache_scope_options
@click.option("--reference-dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="Shared genome cache directory.")
@click.option("--accessions", "accessions_file", required=True, type=click.Path(path_type=Path), help="Accessions text/CSV file.")
@click.option("--output-dir", required=True, type=click.Path(path_type=Path), help="Directory for temporary concatenated FASTAs.")
def cache_prepare(cache_dir: Path, accessions_file: Path, output_dir: Path, db_file, gene_calling_engine, reference_dir) -> None:
    """Prepare temporary concatenated genome/gene FASTAs for one sample."""
    logger = WorkflowLogger()
    accessions = cache.read_accessions_file(accessions_file)
    manager = _cache_manager(cache_dir, db_file, gene_calling_engine, reference_dir)
    prepared = manager.prepare_reference(accessions=accessions, output_dir=output_dir)
    click.echo(json.dumps({"reference_fasta": str(prepared.reference_fasta), "gene_fasta": str(prepared.gene_fasta)}))


@cache_group.command("build-matrix-files")
@click.option("--genome-dir", required=True, type=click.Path(path_type=Path), help="Directory containing ACCESSION.fna files.")
@click.option("--gene-dir", required=True, type=click.Path(path_type=Path), help="Directory containing ACCESSION.genes.fna files.")
@click.option("--output-dir", required=True, type=click.Path(path_type=Path), help="Directory for generated matrix reference files.")
@click.option("--genome", help="Build files for one genome accession.")
@click.option("--accessions", "accessions_file", type=click.Path(path_type=Path), help="Optional accession list; defaults to every cached genome.")
def cache_build_matrix_files(
    genome_dir: Path,
    gene_dir: Path,
    output_dir: Path,
    genome: str | None,
    accessions_file: Path | None,
) -> None:
    """Build reusable BED, STB, and gene-range files from cache directories."""
    if genome is not None and accessions_file is not None:
        raise click.UsageError("Use either --genome or --accessions, not both.")
    accessions = cache.read_accessions_file(accessions_file) if accessions_file is not None else None
    try:
        files = cache.build_matrix_reference_files(
            genome_dir=genome_dir,
            gene_dir=gene_dir,
            output_dir=output_dir,
            accessions=accessions,
            genome=genome,
        )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        json.dumps(
            {
                "accessions": len(files.accessions),
                "reference_fasta": str(files.reference_fasta),
                "gene_fasta": str(files.gene_fasta),
                "bed_file": str(files.bed_file),
                "stb_file": str(files.stb_file),
                "gene_range_table": str(files.gene_range_table),
            }
        )
    )


@cache_group.command("sync-matrix-files")
@_cache_scope_options
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="MetaTrawl cache directory containing genomes/ and genes/.")
@click.option("--output-dir", type=click.Path(path_type=Path), help="Optional legacy directory for unified matrix reference files.")
@click.option("--genome", help="Build files for one genome accession.")
@click.option("--accessions", "accessions_file", type=click.Path(path_type=Path), help="Optional accession list; defaults to every cached genome.")
def cache_sync_matrix_files(
    db_file: Path | None,
    gene_calling_engine: str | None,
    cache_dir: Path,
    output_dir: Path,
    genome: str | None,
    accessions_file: Path | None,
) -> None:
    """Refresh per-genome BED, STB, and gene-range files from the current cache."""
    if genome is not None and accessions_file is not None:
        raise click.UsageError("Use either --genome or --accessions, not both.")
    accessions = cache.read_accessions_file(accessions_file) if accessions_file is not None else None
    cache_dir = Path(cache_dir)
    try:
        synced = cache.sync_matrix_requirement_files(
            cache_dir=cache_dir,
            engine=_selected_caller(db_file, gene_calling_engine),
            accessions=accessions,
            genome=genome,
        )
        legacy_files = (
            cache.build_matrix_reference_files(
                genome_dir=cache_dir / "genomes",
                gene_dir=synced.gene_range_dir.parent / "genes",
                output_dir=output_dir,
                accessions=list(synced.accessions),
            )
            if output_dir is not None
            else None
        )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    payload = {
        "accessions": len(synced.accessions),
        "bed_dir": str(synced.bed_dir),
        "stb_dir": str(synced.stb_dir),
        "gene_range_dir": str(synced.gene_range_dir),
    }
    if legacy_files is not None:
        payload["legacy_reference_fasta"] = str(legacy_files.reference_fasta)
        payload["legacy_gene_fasta"] = str(legacy_files.gene_fasta)
        payload["legacy_bed_file"] = str(legacy_files.bed_file)
        payload["legacy_stb_file"] = str(legacy_files.stb_file)
        payload["legacy_gene_range_table"] = str(legacy_files.gene_range_table)
    click.echo(json.dumps(payload))


@cache_group.command("serve")
@_cache_scope_options
@click.option("--reference-dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="Shared genome cache directory.")
@click.option("--host", default="127.0.0.1", show_default=True)
@click.option("--port", default=8765, show_default=True, type=int)
def cache_serve(cache_dir: Path, host: str, port: int, db_file, gene_calling_engine, reference_dir) -> None:
    """Serve cache prepare requests over a small local HTTP API."""
    logger = WorkflowLogger()
    manager = _cache_manager(cache_dir, db_file, gene_calling_engine, reference_dir)

    class Handler(BaseHTTPRequestHandler):
        def do_POST(self) -> None:  # noqa: N802 - stdlib handler API
            if self.path != "/prepare":
                self.send_error(404)
                return
            length = int(self.headers.get("Content-Length", "0"))
            payload = json.loads(self.rfile.read(length) or b"{}")
            try:
                prepared = manager.prepare_reference(
                    accessions=[str(item) for item in payload["accessions"]],
                    output_dir=Path(payload["output_dir"]),
                    sample=payload.get("sample"),
                )
                body = json.dumps({"reference_fasta": str(prepared.reference_fasta), "gene_fasta": str(prepared.gene_fasta)}).encode()
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
            except Exception as exc:
                body = json.dumps({"error": str(exc)}).encode()
                self.send_response(500)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

        def log_message(self, format: str, *args: object) -> None:
            return

    click.echo(f"serving cache_dir={cache_dir} host={host} port={port}")
    ThreadingHTTPServer((host, port), Handler).serve_forever()


def _null_model_cli_options(command):
    """Share optional producer settings across both profiling entry points."""
    for name, value_type, description in (
        ("error-rate", float, "Sequencing error rate, strictly between 0 and 1."),
        ("max-total-reads", int, "Maximum per-position coverage used to build the null model."),
        ("p-threshold", float, "Poisson significance threshold, strictly between 0 and 1."),
        ("type", click.Choice(["poisson"]), "Null-model distribution."),
    ):
        command = click.option(
            f"--null-model-{name}", default=None, type=value_type,
            help=f"{description} Overrides [profile.null_model]; otherwise use ZipStrain's default.",
        )(command)
    return command


def _override_null_model(config, error_rate, max_total_reads, p_threshold, model_type):
    values = {
        "error_rate": error_rate, "max_total_reads": max_total_reads,
        "p_threshold": p_threshold, "model_type": model_type,
    }
    overrides = {key: value for key, value in values.items() if value is not None}
    return replace(config, profile=replace(config.profile, null_model=replace(config.profile.null_model, **overrides)))


def _selection_cli_options(command):
    command = click.option("--collect-codons/--no-collect-codons", default=None,
                           help="Retain read-phased codons and reference gene selection statistics. Overrides TOML.")(command)
    return click.option("--allele-integration", type=click.Choice(["consensus", "weighted"]), default=None,
                        help="Selection allele integration; overrides TOML.")(command)


def _override_selection(config, collect_codons, allele_integration):
    values = {key: value for key, value in
              (("collect_codons", collect_codons), ("allele_integration", allele_integration)) if value is not None}
    return replace(config, profile=replace(config.profile, **values))


@cli.command("profile-sra")
@click.option("--gene-calling-engine", help="Override the scope's gene caller or use an installed adapter.")
@click.option("--reference-dir", type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Resolve selected references from a directory of .fa/.fasta/.fna files (optionally gzipped).")
@_null_model_cli_options
@_selection_cli_options
@click.option("--alignment-engine", default=None, help="Alignment engine: bowtie2 (default), bwa-mem3, or an installed adapter. Overrides [profile].alignment_engine.")
@click.option("--backend", default=None, help="Profiling backend: python or an installed ZipStrain plugin such as rust_profiler. Overrides [profile].backend.")
@click.option("--allow-incompatible-profiles", is_flag=True, help="Acknowledge unknown legacy scratch checkpoints; recorded in bundle provenance.")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--remaining-csv", required=True, type=click.Path(path_type=Path), help="CSV from profiles remaining.")
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="Shared genome cache directory.")
@click.option("--scratch-dir", required=True, type=click.Path(path_type=Path), help="Disposable worker scratch directory.")
@click.option("--sylph-db", type=click.Path(path_type=Path), help="Sylph database used to select genomes from reads.")
@click.option("--output-dir", type=click.Path(path_type=Path), help="Directory where Sylph/profile outputs are written.")
@click.option("--accessions-dir", type=click.Path(path_type=Path), help="Manual override directory with per-run accession files.")
@click.option("--reference-genome", type=click.Path(path_type=Path), help="Fixed reference FASTA; skips Sylph and genome downloading.")
@click.option("--reference-genome-genes", type=click.Path(path_type=Path), help="Prodigal-compatible gene nucleotide FASTA for the fixed reference.")
@click.option("--reference-stb", type=click.Path(path_type=Path), help="Scaffold-to-genome table for the fixed reference.")
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON stage concurrency and execution policy.")
def profile_sra(
    gene_calling_engine: str | None,
    reference_dir: Path | None,
    db_file: Path,
    remaining_csv: Path,
    cache_dir: Path,
    scratch_dir: Path,
    sylph_db: Path | None,
    output_dir: Path | None,
    accessions_dir: Path | None,
    reference_genome: Path | None,
    reference_genome_genes: Path | None,
    reference_stb: Path | None,
    threads: int,
    workflow_config: Path | None,
    backend: str | None,
    alignment_engine: str | None,
    allow_incompatible_profiles: bool,
    null_model_error_rate: float | None,
    null_model_max_total_reads: int | None,
    null_model_p_threshold: float | None,
    null_model_type: str | None,
    collect_codons: bool | None,
    allele_integration: str | None,
) -> None:
    """Run the local SRA profiling lifecycle with scratch cleanup."""
    run_ids = _read_remaining_csv(remaining_csv)
    try:
        execution_config = load_workflow_config(workflow_config, threads=threads, sample_count=len(run_ids))
        execution_config = _override_selection(execution_config, collect_codons, allele_integration)
        execution_config = _override_null_model(
            execution_config, null_model_error_rate, null_model_max_total_reads,
            null_model_p_threshold, null_model_type,
        )
    except (ValueError, FileNotFoundError) as exc:
        raise click.ClickException(str(exc)) from exc
    if backend is not None or alignment_engine is not None:
        try:
            profile = execution_config.profile
            if backend is not None:
                profile = replace(profile, backend=normalize_profile_backend(backend))
            if alignment_engine is not None:
                profile = replace(profile, alignment_engine=get_alignment_engine(alignment_engine).name)
            execution_config = replace(
                execution_config,
                profile=profile,
            )
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
    if gene_calling_engine:
        execution_config = replace(execution_config, profile=replace(
            execution_config.profile, gene_calling_engine=gene_calling_engine))
    try:
        workflows.profile_sra_runs(
            reference_dir=reference_dir,
            run_ids=run_ids,
            db_file=db_file,
            cache_dir=cache_dir,
            scratch_dir=scratch_dir,
            sylph_db=sylph_db,
            output_dir=output_dir,
            accessions_dir=accessions_dir,
            reference_genome=reference_genome,
            reference_genome_genes=reference_genome_genes,
            reference_stb=reference_stb,
            threads=threads,
            workflow_config=execution_config,
            allow_incompatible_profiles=allow_incompatible_profiles,
            logger=WorkflowLogger(),
        )
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc


@cli.command("sync-profile")
@click.option("--gene-calling-engine", help="Override the scope's gene caller or use an installed adapter.")
@click.option("--reference-dir", type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Resolve selected references from a directory of .fa/.fasta/.fna files (optionally gzipped).")
@_null_model_cli_options
@_selection_cli_options
@click.option("--alignment-engine", default=None, help="Alignment engine: bowtie2 (default), bwa-mem3, or an installed adapter. Overrides [profile].alignment_engine.")
@click.option("--backend", default=None, help="Profiling backend: python or an installed ZipStrain plugin such as rust_profiler. Overrides [profile].backend.")
@click.option("--allow-incompatible-profiles", is_flag=True, help="Acknowledge and record unknown or mismatched profiling provenance.")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--cache-dir", required=True, type=click.Path(path_type=Path), help="Shared genome cache directory.")
@click.option("--scratch-dir", required=True, type=click.Path(path_type=Path), help="Disposable worker scratch directory.")
@click.option("--output-dir", required=True, type=click.Path(path_type=Path), help="Directory where profile outputs are written.")
@click.option("--sylph-db", type=click.Path(path_type=Path), help="Sylph database used to select genomes from reads.")
@click.option("--accessions-dir", type=click.Path(path_type=Path), help="Manual override directory with per-run accession files.")
@click.option("--reference-genome", type=click.Path(path_type=Path), help="Fixed reference FASTA; skips Sylph, genome downloading, and gene calling.")
@click.option("--reference-genome-genes", type=click.Path(path_type=Path), help="Prodigal-compatible gene nucleotide FASTA for the fixed reference.")
@click.option("--reference-stb", type=click.Path(path_type=Path), help="Scaffold-to-genome table for the fixed reference.")
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON stage concurrency and execution policy.")
@click.option("--skip-dependency-check", is_flag=True, help="Do not preflight external tools before syncing.")
@click.option("--keep-profile-outputs", is_flag=True, help="Keep imported profile/stat/Sylph files on disk for debugging.")
def sync_profile(
    gene_calling_engine: str | None,
    reference_dir: Path | None,
    db_file: Path,
    cache_dir: Path,
    scratch_dir: Path,
    output_dir: Path,
    sylph_db: Path | None,
    accessions_dir: Path | None,
    reference_genome: Path | None,
    reference_genome_genes: Path | None,
    reference_stb: Path | None,
    threads: int,
    workflow_config: Path | None,
    backend: str | None,
    alignment_engine: str | None,
    skip_dependency_check: bool,
    keep_profile_outputs: bool,
    allow_incompatible_profiles: bool,
    null_model_error_rate: float | None,
    null_model_max_total_reads: int | None,
    null_model_p_threshold: float | None,
    null_model_type: str | None,
    collect_codons: bool | None,
    allele_integration: str | None,
) -> None:
    """Profile all remaining runs and import completed outputs into DuckDB."""
    try:
        with registry.connect(db_file) as conn:
            remaining_count = len(registry.remaining_runs(conn))
        execution_config = load_workflow_config(workflow_config, threads=threads, sample_count=remaining_count)
        execution_config = _override_selection(execution_config, collect_codons, allele_integration)
        execution_config = _override_null_model(
            execution_config, null_model_error_rate, null_model_max_total_reads,
            null_model_p_threshold, null_model_type,
        )
        if backend is not None:
            execution_config = replace(
                execution_config,
                profile=replace(execution_config.profile, backend=normalize_profile_backend(backend)),
            )
        if alignment_engine is not None:
            execution_config = replace(
                execution_config,
                profile=replace(execution_config.profile, alignment_engine=get_alignment_engine(alignment_engine).name),
            )
        if gene_calling_engine:
            execution_config = replace(execution_config, profile=replace(
                execution_config.profile, gene_calling_engine=gene_calling_engine))
        summary = workflows.sync_remaining_profiles(
            reference_dir=reference_dir,
            db_file=db_file,
            cache_dir=cache_dir,
            scratch_dir=scratch_dir,
            output_dir=output_dir,
            sylph_db=sylph_db,
            accessions_dir=accessions_dir,
            reference_genome=reference_genome,
            reference_genome_genes=reference_genome_genes,
            reference_stb=reference_stb,
            threads=threads,
            workflow_config=execution_config,
            check_dependencies=not skip_dependency_check,
            cleanup_outputs=not keep_profile_outputs,
            allow_incompatible_profiles=allow_incompatible_profiles,
            logger=WorkflowLogger(),
        )
    except (FileNotFoundError, RuntimeError, ValueError, healthcheck.DependencyCheckError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"sync-profile requested={summary.requested} imported={summary.imported} "
        f"skipped={summary.skipped} failed={summary.failed} "
        f"cleaned_files={summary.cleaned_files}"
    )
    if summary.failed or summary.skipped:
        raise click.ClickException(
            "Sync completed with failures. Successful samples were checkpointed; "
            "rerun the same command to retry remaining samples."
        )


@cli.group("matrix")
def matrix_group() -> None:
    """Build and compare ZipStrain matrix stores from imported samples."""


@matrix_group.command("build")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--genome", required=True, help="Genome scope for the matrix store.")
@click.option("--bed-file", required=True, type=click.Path(path_type=Path), help="BED file defining scaffold extents.")
@click.option("--stb-file", required=True, type=click.Path(path_type=Path), help="STB file defining scaffold-to-genome mapping.")
@click.option("--gene-range-table", type=click.Path(path_type=Path), help="Optional gene range table for gene ANI.")
@click.option("--output-file", required=True, type=click.Path(path_type=Path), help="Output matrix store.")
@click.option("--matrix-id", default=None, help="Registry ID for this matrix. Defaults to output-file stem.")
@click.option("--overwrite", is_flag=True, help="Replace an existing matrix file/registry row.")
@click.option("--sparse", is_flag=True, help="Store matrices using ZipStrain's sparse HDF5 matrix layout.")
@click.option("--storage-mode", type=click.Choice(["bitmask", "counts"]), default=None, help="Matrix values to store. Defaults to compact bitmasks.")
@click.option("--count-dtype", type=click.Choice(["auto", "uint16", "uint32"]), default=None, help="Count dtype when --storage-mode counts is used.")
@click.option("--matrix-min-cov", type=click.IntRange(min=1), default=None, help="Per-position coverage filter embedded in the matrix. Defaults to 5 or the database's allele-mask threshold.")
@click.option("--min-coverage", type=float, default=None)
@click.option("--min-breadth", type=float, default=None)
@click.option("--min-ber", type=float, default=None)
@click.option("--min-sylph-abundance", type=float, default=None)
@click.option("--memory-limit-gb", type=float, default=16.0, show_default=True)
@click.option("--export-batch-mb", type=float, default=128.0, show_default=True, help="Approximate RAM target for each sample-matrix batch.")
@click.option("--duckdb-export-threads", type=int, default=1, show_default=True, help="DuckDB threads used while reading profile rows for matrix writing.")
def matrix_build(
    db_file: Path,
    genome: str,
    bed_file: Path,
    stb_file: Path,
    gene_range_table: Path | None,
    output_file: Path,
    matrix_id: str | None,
    overwrite: bool,
    sparse: bool,
    storage_mode: str | None,
    count_dtype: str | None,
    matrix_min_cov: int | None,
    min_coverage: float | None,
    min_breadth: float | None,
    min_ber: float | None,
    min_sylph_abundance: float | None,
    memory_limit_gb: float,
    export_batch_mb: float,
    duckdb_export_threads: int,
) -> None:
    """Build a matrix store from filtered DuckDB profile rows."""
    filters = registry.MatrixFilters(
        min_coverage=min_coverage,
        min_breadth=min_breadth,
        min_ber=min_ber,
        min_sylph_abundance=min_sylph_abundance,
    )
    try:
        with registry.connect(db_file) as conn:
            profile_storage = registry.profile_storage_config(conn)
            resolved_min_cov = (
                matrix_min_cov
                if matrix_min_cov is not None
                else profile_storage.min_cov
                if profile_storage.mode == "allele-mask"
                else 5
            )
            store = workflows.build_matrix_from_database(
                conn,
                output_file=output_file,
                genome=genome,
                bed_file=bed_file,
                stb_file=stb_file,
                gene_range_table=gene_range_table,
                filters=filters,
                overwrite=overwrite,
                matrix_id=matrix_id,
                sparse=sparse,
                storage_mode=storage_mode,
                count_dtype=count_dtype,
                min_cov=resolved_min_cov,
                memory_limit_gb=memory_limit_gb,
                export_batch_mb=export_batch_mb,
                duckdb_export_threads=duckdb_export_threads,
                logger=WorkflowLogger(),
            )
    except (FileExistsError, FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"matrix_id={store.matrix_id} wrote={store.matrix_file} profiles={store.profile_count}")


@matrix_group.command("sync-build")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--matrix-dir", required=True, type=click.Path(path_type=Path), help="Directory for per-genome HDF5 matrices.")
@click.option("--genome", "genomes", multiple=True, help="Optional genome accession/name to sync. Repeat for multiple genomes.")
@click.option("--bed-file", type=click.Path(path_type=Path), help="Optional cache-wide BED fallback file.")
@click.option("--stb-file", type=click.Path(path_type=Path), help="Optional cache-wide STB fallback file.")
@click.option("--bed-dir", type=click.Path(path_type=Path), help="Optional directory with per-genome ACCESSION.bed files.")
@click.option("--stb-dir", type=click.Path(path_type=Path), help="Optional directory with per-genome ACCESSION.stb files.")
@click.option("--gene-range-table", type=click.Path(path_type=Path), help="Optional cache-wide gene range table for gene ANI.")
@click.option("--gene-range-dir", type=click.Path(path_type=Path), help="Optional directory with per-genome ACCESSION.gene_ranges.tsv files.")
@click.option("--sparse", is_flag=True, help="Build missing matrices using ZipStrain's sparse HDF5 layout.")
@click.option("--storage-mode", type=click.Choice(["bitmask", "counts"]), default=None, help="Matrix values for newly built matrices. Defaults to compact bitmasks.")
@click.option("--count-dtype", type=click.Choice(["auto", "uint16", "uint32"]), default=None, help="Count dtype when count storage is selected.")
@click.option("--matrix-min-cov", type=click.IntRange(min=1), default=None, help="Build-time per-position coverage filter.")
@click.option("--min-coverage", type=float, default=None)
@click.option("--min-breadth", type=float, default=None)
@click.option("--min-ber", type=float, default=None)
@click.option("--min-sylph-abundance", type=float, default=None)
@click.option("--memory-limit-gb", type=float, default=None, help="Matrix build memory limit in GB. Defaults to [matrix_build].memory_limit_gb or 16.")
@click.option("--export-batch-mb", type=float, default=None, help="Approximate RAM target for each sample-matrix batch. Defaults to [matrix_build].export_batch_mb or 128.")
@click.option("--duckdb-export-threads", type=int, default=None, help="DuckDB threads used while reading profile rows for matrix writing. Defaults to [matrix_build].duckdb_export_threads or 1.")
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON stage concurrency and Slurm policy for per-genome build jobs.")
@click.option("--no-register", is_flag=True, hidden=True, help="Do not write matrix metadata back to the MetaTrawl registry.")
def matrix_sync_build(
    db_file: Path,
    matrix_dir: Path,
    genomes: tuple[str, ...],
    bed_file: Path,
    stb_file: Path,
    bed_dir: Path | None,
    stb_dir: Path | None,
    gene_range_table: Path | None,
    gene_range_dir: Path | None,
    sparse: bool,
    storage_mode: str | None,
    count_dtype: str | None,
    matrix_min_cov: int | None,
    min_coverage: float | None,
    min_breadth: float | None,
    min_ber: float | None,
    min_sylph_abundance: float | None,
    memory_limit_gb: float | None,
    export_batch_mb: float | None,
    duckdb_export_threads: int | None,
    workflow_config: Path | None,
    no_register: bool,
) -> None:
    """Build missing per-genome matrices and append newly imported samples."""
    filters = registry.MatrixFilters(
        min_coverage=min_coverage,
        min_breadth=min_breadth,
        min_ber=min_ber,
        min_sylph_abundance=min_sylph_abundance,
    )
    logger = WorkflowLogger()
    requested_genomes = list(genomes)
    try:
        with registry.connect_read_only(db_file) as conn:
            profile_storage = registry.profile_storage_config(conn)
            if requested_genomes:
                selected_genomes = requested_genomes
                genome_list_is_filtered = False
            else:
                logger.emit(step="matrix-sync-build", status="stats-start", genomes="all")
                selected_genomes = registry.eligible_genomes(
                    conn,
                    genomes=None,
                    filters=filters,
                )
                genome_list_is_filtered = True
                logger.emit(step="matrix-sync-build", status="stats-done", genomes=len(selected_genomes))
        execution_config = load_workflow_config(workflow_config, threads=1, sample_count=max(1, len(selected_genomes)))
        (
            resolved_memory_limit_gb,
            resolved_export_batch_mb,
            resolved_duckdb_export_threads,
            resolved_storage_mode,
            resolved_count_dtype,
            resolved_matrix_min_cov,
        ) = _resolve_matrix_build_options(
            execution_config,
            memory_limit_gb=memory_limit_gb,
            export_batch_mb=export_batch_mb,
            duckdb_export_threads=duckdb_export_threads,
            storage_mode=storage_mode,
            count_dtype=count_dtype,
            min_cov=matrix_min_cov,
        )
        if (
            matrix_min_cov is None
            and execution_config.matrix_build.min_cov is None
            and profile_storage.mode == "allele-mask"
        ):
            resolved_matrix_min_cov = int(profile_storage.min_cov)
        if workflow_config is not None and _should_dispatch_stage(execution_config, "matrix_build") and not no_register:
            matrix_dir.mkdir(parents=True, exist_ok=True)
            if genome_list_is_filtered:
                eligible_genomes = selected_genomes
                skipped = 0
            else:
                with registry.connect_read_only(db_file) as conn:
                    logger.emit(step="matrix-sync-build", status="stats-start", genomes=len(selected_genomes))
                    eligible_genomes = registry.eligible_genomes(
                        conn,
                        genomes=selected_genomes,
                        filters=filters,
                    )
                    logger.emit(
                        step="matrix-sync-build",
                        status="stats-done",
                        genomes=len(eligible_genomes),
                    )
                skipped = len(selected_genomes) - len(eligible_genomes)
            if not eligible_genomes:
                summary = workflows.MatrixSyncBuildSummary(
                    genomes=len(selected_genomes),
                    built=0,
                    appended=0,
                    up_to_date=0,
                    skipped=skipped,
                    failed=0,
                )
            else:
                summary = _dispatch_matrix_sync_build_jobs(
                    db_file=db_file,
                    matrix_dir=matrix_dir,
                    genomes=eligible_genomes,
                    skipped=skipped,
                    bed_file=bed_file,
                    stb_file=stb_file,
                    bed_dir=bed_dir,
                    stb_dir=stb_dir,
                    gene_range_table=gene_range_table,
                    gene_range_dir=gene_range_dir,
                    filters=filters,
                    sparse=sparse,
                    storage_mode=resolved_storage_mode,
                    count_dtype=resolved_count_dtype,
                    min_cov=resolved_matrix_min_cov,
                    memory_limit_gb=resolved_memory_limit_gb,
                    export_batch_mb=resolved_export_batch_mb,
                    duckdb_export_threads=resolved_duckdb_export_threads,
                    execution_config=execution_config,
                    logger=logger,
                )
        else:
            with registry.connect_read_only(db_file) as conn:
                summary = workflows.sync_build_matrices(
                    conn,
                    matrix_dir=matrix_dir,
                    genomes=selected_genomes,
                    bed_file=bed_file,
                    stb_file=stb_file,
                    bed_dir=bed_dir,
                    stb_dir=stb_dir,
                    gene_range_table=gene_range_table,
                    gene_range_dir=gene_range_dir,
                    filters=filters,
                    sparse=sparse,
                    storage_mode=resolved_storage_mode,
                    count_dtype=resolved_count_dtype,
                    min_cov=resolved_matrix_min_cov,
                    memory_limit_gb=resolved_memory_limit_gb,
                    export_batch_mb=resolved_export_batch_mb,
                    duckdb_export_threads=resolved_duckdb_export_threads,
                    register=False,
                    logger=logger,
                )
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"matrix-sync-build genomes={summary.genomes} built={summary.built} "
        f"appended={summary.appended} up_to_date={summary.up_to_date} "
        f"skipped={summary.skipped} failed={summary.failed}"
    )
    if summary.failed:
        raise click.ClickException("Matrix sync build completed with failures. Check the genome-level logs above.")


@matrix_group.command("append")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--matrix-id", help="Registered matrix ID.")
@click.option("--matrix-file", type=click.Path(path_type=Path), help="Registered matrix HDF5 file.")
@click.option("--memory-limit-gb", type=float, default=16.0, show_default=True)
@click.option("--export-batch-mb", type=float, default=128.0, show_default=True, help="Approximate RAM target for each sample-matrix batch.")
@click.option("--duckdb-export-threads", type=int, default=1, show_default=True, help="DuckDB threads used while reading profile rows for matrix writing.")
def matrix_append(db_file: Path, matrix_id: str | None, matrix_file: Path | None, memory_limit_gb: float, export_batch_mb: float, duckdb_export_threads: int) -> None:
    """Append newly imported complete samples to a registered matrix store."""
    try:
        with registry.connect(db_file) as conn:
            resolved_matrix_file, resolved_matrix_id = workflows.resolve_matrix_file(
                conn,
                matrix_id=matrix_id,
                matrix_file=matrix_file,
            )
            appended = workflows.append_matrix_from_database(
                conn,
                matrix_file=resolved_matrix_file,
                matrix_id=resolved_matrix_id,
                memory_limit_gb=memory_limit_gb,
                export_batch_mb=export_batch_mb,
                duckdb_export_threads=duckdb_export_threads,
                logger=WorkflowLogger(),
            )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"matrix_file={resolved_matrix_file} appended={appended}")


def _resolve_matrix_build_options(
    execution_config,
    *,
    memory_limit_gb: float | None,
    export_batch_mb: float | None,
    duckdb_export_threads: int | None,
    storage_mode: str | None,
    count_dtype: str | None,
    min_cov: int | None,
) -> tuple[float, float, int, str | None, str | None, int]:
    """Resolve matrix build options with CLI values overriding TOML values."""
    matrix_config = execution_config.matrix_build
    resolved_memory_limit_gb = memory_limit_gb if memory_limit_gb is not None else matrix_config.memory_limit_gb or 16.0
    resolved_export_batch_mb = export_batch_mb if export_batch_mb is not None else matrix_config.export_batch_mb or 128.0
    resolved_duckdb_export_threads = (
        duckdb_export_threads
        if duckdb_export_threads is not None
        else matrix_config.duckdb_export_threads or 1
    )
    if resolved_memory_limit_gb <= 0:
        raise click.ClickException("--memory-limit-gb must be positive")
    if resolved_export_batch_mb <= 0:
        raise click.ClickException("--export-batch-mb must be positive")
    if resolved_duckdb_export_threads < 1:
        raise click.ClickException("--duckdb-export-threads must be positive")
    resolved_storage_mode = storage_mode if storage_mode is not None else matrix_config.storage_mode
    resolved_count_dtype = count_dtype if count_dtype is not None else matrix_config.count_dtype
    resolved_min_cov = min_cov if min_cov is not None else matrix_config.min_cov or 5
    if resolved_storage_mode == "bitmask" and resolved_count_dtype is not None:
        raise click.ClickException("--count-dtype requires --storage-mode counts")
    return (
        resolved_memory_limit_gb,
        resolved_export_batch_mb,
        resolved_duckdb_export_threads,
        resolved_storage_mode,
        resolved_count_dtype,
        resolved_min_cov,
    )


def _resolve_matrix_compare_options(
    execution_config,
    *,
    calculate: str | None,
    genome: str | None,
    backend: str | None,
    min_cov: int | None,
    ani_method: str | None,
    memory_limit_gb: float | None,
    compare_kernel: str | None = None,
) -> tuple[str, str, str, int | None, str, float, str]:
    """Resolve matrix compare options with CLI values overriding TOML values."""
    matrix_config = execution_config.matrix_compare
    resolved_calculate = calculate or matrix_config.calculate or "all"
    resolved_ani_method = ani_method or matrix_config.ani_method or "popani"
    resolved_kernel = workflows.resolve_compare_kernel(
        compare_kernel, compare_config=matrix_config, calculate=resolved_calculate,
        ani_method=resolved_ani_method,
    )
    resolved_memory_limit_gb = (
        memory_limit_gb
        if memory_limit_gb is not None
        else matrix_config.memory_limit_gb or 16.0
    )
    return (
        resolved_calculate,
        genome or matrix_config.genome or "all",
        backend or matrix_config.backend or "numpy",
        min_cov if min_cov is not None else matrix_config.min_cov,
        resolved_ani_method,
        resolved_memory_limit_gb,
        resolved_kernel,
    )


_MATRIX_KERNEL_HELP = (
    "Comparison algorithm; overrides workflow configuration. 'anchor' (default) supports all metrics. "
    "'block' requires --calculate genome_ani and popani/conani. Legacy aliases: pairwise, gemm."
)
_MATRIX_CALCULATE_HELP = (
    "Metrics: genome_ani, gene_ani, max_identical_stretch, or all. "
    "Combine with '+'. Overrides workflow configuration."
)


@matrix_group.command("compare")
@click.option("--compare-kernel", type=click.Choice(MATRIX_COMPARE_KERNEL_CHOICES), default=None, metavar="[anchor|block]", help=_MATRIX_KERNEL_HELP)
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--matrix-id", help="Registered matrix ID.")
@click.option("--matrix-file", type=click.Path(path_type=Path), help="Registered matrix HDF5 file.")
@click.option("--output-file", required=True, type=click.Path(path_type=Path), help="Output ZipStrain compare DuckDB.")
@click.option("--calculate", default=None, help=_MATRIX_CALCULATE_HELP)
@click.option("--genome", default=None, help="Optional compare genome scope; overrides workflow configuration.")
@click.option("--backend", default=None, help="ZipStrain matrix backend; overrides workflow configuration.")
@click.option("--min-cov", type=click.IntRange(min=1), default=None, help="Minimum comparison coverage; overrides workflow configuration.")
@click.option("--ani-method", default=None, help="ANI method: popani, conani, or cosani_<threshold>.")
@click.option("--memory-limit-gb", type=float, default=None, help="Comparison memory limit; overrides workflow configuration.")
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON ZipStrain queue/executor controls.")
@click.option("--no-register", is_flag=True, hidden=True, help="Do not write compare metadata back to the MetaTrawl registry.")
def matrix_compare(db_file: Path, matrix_id: str | None, matrix_file: Path | None, output_file: Path, calculate: str | None, genome: str | None, backend: str | None, min_cov: int | None, ani_method: str | None, memory_limit_gb: float | None, workflow_config: Path | None, no_register: bool, compare_kernel: str | None) -> None:
    """Compare a registered matrix store."""
    try:
        connect = registry.connect_read_only if no_register else registry.connect
        with connect(db_file) as conn:
            resolved_matrix_file, resolved_matrix_id = workflows.resolve_matrix_file(
                conn,
                matrix_id=matrix_id,
                matrix_file=matrix_file,
            )
            execution_config = load_workflow_config(workflow_config, threads=1, sample_count=1)
            resolved_calculate, resolved_genome, resolved_backend, resolved_min_cov, resolved_ani_method, resolved_memory_limit_gb, resolved_kernel = (
                _resolve_matrix_compare_options(
                    execution_config,
                    calculate=calculate,
                    genome=genome,
                    backend=backend,
                    min_cov=min_cov,
                    ani_method=ani_method,
                    memory_limit_gb=memory_limit_gb,
                    compare_kernel=compare_kernel,
                )
            )
            compare_id = workflows.compare_matrix_file(
                conn,
                matrix_file=resolved_matrix_file,
                matrix_id=resolved_matrix_id,
                output_file=output_file,
                calculate=resolved_calculate,
                genome=resolved_genome,
                backend=resolved_backend,
                min_cov=resolved_min_cov,
                ani_method=resolved_ani_method,
                memory_limit_gb=resolved_memory_limit_gb,
                compare_config=execution_config.matrix_compare,
                compare_kernel=resolved_kernel,
                register=not no_register,
                logger=WorkflowLogger(),
            )
    except (FileNotFoundError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"compare_id={compare_id} matrix_file={resolved_matrix_file} wrote={output_file}")


@matrix_group.command("sync-compare")
@click.option("--compare-kernel", type=click.Choice(MATRIX_COMPARE_KERNEL_CHOICES), default=None, metavar="[anchor|block]", help=_MATRIX_KERNEL_HELP)
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--matrix-dir", required=True, type=click.Path(path_type=Path), help="Directory containing per-genome HDF5 matrices.")
@click.option("--compare-dir", required=True, type=click.Path(path_type=Path), help="Directory for per-genome compare DuckDB files.")
@click.option("--calculate", default=None, help=_MATRIX_CALCULATE_HELP)
@click.option("--genome", default=None, help="Optional compare genome scope; overrides workflow configuration.")
@click.option("--backend", default=None, help="ZipStrain matrix backend; overrides workflow configuration.")
@click.option("--min-cov", type=click.IntRange(min=1), default=None, help="Minimum comparison coverage; overrides workflow configuration.")
@click.option("--ani-method", default=None, help="ANI method: popani, conani, or cosani_<threshold>.")
@click.option("--memory-limit-gb", type=float, default=None, help="Comparison memory limit; overrides workflow configuration.")
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON ZipStrain queue/executor controls.")
def matrix_sync_compare(
    db_file: Path,
    matrix_dir: Path,
    compare_dir: Path,
    calculate: str | None,
    genome: str | None,
    backend: str | None,
    min_cov: int | None,
    ani_method: str | None,
    memory_limit_gb: float | None,
    workflow_config: Path | None,
    compare_kernel: str | None,
) -> None:
    """Run resumable compare for every matrix file in a directory."""
    try:
        execution_config = load_workflow_config(workflow_config, threads=1, sample_count=1)
        resolved_calculate, resolved_genome, resolved_backend, resolved_min_cov, resolved_ani_method, resolved_memory_limit_gb, resolved_kernel = (
            _resolve_matrix_compare_options(
                execution_config,
                calculate=calculate,
                genome=genome,
                backend=backend,
                min_cov=min_cov,
                ani_method=ani_method,
                memory_limit_gb=memory_limit_gb,
                compare_kernel=compare_kernel,
            )
        )
        if workflow_config is not None and _should_dispatch_stage(execution_config, "matrix_compare"):
            summary = _dispatch_matrix_sync_compare_jobs(
                db_file=db_file,
                matrix_dir=matrix_dir,
                compare_dir=compare_dir,
                calculate=resolved_calculate,
                genome=resolved_genome,
                backend=resolved_backend,
                min_cov=resolved_min_cov,
                ani_method=resolved_ani_method,
                compare_kernel=resolved_kernel,
                memory_limit_gb=resolved_memory_limit_gb,
                workflow_config=workflow_config,
                execution_config=execution_config,
                logger=WorkflowLogger(),
            )
        else:
            with registry.connect(db_file) as conn:
                summary = workflows.sync_compare_matrices(
                    conn,
                    matrix_dir=matrix_dir,
                    compare_dir=compare_dir,
                    calculate=resolved_calculate,
                    genome=resolved_genome,
                    backend=resolved_backend,
                    min_cov=resolved_min_cov,
                    ani_method=resolved_ani_method,
                    memory_limit_gb=resolved_memory_limit_gb,
                    compare_config=execution_config.matrix_compare,
                    compare_kernel=resolved_kernel,
                    logger=WorkflowLogger(),
                )
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"matrix-sync-compare matrices={summary.matrices} "
        f"compared={summary.compared} failed={summary.failed}"
    )
    if summary.failed:
        raise click.ClickException("Matrix sync compare completed with failures. Check the matrix-level logs above.")


def _should_dispatch_stage(config: WorkflowConfig, stage: str) -> bool:
    setting = config.stage(stage)
    return setting.execution == "slurm" or setting.workers > 1


def _dispatch_matrix_sync_build_jobs(
    *,
    db_file: Path,
    matrix_dir: Path,
    genomes: list[str],
    skipped: int,
    bed_file: Path | None,
    stb_file: Path | None,
    bed_dir: Path | None,
    stb_dir: Path | None,
    gene_range_table: Path | None,
    gene_range_dir: Path | None,
    filters: registry.MatrixFilters,
    sparse: bool,
    storage_mode: str | None,
    count_dtype: str | None,
    min_cov: int,
    memory_limit_gb: float,
    export_batch_mb: float,
    duckdb_export_threads: int,
    execution_config: WorkflowConfig,
    logger: WorkflowLogger,
) -> workflows.MatrixSyncBuildSummary:
    runtime = WorkflowRuntime(execution_config, state_dir=matrix_dir, logger=logger)
    stage = execution_config.stage("matrix_build")
    candidate_count = len(genomes) + skipped
    worker_count = max(1, min(len(genomes) or 1, stage.workers))
    # Under Slurm each child runs in its own allocation with its own memory
    # request, so the configured limit is already per-child. Only local workers
    # actually share one node's RAM, and only there does splitting it make sense.
    if stage.execution == "local" and worker_count > 1:
        child_memory_limit_gb = memory_limit_gb / worker_count
    else:
        child_memory_limit_gb = memory_limit_gb
    logger.emit(
        step="matrix-sync-build",
        status="dispatch-start",
        genomes=len(genomes),
        execution=stage.execution,
        workers=stage.workers,
        memory_limit_gb_per_child=f"{child_memory_limit_gb:.2f}",
    )
    built = appended = up_to_date = failed = checked = 0
    summary_index = 0
    decisions: deque[workflows.MatrixBuildDecision] = deque()
    active = {}
    status_worker_count = min(32, worker_count)
    with (
        ThreadPoolExecutor(max_workers=worker_count) as job_executor,
        ThreadPoolExecutor(max_workers=status_worker_count) as status_executor,
    ):
        while summary_index < len(genomes) or decisions or active:
            while len(active) < worker_count and (decisions or summary_index < len(genomes)):
                if not decisions:
                    chunk_stop = min(summary_index + worker_count, len(genomes))
                    genome_chunk = genomes[summary_index:chunk_stop]
                    logger.emit(
                        step="matrix-sync-build",
                        status="checking-samples",
                        first=summary_index + 1,
                        last=chunk_stop,
                        total=len(genomes),
                        active=len(active),
                    )
                    with registry.connect_read_only(db_file) as conn:
                        chunk = registry.eligible_genome_summaries(
                            conn,
                            genomes=genome_chunk,
                            filters=filters,
                        )
                    skipped += len(genome_chunk) - len(chunk)
                    decisions.extend(
                        status_executor.map(
                            lambda item: workflows.classify_matrix_sync_build(item, matrix_dir=matrix_dir),
                            chunk,
                        )
                    )
                    summary_index = chunk_stop
                    checked += len(genome_chunk)
                    logger.emit(
                        step="matrix-sync-build",
                        status="checking",
                        checked=checked,
                        total=len(genomes),
                        active=len(active),
                    )

                while decisions and len(active) < worker_count:
                    decision = decisions.popleft()
                    if decision.status == "up_to_date":
                        up_to_date += 1
                        continue
                    command = _matrix_sync_build_child_command(
                        db_file=db_file,
                        matrix_dir=matrix_dir,
                        genome=decision.genome,
                        bed_file=bed_file,
                        stb_file=stb_file,
                        bed_dir=bed_dir,
                        stb_dir=stb_dir,
                        gene_range_table=gene_range_table,
                        gene_range_dir=gene_range_dir,
                        filters=filters,
                        sparse=sparse,
                        storage_mode=storage_mode,
                        count_dtype=count_dtype,
                        min_cov=min_cov,
                        memory_limit_gb=child_memory_limit_gb,
                        export_batch_mb=export_batch_mb,
                        duckdb_export_threads=duckdb_export_threads,
                    )
                    future = job_executor.submit(
                        runtime.run,
                        "matrix_build",
                        command,
                        sample=decision.genome,
                    )
                    active[future] = decision

            if not active:
                continue
            done, _pending = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                decision = active.pop(future)
                try:
                    future.result()
                except Exception as exc:
                    failed += 1
                    logger.emit(step="matrix-sync-build", status="failed", genome=decision.genome, error=exc)
                else:
                    if decision.status == "missing":
                        built += 1
                    else:
                        appended += 1
                    logger.emit(step="matrix-sync-build", status="completed", genome=decision.genome)
    logger.emit(
        step="matrix-sync-build",
        status="dispatch-done",
        genomes=len(genomes),
        completed=built + appended,
        up_to_date=up_to_date,
        failed=failed,
    )

    return workflows.MatrixSyncBuildSummary(
        genomes=candidate_count,
        built=built,
        appended=appended,
        up_to_date=up_to_date,
        skipped=skipped,
        failed=failed,
    )


def _matrix_sync_build_child_command(
    *,
    db_file: Path,
    matrix_dir: Path,
    genome: str,
    bed_file: Path | None,
    stb_file: Path | None,
    bed_dir: Path | None,
    stb_dir: Path | None,
    gene_range_table: Path | None,
    gene_range_dir: Path | None,
    filters: registry.MatrixFilters,
    sparse: bool,
    storage_mode: str | None,
    count_dtype: str | None,
    min_cov: int,
    memory_limit_gb: float,
    export_batch_mb: float,
    duckdb_export_threads: int,
) -> list[str]:
    command = [
        "metatrawl",
        "matrix",
        "sync-build",
        "--db",
        str(db_file),
        "--matrix-dir",
        str(matrix_dir),
        "--genome",
        genome,
        "--memory-limit-gb",
        str(memory_limit_gb),
        "--export-batch-mb",
        str(export_batch_mb),
        "--duckdb-export-threads",
        str(duckdb_export_threads),
        "--no-register",
    ]
    if sparse:
        command.append("--sparse")
    if storage_mode is not None:
        command.extend(["--storage-mode", storage_mode])
    if count_dtype is not None:
        command.extend(["--count-dtype", count_dtype])
    command.extend(["--matrix-min-cov", str(min_cov)])
    _append_path_option(command, "--bed-file", bed_file)
    _append_path_option(command, "--stb-file", stb_file)
    _append_path_option(command, "--bed-dir", bed_dir)
    _append_path_option(command, "--stb-dir", stb_dir)
    _append_path_option(command, "--gene-range-table", gene_range_table)
    _append_path_option(command, "--gene-range-dir", gene_range_dir)
    _append_float_option(command, "--min-coverage", filters.min_coverage)
    _append_float_option(command, "--min-breadth", filters.min_breadth)
    _append_float_option(command, "--min-ber", filters.min_ber)
    _append_float_option(command, "--min-sylph-abundance", filters.min_sylph_abundance)
    return command


def _dispatch_matrix_sync_compare_jobs(
    *,
    db_file: Path,
    matrix_dir: Path,
    compare_dir: Path,
    calculate: str,
    genome: str,
    backend: str,
    min_cov: int | None,
    ani_method: str,
    compare_kernel: str,
    memory_limit_gb: float,
    workflow_config: Path,
    execution_config: WorkflowConfig,
    logger: WorkflowLogger,
) -> workflows.MatrixSyncCompareSummary:
    matrix_files = workflows.discover_matrix_files(matrix_dir)
    compare_dir.mkdir(parents=True, exist_ok=True)
    runtime = WorkflowRuntime(execution_config, state_dir=compare_dir, logger=logger)
    stage = execution_config.stage("matrix_compare")
    logger.emit(
        step="matrix-sync-compare",
        status="dispatch-start",
        matrices=len(matrix_files),
        execution=stage.execution,
        workers=stage.workers,
    )
    compared = failed = 0
    with ThreadPoolExecutor(max_workers=max(1, min(len(matrix_files) or 1, stage.workers))) as executor:
        futures = {}
        for matrix_file in matrix_files:
            output_file = compare_dir / f"{matrix_file.stem}.duckdb"
            command = [
                "metatrawl",
                "matrix",
                "compare",
                "--db",
                str(db_file),
                "--matrix-file",
                str(matrix_file),
                "--output-file",
                str(output_file),
                "--calculate",
                calculate,
                "--genome",
                genome,
                "--backend",
                backend,
                "--ani-method",
                ani_method,
                "--compare-kernel",
                compare_kernel,
                "--memory-limit-gb",
                str(memory_limit_gb),
                "--workflow-config",
                str(workflow_config),
                "--no-register",
            ]
            if min_cov is not None:
                command.extend(["--min-cov", str(min_cov)])
            futures[executor.submit(runtime.run, "matrix_compare", command, sample=matrix_file.stem)] = matrix_file
        for future in as_completed(futures):
            matrix_file = futures[future]
            try:
                future.result()
            except Exception as exc:
                failed += 1
                logger.emit(step="matrix-sync-compare", status="failed", matrix=matrix_file, error=exc)
            else:
                compared += 1
                logger.emit(step="matrix-sync-compare", status="compared", matrix=matrix_file)
    logger.emit(step="matrix-sync-compare", status="dispatch-done", matrices=len(matrix_files), compared=compared, failed=failed)
    return workflows.MatrixSyncCompareSummary(matrices=len(matrix_files), compared=compared, failed=failed)


def _append_path_option(command: list[str], option: str, value: Path | None) -> None:
    if value is not None:
        command.extend([option, str(value)])


def _append_float_option(command: list[str], option: str, value: float | None) -> None:
    if value is not None:
        command.extend([option, str(value)])


@cli.group("view")
def view_group() -> None:
    """Explore generated MetaTrawl analysis bundles."""


@view_group.command("genomes")
@click.option(
    "--view-dir",
    required=True,
    type=click.Path(path_type=Path),
    help="Directory generated by sync-genome-views.",
)
@click.option("--host", default="127.0.0.1", show_default=True, help="Interface on which to serve the viewer.")
@click.option("--port", default=8766, show_default=True, type=click.IntRange(min=0, max=65535))
@click.option("--open/--no-open", "open_browser", default=True, show_default=True, help="Open the viewer in the default browser.")
def view_genomes(view_dir: Path, host: str, port: int, open_browser: bool) -> None:
    """Serve the interactive genome atlas generated by sync-genome-views."""
    try:
        server = viewer.create_genome_view_server(view_dir, host=host, port=port)
    except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    actual_host, actual_port = server.server_address[:2]
    browser_host = "127.0.0.1" if actual_host in {"0.0.0.0", "::"} else actual_host
    url = f"http://{browser_host}:{actual_port}/"
    click.echo(f"METATRAWL step=view-genomes status=ready url={url} view_dir={Path(view_dir).resolve()}")
    click.echo("Press Ctrl-C to stop the viewer.")
    if open_browser:
        click.launch(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        click.echo("\nMETATRAWL step=view-genomes status=stopped")
    finally:
        server.server_close()


@cli.command("sync-genome-views")
@click.option("--db", "db_file", required=True, type=click.Path(path_type=Path), help="MetaTrawl DuckDB registry.")
@click.option("--compare-dir", required=True, type=click.Path(path_type=Path), help="Directory containing per-genome compare DuckDB files.")
@click.option("--view-dir", required=True, type=click.Path(path_type=Path), help="Directory for self-contained per-genome view bundles.")
@click.option("--genome", "genomes", multiple=True, help="Optional genome to sync. Repeat for multiple genomes.")
@click.option("--min-comp-len", type=click.IntRange(min=0), default=None, help="Minimum shared positions used for clustering; default 10000 or [genome_view].")
@click.option("--impute-ani", type=click.FloatRange(min=0, max=100), default=None, help="ANI assigned to missing comparisons; default 97 or [genome_view].")
@click.option("--max-null-fraction", type=click.FloatRange(min=0, max=1), default=None, help="Maximum missing-comparison fraction per sample; default 0.2 or [genome_view].")
@click.option("--max-null-samples", type=click.IntRange(min=0), default=None, help="Optional absolute missing-comparison limit, overriding the fraction.")
@click.option("--linkage-method", type=click.Choice(genome_views.SUPPORTED_LINKAGE_METHODS), default=None, help="Linkage method; default average or [genome_view].")
@click.option("--neighbor-k", type=click.IntRange(min=1), default=None, help="Nearest neighbors retained per sample; default 20 or [genome_view].")
@click.option("--clonal-cluster-threshold", type=click.FloatRange(min=0, max=100), default=None, help="Default 99.93 or [genome_view].")
@click.option("--strain-cluster-threshold", type=click.FloatRange(min=0, max=100), default=None, help="Default 99.8 or [genome_view].")
@click.option("--workflow-config", type=click.Path(path_type=Path), help="TOML/JSON execution policy for per-genome view jobs.")
@click.option("--force", is_flag=True, help="Rebuild view bundles even when their inputs and parameters are unchanged.")
@click.option("--local-child", is_flag=True, hidden=True, help="Run selected genomes directly without redispatching.")
def sync_genome_views(
    db_file: Path,
    compare_dir: Path,
    view_dir: Path,
    genomes: tuple[str, ...],
    min_comp_len: int | None,
    impute_ani: float | None,
    max_null_fraction: float | None,
    max_null_samples: int | None,
    linkage_method: str | None,
    neighbor_k: int | None,
    clonal_cluster_threshold: float | None,
    strain_cluster_threshold: float | None,
    workflow_config: Path | None,
    force: bool,
    local_child: bool,
) -> None:
    """Create full clustermap, dendrogram, network, and stats files per genome."""
    try:
        compare_files = genome_views.discover_compare_databases(compare_dir, list(genomes) or None)
        execution_config = load_workflow_config(
            workflow_config,
            threads=1,
            sample_count=max(1, len(compare_files)),
        )
        options = _resolve_genome_view_options(
            execution_config,
            min_comp_len=min_comp_len,
            impute_ani=impute_ani,
            max_null_fraction=max_null_fraction,
            max_null_samples=max_null_samples,
            linkage_method=linkage_method,
            neighbor_k=neighbor_k,
            clonal_cluster_threshold=clonal_cluster_threshold,
            strain_cluster_threshold=strain_cluster_threshold,
        )
        if workflow_config is not None and _should_dispatch_stage(execution_config, "genome_view") and not local_child:
            summary = _dispatch_genome_view_jobs(
                db_file=db_file,
                compare_dir=compare_dir,
                view_dir=view_dir,
                compare_files=compare_files,
                options=options,
                force=force,
                execution_config=execution_config,
                logger=WorkflowLogger(),
            )
        else:
            summary = genome_views.sync_genome_views(
                db_file=db_file,
                compare_dir=compare_dir,
                view_dir=view_dir,
                genomes=list(genomes) or None,
                options=options,
                force=force,
                logger=WorkflowLogger(),
            )
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"genome-views-sync genomes={summary.genomes} ready={summary.ready} "
        f"generated={summary.generated} up_to_date={summary.up_to_date} "
        f"skipped={summary.skipped} failed={summary.failed}"
    )
    if summary.failed:
        raise click.ClickException("Genome view sync completed with failures. Check the genome-level logs above.")


def _resolve_genome_view_options(
    execution_config: WorkflowConfig,
    *,
    min_comp_len: int | None,
    impute_ani: float | None,
    max_null_fraction: float | None,
    max_null_samples: int | None,
    linkage_method: str | None,
    neighbor_k: int | None,
    clonal_cluster_threshold: float | None,
    strain_cluster_threshold: float | None,
) -> genome_views.GenomeViewOptions:
    """Resolve genome-view CLI values over TOML values and built-in defaults."""
    configured = execution_config.genome_view
    defaults = genome_views.GenomeViewOptions()
    resolved_fraction = (
        max_null_fraction
        if max_null_fraction is not None
        else configured.max_null_fraction
        if configured.max_null_fraction is not None
        else defaults.max_null_fraction
    )
    if max_null_samples is not None:
        resolved_samples = max_null_samples
    elif max_null_fraction is not None:
        resolved_samples = None
    else:
        resolved_samples = configured.max_null_samples
    options = genome_views.GenomeViewOptions(
        min_comp_len=(
            min_comp_len
            if min_comp_len is not None
            else configured.min_comp_len
            if configured.min_comp_len is not None
            else defaults.min_comp_len
        ),
        impute_ani=(
            impute_ani
            if impute_ani is not None
            else configured.impute_ani
            if configured.impute_ani is not None
            else defaults.impute_ani
        ),
        max_null_fraction=resolved_fraction,
        max_null_samples=resolved_samples,
        linkage_method=linkage_method or configured.linkage_method or defaults.linkage_method,
        neighbor_k=neighbor_k or configured.neighbor_k or defaults.neighbor_k,
        clonal_cluster_threshold=(
            clonal_cluster_threshold
            if clonal_cluster_threshold is not None
            else configured.clonal_cluster_threshold
            if configured.clonal_cluster_threshold is not None
            else defaults.clonal_cluster_threshold
        ),
        strain_cluster_threshold=(
            strain_cluster_threshold
            if strain_cluster_threshold is not None
            else configured.strain_cluster_threshold
            if configured.strain_cluster_threshold is not None
            else defaults.strain_cluster_threshold
        ),
    )
    options.validate()
    return options


def _dispatch_genome_view_jobs(
    *,
    db_file: Path,
    compare_dir: Path,
    view_dir: Path,
    compare_files: list[Path],
    options: genome_views.GenomeViewOptions,
    force: bool,
    execution_config: WorkflowConfig,
    logger: WorkflowLogger,
) -> genome_views.GenomeViewSyncSummary:
    view_dir.mkdir(parents=True, exist_ok=True)
    runtime = WorkflowRuntime(execution_config, state_dir=view_dir, logger=logger)
    stage = execution_config.stage("genome_view")
    logger.emit(
        step="sync-genome-views",
        status="dispatch-start",
        genomes=len(compare_files),
        execution=stage.execution,
        workers=stage.workers,
    )
    completed = failed = 0
    with ThreadPoolExecutor(max_workers=max(1, min(len(compare_files) or 1, stage.workers))) as executor:
        futures = {}
        for compare_file in compare_files:
            genome = compare_file.stem
            command = _genome_view_child_command(
                db_file=db_file,
                compare_dir=compare_dir,
                view_dir=view_dir,
                genome=genome,
                options=options,
                force=force,
            )
            futures[executor.submit(runtime.run, "genome_view", command, sample=genome)] = genome
        for future in as_completed(futures):
            genome = futures[future]
            try:
                future.result()
            except Exception as exc:
                failed += 1
                logger.emit(step="sync-genome-views", status="failed", genome=genome, error=exc)
            else:
                completed += 1
                logger.emit(step="sync-genome-views", status="ready", genome=genome)
    logger.emit(
        step="sync-genome-views",
        status="dispatch-done",
        genomes=len(compare_files),
        ready=completed,
        failed=failed,
    )
    genome_views.write_view_catalog(view_dir)
    return genome_views.GenomeViewSyncSummary(
        genomes=len(compare_files),
        ready=completed,
        generated=0,
        up_to_date=0,
        skipped=0,
        failed=failed,
    )


def _genome_view_child_command(
    *,
    db_file: Path,
    compare_dir: Path,
    view_dir: Path,
    genome: str,
    options: genome_views.GenomeViewOptions,
    force: bool,
) -> list[str]:
    command = [
        "metatrawl",
        "sync-genome-views",
        "--db",
        str(db_file),
        "--compare-dir",
        str(compare_dir),
        "--view-dir",
        str(view_dir),
        "--genome",
        genome,
        "--min-comp-len",
        str(options.min_comp_len),
        "--impute-ani",
        str(options.impute_ani),
        "--max-null-fraction",
        str(options.max_null_fraction),
        "--linkage-method",
        options.linkage_method,
        "--neighbor-k",
        str(options.neighbor_k),
        "--clonal-cluster-threshold",
        str(options.clonal_cluster_threshold),
        "--strain-cluster-threshold",
        str(options.strain_cluster_threshold),
        "--local-child",
    ]
    if options.max_null_samples is not None:
        command.extend(["--max-null-samples", str(options.max_null_samples)])
    if force:
        command.append("--force")
    return command


@cli.command("status")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path), help="MetaTrawl DuckDB registry.")
def status(db_file: Path) -> None:
    """Show high-level registry counts."""
    with registry.connect_read_only(db_file) as conn:
        counts = registry.registry_status(conn)
        click.echo(f"scope={provenance.database_scope(conn) or 'unknown'}")
    for key, value in counts.items():
        click.echo(f"{key}={value}")


def _checks(db_file, gene_calling_engine):
    if not db_file and not gene_calling_engine:
        return healthcheck.collect_checks()
    engine = _selected_caller(db_file, gene_calling_engine)
    tools = tuple(t for t in healthcheck.REQUIRED_EXECUTABLES if t != "prodigal")
    return healthcheck.collect_checks(executables=tools + engine.required_executables())


@cli.command("test")
@_cache_scope_options
def test(db_file, gene_calling_engine) -> None:
    """Report installed tools and Python packages used by MetaTrawl workflows."""
    healthcheck.render_checks(_checks(db_file, gene_calling_engine), console=Console())


@cli.command("check")
@_cache_scope_options
def check(db_file, gene_calling_engine) -> None:
    """Fail unless all dependencies needed by MetaTrawl are available."""
    checks = _checks(db_file, gene_calling_engine)
    healthcheck.render_checks(checks, console=Console())
    try:
        healthcheck.assert_dependencies(checks)
    except healthcheck.DependencyCheckError as exc:
        raise click.ClickException(str(exc)) from exc


def _write_remaining_csv(output_file: Path, run_ids: list[str]) -> None:
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["run_id"])
        writer.writeheader()
        for run_id in run_ids:
            writer.writerow({"run_id": run_id})


def _read_remaining_csv(input_file: Path) -> list[str]:
    with input_file.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "run_id" not in reader.fieldnames:
            raise click.UsageError("remaining CSV must contain a run_id column")
        return [row["run_id"] for row in reader if row.get("run_id")]


def _read_sra_input_csv(input_file: Path) -> list[str]:
    with input_file.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "Run" not in reader.fieldnames:
            raise click.UsageError("SRA input CSV must contain a Run column")
        run_ids = [
            str(row["Run"]).strip()
            for row in reader
            if row.get("Run") and str(row["Run"]).strip()
        ]
    if not run_ids:
        raise click.UsageError("SRA input CSV contains no Run values")
    return run_ids


def _read_local_read_input_csv(input_file: Path) -> list[registry.SampleInput]:
    required = {"sample_id", "read_1", "read_2"}
    with input_file.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise click.UsageError("Local-read input CSV is empty")
        missing = required - set(reader.fieldnames)
        if missing:
            raise click.UsageError(
                "Local-read input CSV missing required columns: "
                + ", ".join(sorted(missing))
            )
        inputs: list[registry.SampleInput] = []
        for line_number, row in enumerate(reader, start=2):
            sample_id = str(row.get("sample_id") or "").strip()
            read_1 = str(row.get("read_1") or "").strip()
            read_2 = str(row.get("read_2") or "").strip()
            if not sample_id:
                raise click.UsageError(
                    f"Local-read input CSV has an empty sample_id at line {line_number}"
                )
            if not read_1:
                raise click.UsageError(
                    f"Local-read input CSV has an empty read_1 at line {line_number}"
                )
            inputs.append(
                registry.SampleInput(
                    sample_id=sample_id,
                    input_type="local",
                    read_1_file=Path(read_1),
                    read_2_file=Path(read_2) if read_2 else None,
                )
            )
    if not inputs:
        raise click.UsageError("Local-read input CSV contains no samples")
    return inputs


def _read_profile_manifest(manifest: Path) -> list[registry.ProfileBundle]:
    required = {"run_id", "profile_file", "genome_stats_file", "sylph_abundance_file"}
    with manifest.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise click.UsageError("Profile manifest is empty.")
        missing = required - set(reader.fieldnames)
        if missing:
            raise click.UsageError(f"Profile manifest missing required columns: {', '.join(sorted(missing))}")
        return [
            registry.ProfileBundle(
                run_id=row["run_id"],
                profile_file=Path(row["profile_file"]),
                genome_stats_file=Path(row["genome_stats_file"]),
                gene_stats_file=Path(row["gene_stats_file"]) if row.get("gene_stats_file") else None,
                sylph_abundance_file=Path(row["sylph_abundance_file"]),
                provenance_file=Path(row["provenance_file"]) if row.get("provenance_file") else None,
                gene_info_file=Path(row["gene_info_file"]) if row.get("gene_info_file") else None,
                reference_codons_file=Path(row["reference_codons_file"]) if row.get("reference_codons_file") else None,
                codon_counts_file=Path(row["codon_counts_file"]) if row.get("codon_counts_file") else None,
            )
            for row in reader
        ]


def _print_rows(rows: list[dict[str, object]], *, columns: list[str], title: str) -> None:
    console = Console()
    table = Table(title=title)
    for column in columns:
        table.add_column(column)
    for row in rows:
        table.add_row(*(str(row.get(column, "")) for column in columns))
    console.print(table)


@cli.group("database")
def database_group() -> None:
    """Inspect schema versions, profiling contracts, and provenance history."""


cli.add_command(database_group, "db")


@database_group.command("migrate")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path))
def database_migrate(db_file: Path) -> None:
    """Upgrade v2 metadata in place. Older MetaTrawl writers cannot use schema v3."""
    with duckdb.connect(str(db_file)) as conn:
        changed = provenance.migrate_v2(conn)
        click.echo(f"schema_version=3 scope={provenance.database_scope(conn)} migrated={changed}")


@database_group.command("info")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path))
def database_info(db_file: Path) -> None:
    """Show database identity and contracts without modifying the database."""
    try:
        with registry.connect_read_only(db_file) as conn:
            click.echo(json.dumps(provenance.describe(conn), indent=2, sort_keys=True))
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc


@database_group.command("contract-template")
@click.option("--db", "db_file", type=click.Path(exists=True, path_type=Path))
@click.option("--workflow-config", type=click.Path(exists=True, path_type=Path))
def database_contract_template(workflow_config: Path | None, db_file: Path | None) -> None:
    """Print effective settings for this installation, not inferred historical settings."""
    config = load_workflow_config(workflow_config, threads=1, sample_count=1)
    scope = "prokaryotic"
    if db_file:
        with registry.connect_read_only(db_file) as conn:
            scope = provenance.database_scope(conn)
    click.echo(json.dumps(provenance.profiling_contract(config.profile, scope=scope), indent=2, sort_keys=True))


@database_group.command("history")
@click.option("--db", "db_file", required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--limit", default=50, type=click.IntRange(min=1))
def database_history(db_file: Path, limit: int) -> None:
    """Show recent overrides and provenance replacements."""
    with registry.connect_read_only(db_file) as conn:
        if not provenance.table_exists(conn, "provenance_events"):
            click.echo("[]")
            return
        rows = conn.execute("SELECT created_at, sample_id, workflow_run_id, kind, details_json FROM provenance_events ORDER BY created_at DESC LIMIT ?", [limit]).fetchall()
        click.echo(json.dumps([dict(time=r[0], sample=r[1], run=r[2], kind=r[3], details=json.loads(r[4])) for r in rows], indent=2))


if __name__ == "__main__":
    cli()
