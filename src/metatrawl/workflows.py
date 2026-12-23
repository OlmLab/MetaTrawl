"""Workflow adapters for MetaTrawl."""

from __future__ import annotations

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import asdict, dataclass
import errno
import hashlib
import json
import os
from pathlib import Path
import queue
import re
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory
import threading
import time
from typing import Callable
import uuid

import polars as pl

from metatrawl import allele_mask
from metatrawl.alignment import Bowtie2AlignmentEngine, get_alignment_engine, split_alignment_reads
from metatrawl import cache
from metatrawl import db
from metatrawl import healthcheck
from metatrawl import matrix_hdf5
from metatrawl import provenance
from metatrawl.gene_calling import get_gene_calling_engine
from metatrawl.references import LocalReferenceResolver, NCBIAssemblyResolver, Resolution, reference_id
from metatrawl.config import (
    MATRIX_COMPARE_KERNEL_DEFAULT,
    MatrixCompareConfig,
    ProfileConfig,
    ProfileImportConfig,
    WorkflowConfig,
    normalize_matrix_compare_kernel,
)
from metatrawl.execution import WorkflowRuntime
from metatrawl.staging import StageIO, staging_path
from metatrawl.logging import ThrottledMatrixLogger, WorkflowLogger
from metatrawl.sylph import numeric_column, read_sylph_table


SYLPH_GENOME_COLUMNS = ["Genome_file", "genome_file", "genome", "Genome", "Reference", "reference", "target"]
SYLPH_ABUNDANCE_COLUMNS = ["eff_cov", "genome_cov", "abundance", "relative_abundance", "rel_abundance", "Taxonomic_abundance"]


@dataclass(frozen=True)
class SyncSummary:
    """High-level result for one MetaTrawl sync run."""

    requested: int
    imported: int
    skipped: int
    failed: int
    cleaned_files: int


@dataclass(frozen=True)
class FixedReferenceContext:
    """Immutable shared profiling assets derived from user-supplied references."""

    reference: cache.PreparedReference
    bed_file: Path
    gene_range_table: Path
    null_model_file: Path
    profiling_contract_file: Path
    reference_key: str


@dataclass(frozen=True)
class _ProfileImportItem:
    run_id: str
    bundle: db.ProfileBundle
    size_bytes: int


_IMPORT_STOP = object()
_IMPORT_HEARTBEAT_SECONDS = 60.0


class _ProfileBundleImporter:
    """Import published bundles through one byte-bounded DuckDB writer."""

    def __init__(
        self,
        *,
        db_file: Path,
        output_dir: Path,
        cache_dir: Path,
        config: ProfileImportConfig,
        cleanup_outputs: bool,
        logger: WorkflowLogger,
        allow_incompatible_profiles: bool = False,
        workflow_run_id: str | None = None,
    ) -> None:
        self.db_file = Path(db_file)
        self.output_dir = Path(output_dir)
        self.cache_dir = Path(cache_dir)
        self.config = config
        self.cleanup_outputs = cleanup_outputs
        self.logger = logger
        self.allow_incompatible_profiles = allow_incompatible_profiles
        self.workflow_run_id = workflow_run_id
        # One cache for the importer's whole lifetime: reference segments are
        # immutable once written, so decoding them per sample was pure repeat work.
        self.reference_cache = allele_mask.AlleleMaskWriteCache()
        self.imported = 0
        self.cleaned_files = 0
        self.failures: dict[str, str] = {}
        self._queue: queue.Queue[_ProfileImportItem | object] = queue.Queue()
        self._capacity = threading.Condition()
        self._pending_samples = 0
        self._pending_bytes = 0
        self._closed = False
        self._fatal_error: BaseException | None = None
        self._thread = threading.Thread(
            target=self._run,
            name="metatrawl-profile-importer",
            daemon=True,
        )
        self._thread.start()

    def submit(self, run_id: str) -> None:
        """Queue one durable output bundle, blocking only for backpressure."""
        bundle = discover_profile_bundle(output_dir=self.output_dir, run_id=run_id)
        item = _ProfileImportItem(
            run_id=run_id,
            bundle=bundle,
            size_bytes=_profile_bundle_size(bundle),
        )
        max_bytes = int(self.config.queue_max_gb * 1024**3)
        with self._capacity:
            while (
                self._pending_samples >= self.config.queue_max_samples
                or (
                    self._pending_samples > 0
                    and self._pending_bytes + item.size_bytes > max_bytes
                )
            ):
                self._raise_if_failed()
                self._capacity.wait(timeout=0.5)
            self._raise_if_failed()
            if self._closed:
                raise RuntimeError("Profile importer is already closed.")
            self._pending_samples += 1
            self._pending_bytes += item.size_bytes
            pending_samples = self._pending_samples
            pending_gb = self._pending_bytes / 1024**3
        self._queue.put(item)
        self.logger.emit(
            sample=run_id,
            step="import",
            status="queued",
            queued_samples=pending_samples,
            queued_gb=f"{pending_gb:.2f}",
        )

    def finish(self) -> None:
        """Drain all queued bundles and propagate an importer-thread failure."""
        with self._capacity:
            self._closed = True
        self._queue.put(_IMPORT_STOP)
        self._thread.join()
        self._raise_if_failed()

    def _raise_if_failed(self) -> None:
        if self._fatal_error is not None:
            raise RuntimeError(f"Profile importer stopped unexpectedly: {self._fatal_error}") from self._fatal_error

    def _run(self) -> None:
        carry: _ProfileImportItem | None = None
        stopping = False
        try:
            with db.connect(self.db_file) as conn:
                while not stopping or carry is not None:
                    if carry is None:
                        queued = self._queue.get()
                        if queued is _IMPORT_STOP:
                            break
                        carry = queued  # type: ignore[assignment]
                    batch = [carry]
                    carry = None
                    batch_bytes = batch[0].size_bytes
                    deadline = time.monotonic() + self.config.batch_wait_seconds
                    while len(batch) < self.config.batch_max_samples and not stopping:
                        timeout = max(0.0, deadline - time.monotonic())
                        try:
                            queued = self._queue.get(timeout=timeout)
                        except queue.Empty:
                            break
                        if queued is _IMPORT_STOP:
                            stopping = True
                            break
                        candidate = queued  # type: ignore[assignment]
                        max_batch_bytes = int(self.config.batch_max_gb * 1024**3)
                        if batch_bytes + candidate.size_bytes > max_batch_bytes:
                            carry = candidate
                            break
                        batch.append(candidate)
                        batch_bytes += candidate.size_bytes
                    self._import_batch(conn, batch)
        except BaseException as exc:
            self._fatal_error = exc
        finally:
            with self._capacity:
                self._capacity.notify_all()

    def _import_batch(self, conn, items: list[_ProfileImportItem]) -> None:
        started_at = time.monotonic()
        self.logger.emit(
            step="import",
            status="batch-start",
            samples=len(items),
            input_gb=f"{sum(item.size_bytes for item in items) / 1024**3:.2f}",
        )
        heartbeat_stop = threading.Event()
        heartbeat = threading.Thread(
            target=self._emit_batch_heartbeat,
            args=(heartbeat_stop, started_at, len(items)),
            name="metatrawl-import-heartbeat",
            daemon=True,
        )
        heartbeat.start()
        try:
            db.import_profile_bundles(
                conn,
                [item.bundle for item in items],
                cache_dir=self.cache_dir,
                reference_cache=self.reference_cache,
                allow_incompatible_profiles=self.allow_incompatible_profiles,
                workflow_run_id=self.workflow_run_id,
            )
        except Exception as batch_error:
            if len(items) > 1:
                self.logger.emit(
                    step="import",
                    status="batch-retry-individual",
                    samples=len(items),
                    error=batch_error,
                )
                for item in items:
                    self._import_one(conn, item)
                return
            self._record_failure(items[0], batch_error)
            return
        finally:
            heartbeat_stop.set()
            heartbeat.join()
        self.logger.emit(
            step="import",
            status="batch-done",
            samples=len(items),
            batch_elapsed=f"{time.monotonic() - started_at:.1f}s",
        )
        for item in items:
            self._record_success(item)

    def _emit_batch_heartbeat(
        self,
        stop: threading.Event,
        started_at: float,
        sample_count: int,
    ) -> None:
        while not stop.wait(_IMPORT_HEARTBEAT_SECONDS):
            self.logger.emit(
                step="import",
                status="batch-active",
                samples=sample_count,
                batch_elapsed=f"{time.monotonic() - started_at:.1f}s",
            )

    def _import_one(self, conn, item: _ProfileImportItem) -> None:
        try:
            db.import_profile_bundle(
                conn,
                item.bundle,
                cache_dir=self.cache_dir,
                reference_cache=self.reference_cache,
                allow_incompatible_profiles=self.allow_incompatible_profiles,
                workflow_run_id=self.workflow_run_id,
            )
        except Exception as exc:
            self._record_failure(item, exc)
        else:
            self._record_success(item)

    def _record_success(self, item: _ProfileImportItem) -> None:
        self.imported += 1
        self.logger.emit(sample=item.run_id, step="import", status="done", imported=self.imported)
        if self.cleanup_outputs:
            try:
                removed = cleanup_profile_bundle(item.bundle)
            except OSError as exc:
                self.logger.emit(sample=item.run_id, step="cleanup", status="failed", error=exc)
            else:
                self.cleaned_files += removed
                self.logger.emit(sample=item.run_id, step="cleanup", status="done", removed_files=removed)
        self._release(item)

    def _record_failure(self, item: _ProfileImportItem, exc: BaseException) -> None:
        self.failures[item.run_id] = str(exc)
        self.logger.emit(sample=item.run_id, step="import", status="failed", error=exc)
        self._release(item)

    def _release(self, item: _ProfileImportItem) -> None:
        with self._capacity:
            self._pending_samples -= 1
            self._pending_bytes -= item.size_bytes
            self._capacity.notify_all()


@dataclass(frozen=True)
class MatrixFileContext:
    """Metadata read directly from a ZipStrain HDF5 matrix store."""

    matrix_file: Path
    genome: str
    storage_layout: str
    sample_ids: tuple[str, ...]
    filters: db.MatrixFilters


@dataclass(frozen=True)
class MatrixFileBuildStatus:
    """Compact resumable-build state read without touching matrix values."""

    state: str
    committed_count: int
    required_count: int
    required_digest: str
    legacy_required_catalog: bool


@dataclass(frozen=True)
class MatrixBuildDecision:
    """One genome's action after comparing stats and HDF5 checkpoints."""

    genome: str
    matrix_file: Path
    status: str
    expected_count: int
    expected_digest: str


@dataclass(frozen=True)
class MatrixSyncBuildSummary:
    """Result from converging all per-genome matrix files."""

    genomes: int
    built: int
    appended: int
    up_to_date: int
    skipped: int
    failed: int


@dataclass(frozen=True)
class MatrixSyncCompareSummary:
    """Result from converging compare databases for matrix files."""

    matrices: int
    compared: int
    failed: int


def build_matrix_from_database(
    conn,
    *,
    output_file: Path,
    genome: str,
    bed_file: Path,
    stb_file: Path,
    filters: db.MatrixFilters,
    overwrite: bool = False,
    matrix_id: str | None = None,
    storage_mode: str | None = None,
    count_dtype: str | None = None,
    min_cov: int = matrix_hdf5.MATRIX_BUILD_MIN_COV,
    gene_range_table: Path | None = None,
    memory_limit_gb: float = 16.0,
    export_batch_mb: float = 128.0,
    duckdb_export_threads: int = 1,
    sparse: bool = False,
    register: bool = True,
    logger: WorkflowLogger | None = None,
) -> db.MatrixStore:
    """Build a ZipStrain matrix store from DuckDB profile rows."""
    logger = logger or WorkflowLogger()
    sample_ids = db.eligible_sample_ids(conn, genome=genome, filters=filters)
    if not sample_ids:
        raise ValueError("No complete samples passed the matrix build filters.")

    output_file = Path(output_file)
    if output_file.exists() and not overwrite:
        raise FileExistsError(f"Matrix output already exists: {output_file}")
    output_file.parent.mkdir(parents=True, exist_ok=True)

    chosen_matrix_id = matrix_id or output_file.stem

    logger.emit(step="matrix-build", status="building", samples=len(sample_ids), genome=genome, sparse=sparse)
    summary = matrix_hdf5.build_matrix_hdf5_from_duckdb(
        conn,
        sample_ids=sample_ids,
        output_file=output_file,
        genome=genome,
        bed_file=bed_file,
        stb_file=stb_file,
        gene_range_table=gene_range_table,
        count_dtype=count_dtype,
        storage_mode=storage_mode,
        min_cov=min_cov,
        memory_limit_gb=memory_limit_gb,
        export_batch_mb=export_batch_mb,
        duckdb_threads=duckdb_export_threads,
        sparse=sparse,
        progress_callback=ThrottledMatrixLogger("MATRIX-BUILD"),
    )
    exported_sample_ids = sample_ids

    if register:
        store = db.register_matrix_store(
            conn,
            matrix_id=chosen_matrix_id,
            genome=genome,
            matrix_file=output_file,
            profile_count=len(exported_sample_ids),
            storage_layout="sparse" if sparse else "dense",
            sample_ids=exported_sample_ids,
            filters=filters,
            overwrite=True,
        )
    else:
        store = db.MatrixStore(
            matrix_id=chosen_matrix_id,
            genome=genome,
            matrix_file=output_file,
            profile_count=len(exported_sample_ids),
            storage_layout="sparse" if sparse else "dense",
        )
    _write_matrix_hdf5_metatrawl_metadata(output_file, filters=filters)
    logger.emit(step="matrix-build", status="done", matrix_id=chosen_matrix_id, samples=len(exported_sample_ids))
    return store


def append_matrix_from_database(
    conn,
    *,
    matrix_file: Path,
    matrix_id: str | None = None,
    memory_limit_gb: float = 16.0,
    export_batch_mb: float = 128.0,
    duckdb_export_threads: int = 1,
    filters: db.MatrixFilters | None = None,
    register: bool = True,
    logger: WorkflowLogger | None = None,
) -> int:
    """Append newly imported complete samples into a matrix store HDF5 file."""
    logger = logger or WorkflowLogger()
    context = read_matrix_file_context(matrix_file)
    matrix_label = matrix_id or str(context.matrix_file)
    existing_sample_ids = set(context.sample_ids)
    active_filters = filters or context.filters
    required_sample_ids = (
        db.completed_sample_ids(conn)
        if context.genome == "all"
        else db.eligible_sample_ids(
            conn,
            genome=context.genome,
            filters=active_filters,
        )
    )
    removed_sample_ids = sorted(existing_sample_ids - set(required_sample_ids))
    if removed_sample_ids:
        raise ValueError(
            "The current matrix filters remove samples already stored in the matrix; "
            f"rebuild {context.matrix_file}. Removed samples include: "
            + ", ".join(removed_sample_ids[:20])
            + (" ..." if len(removed_sample_ids) > 20 else "")
        )
    sample_ids = [sample_id for sample_id in required_sample_ids if sample_id not in existing_sample_ids]

    logger.emit(
        step="matrix-append",
        status="appending",
        matrix=matrix_label,
        samples=len(sample_ids),
        required=len(required_sample_ids),
    )
    matrix_hdf5.append_matrix_hdf5_from_duckdb(
        conn,
        sample_ids=sample_ids,
        required_sample_ids=required_sample_ids,
        matrix_hdf5_file=context.matrix_file,
        memory_limit_gb=memory_limit_gb,
        export_batch_mb=export_batch_mb,
        duckdb_threads=duckdb_export_threads,
        progress_callback=ThrottledMatrixLogger("MATRIX-APPEND"),
    )
    exported_sample_ids = sample_ids
    if exported_sample_ids and register and matrix_id is not None and db.get_matrix_store(conn, matrix_id) is not None:
        db.add_matrix_store_samples(conn, matrix_id=matrix_id, sample_ids=exported_sample_ids)
        db.update_matrix_profile_count(conn, matrix_id=matrix_id)
    if filters is not None:
        _write_matrix_hdf5_metatrawl_metadata(context.matrix_file, filters=active_filters)
    logger.emit(step="matrix-append", status="done", matrix=matrix_label, samples=len(exported_sample_ids))
    return len(exported_sample_ids)


def sync_build_matrices(
    conn,
    *,
    matrix_dir: Path,
    genomes: list[str] | None = None,
    bed_file: Path | None = None,
    stb_file: Path | None = None,
    bed_dir: Path | None = None,
    stb_dir: Path | None = None,
    gene_range_table: Path | None = None,
    gene_range_dir: Path | None = None,
    filters: db.MatrixFilters | None = None,
    sparse: bool = False,
    storage_mode: str | None = None,
    count_dtype: str | None = None,
    min_cov: int = matrix_hdf5.MATRIX_BUILD_MIN_COV,
    memory_limit_gb: float = 16.0,
    export_batch_mb: float = 128.0,
    duckdb_export_threads: int = 1,
    register: bool = True,
    logger: WorkflowLogger | None = None,
) -> MatrixSyncBuildSummary:
    """Build or append one matrix per genome represented in complete samples."""
    logger = logger or WorkflowLogger()
    filters = filters or db.MatrixFilters()
    matrix_dir = Path(matrix_dir)
    matrix_dir.mkdir(parents=True, exist_ok=True)
    selected_genomes = _dedupe_preserving_order(genomes) if genomes is not None else db.genomes_with_complete_samples(conn)
    logger.emit(step="matrix-sync-build", status="start", genomes=len(selected_genomes), matrix_dir=matrix_dir)

    candidate_count = len(selected_genomes)
    built = appended = up_to_date = skipped = failed = 0
    plan = plan_matrix_sync_build(
        conn,
        matrix_dir=matrix_dir,
        genomes=selected_genomes,
        filters=filters,
        logger=logger,
    )
    selected_genomes = plan.pending
    up_to_date = len(plan.up_to_date)
    skipped = len(plan.skipped)
    for genome in plan.up_to_date:
        logger.emit(step="matrix-sync-build", status="up-to-date", genome=genome, source="hdf5")
    for genome in plan.skipped:
        logger.emit(step="matrix-sync-build", status="skipped", genome=genome, error="no eligible samples")
    for genome in selected_genomes:
        matrix_file = matrix_file_for_genome(matrix_dir, genome)
        logger.emit(step="matrix-sync-build", status="genome-start", genome=genome, matrix=matrix_file)
        try:
            if matrix_file.exists():
                try:
                    appended_count = append_matrix_from_database(
                        conn,
                        matrix_file=matrix_file,
                        memory_limit_gb=memory_limit_gb,
                        export_batch_mb=export_batch_mb,
                        duckdb_export_threads=duckdb_export_threads,
                        filters=filters,
                        register=register,
                        logger=logger,
                    )
                except ValueError as exc:
                    if "No new complete samples" not in str(exc):
                        raise
                    up_to_date += 1
                    logger.emit(
                        step="matrix-sync-build",
                        status="up-to-date",
                        genome=genome,
                        matrix=matrix_file,
                    )
                else:
                    appended += 1
                    logger.emit(
                        step="matrix-sync-build",
                        status="appended",
                        genome=genome,
                        matrix=matrix_file,
                        samples=appended_count,
                    )
            else:
                store = build_matrix_from_database(
                    conn,
                    output_file=matrix_file,
                    genome=genome,
                    bed_file=_per_genome_file_or_fallback(
                        genome=genome,
                        directory=bed_dir,
                        suffix=".bed",
                        fallback=bed_file,
                    ),
                    stb_file=_per_genome_file_or_fallback(
                        genome=genome,
                        directory=stb_dir,
                        suffix=".stb",
                        fallback=stb_file,
                    ),
                    gene_range_table=_gene_range_table_for_genome(
                        genome=genome,
                        gene_range_dir=gene_range_dir,
                        fallback=gene_range_table,
                    ),
                    filters=filters,
                    sparse=sparse,
                    storage_mode=storage_mode,
                    count_dtype=count_dtype,
                    min_cov=min_cov,
                    memory_limit_gb=memory_limit_gb,
                    export_batch_mb=export_batch_mb,
                    duckdb_export_threads=duckdb_export_threads,
                    register=register,
                    logger=logger,
                )
                built += 1
                logger.emit(
                    step="matrix-sync-build",
                    status="built",
                    genome=genome,
                    matrix=matrix_file,
                    samples=store.profile_count,
                )
        except ValueError as exc:
            if "No complete samples passed" in str(exc):
                skipped += 1
                logger.emit(step="matrix-sync-build", status="skipped", genome=genome, matrix=matrix_file, error=exc)
                continue
            failed += 1
            logger.emit(step="matrix-sync-build", status="failed", genome=genome, matrix=matrix_file, error=exc)
        except Exception as exc:
            failed += 1
            logger.emit(step="matrix-sync-build", status="failed", genome=genome, matrix=matrix_file, error=exc)

    logger.emit(
        step="matrix-sync-build",
        status="done",
        genomes=candidate_count,
        built=built,
        appended=appended,
        up_to_date=up_to_date,
        skipped=skipped,
        failed=failed,
    )
    return MatrixSyncBuildSummary(
        genomes=candidate_count,
        built=built,
        appended=appended,
        up_to_date=up_to_date,
        skipped=skipped,
        failed=failed,
    )


def sync_compare_matrices(
    conn,
    *,
    matrix_dir: Path,
    compare_dir: Path,
    calculate: str = "all",
    genome: str = "all",
    backend: str = "numpy",
    min_cov: int | None = None,
    ani_method: str = "popani",
    memory_limit_gb: float = 16.0,
    compare_config: MatrixCompareConfig | None = None,
    compare_kernel: str | None = None,
    logger: WorkflowLogger | None = None,
) -> MatrixSyncCompareSummary:
    """Run resumable compare for every HDF5 matrix file in a directory."""
    logger = logger or WorkflowLogger()
    selected_kernel = resolve_compare_kernel(
        compare_kernel, compare_config=compare_config, calculate=calculate, ani_method=ani_method,
    )
    matrix_files = discover_matrix_files(matrix_dir)
    compare_dir = Path(compare_dir)
    compare_dir.mkdir(parents=True, exist_ok=True)
    logger.emit(step="matrix-sync-compare", status="start", matrices=len(matrix_files), matrix_dir=matrix_dir)

    compared = failed = 0
    for matrix_file in matrix_files:
        output_file = compare_dir / f"{matrix_file.stem}.duckdb"
        logger.emit(step="matrix-sync-compare", status="matrix-start", matrix=matrix_file, output=output_file)
        try:
            compare_matrix_file(
                conn,
                matrix_file=matrix_file,
                output_file=output_file,
                calculate=calculate,
                genome=genome,
                backend=backend,
                min_cov=min_cov,
                ani_method=ani_method,
                memory_limit_gb=memory_limit_gb,
                compare_config=compare_config,
                compare_kernel=selected_kernel,
                logger=logger,
            )
            compared += 1
            logger.emit(step="matrix-sync-compare", status="compared", matrix=matrix_file, output=output_file)
        except Exception as exc:
            failed += 1
            logger.emit(step="matrix-sync-compare", status="failed", matrix=matrix_file, output=output_file, error=exc)

    logger.emit(step="matrix-sync-compare", status="done", matrices=len(matrix_files), compared=compared, failed=failed)
    return MatrixSyncCompareSummary(matrices=len(matrix_files), compared=compared, failed=failed)


def discover_matrix_files(matrix_dir: Path) -> list[Path]:
    """Return HDF5-like matrix files from a matrix directory."""
    matrix_dir = Path(matrix_dir)
    if not matrix_dir.is_dir():
        raise FileNotFoundError(f"Matrix directory does not exist: {matrix_dir}")
    suffixes = {".h5", ".hdf5", ".hd5"}
    return sorted(path for path in matrix_dir.iterdir() if path.is_file() and path.suffix.lower() in suffixes)


def matrix_file_for_genome(matrix_dir: Path, genome: str) -> Path:
    """Map a genome to its per-genome matrix store path.

    The build, the dispatch planner, and the registry all have to agree on this
    name, so it lives in one place rather than being spelled out at each site.
    """
    return Path(matrix_dir) / f"{_safe_file_stem(genome)}.h5"


def _safe_file_stem(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_") or "matrix"


def _dedupe_preserving_order(values: list[str]) -> list[str]:
    seen: set[str] = set()
    result: list[str] = []
    for value in values:
        clean = value.strip()
        if clean and clean not in seen:
            seen.add(clean)
            result.append(clean)
    return result


def _per_genome_file_or_fallback(*, genome: str, directory: Path | None, suffix: str, fallback: Path | None) -> Path:
    if directory is None:
        if fallback is None:
            raise FileNotFoundError(f"No per-genome {suffix} directory or fallback file was provided for genome: {genome}")
        return fallback
    candidate = Path(directory) / f"{_safe_file_stem(genome)}{suffix}"
    if candidate.exists():
        return candidate
    if fallback is not None:
        return fallback
    raise FileNotFoundError(f"Missing per-genome matrix requirement file: {candidate}")


def _gene_range_table_for_genome(*, genome: str, gene_range_dir: Path | None, fallback: Path | None) -> Path | None:
    if gene_range_dir is None:
        return fallback
    candidate = Path(gene_range_dir) / f"{_safe_file_stem(genome)}.gene_ranges.tsv"
    return candidate if candidate.exists() else fallback


def resolve_matrix_store(conn, *, matrix_id: str | None = None, matrix_file: Path | None = None) -> db.MatrixStore:
    """Resolve a matrix store from either its registry ID or its file path."""
    if (matrix_id is None) == (matrix_file is None):
        raise ValueError("Provide exactly one of matrix_id or matrix_file.")
    if matrix_id is not None:
        store = db.get_matrix_store(conn, matrix_id)
        if store is None:
            raise ValueError(f"Unknown matrix ID: {matrix_id}")
        return store
    assert matrix_file is not None
    store = db.get_matrix_store_by_file(conn, matrix_file)
    if store is None:
        raise ValueError(
            f"Matrix file is not registered in MetaTrawl: {matrix_file}. "
            "Build it with `metatrawl matrix build` first."
        )
    return store


def resolve_matrix_file(conn, *, matrix_id: str | None = None, matrix_file: Path | None = None) -> tuple[Path, str | None]:
    """Resolve a matrix file from either a path or a legacy registry ID."""
    if (matrix_id is None) == (matrix_file is None):
        raise ValueError("Provide exactly one of matrix_id or matrix_file.")
    if matrix_file is not None:
        return Path(matrix_file), None
    assert matrix_id is not None
    store = db.get_matrix_store(conn, matrix_id)
    if store is None:
        raise ValueError(f"Unknown matrix ID: {matrix_id}")
    return store.matrix_file, store.matrix_id


def resolve_compare_kernel(
    compare_kernel: str | None,
    *,
    compare_config: MatrixCompareConfig | None,
    calculate: str,
    ani_method: str,
) -> str:
    """Resolve the kernel and reject unsupported block combinations before dispatch."""
    if compare_kernel is None and compare_config is not None:
        compare_kernel = compare_config.compare_kernel
    kernel = normalize_matrix_compare_kernel(
        MATRIX_COMPARE_KERNEL_DEFAULT if compare_kernel is None else compare_kernel
    )
    if kernel == "block":
        from zipstrain.matrix_pairs import parse_matrix_ani_method, parse_matrix_calculations

        if parse_matrix_calculations(normalize_calculations(calculate)) != ("ani",):
            raise ValueError(
                "The block kernel requires --calculate genome_ani; gene ANI and "
                "maximum identical stretch require --compare-kernel anchor."
            )
        if parse_matrix_ani_method(ani_method)[0] not in ("popani", "conani"):
            raise ValueError(
                "The block kernel supports only popani or conani; use "
                "--compare-kernel anchor for other ANI methods."
            )
    return kernel


def normalize_calculations(calculate: str) -> str:
    """Translate MetaTrawl 1.x configuration spellings to ZipStrain V2 names."""
    aliases = {"ani": "genome_ani", "gene": "gene_ani", "ibs": "max_identical_stretch"}
    value = "+".join(aliases.get(token.strip().lower(), token.strip().lower())
                     for token in calculate.replace(",", "+").split("+") if token.strip())
    tokens = set(value.split("+"))
    if "gene_selection" in tokens:
        raise ValueError("Matrix sync currently supports genome_ani, gene_ani and max_identical_stretch; "
                         "use the Python pair.gene_selection() API for dN/dS and pN/pS from retained codons.")
    if not tokens <= {"all", "genome_ani", "gene_ani", "max_identical_stretch"}:
        raise ValueError("Unknown matrix calculation; use genome_ani, gene_ani, max_identical_stretch or all")
    return value


def _matrix_compare_kwargs(*, compare_kernel, compare_config, calculate, ani_method):
    values = compare_config.kwargs() if compare_config is not None else {}
    kernel = resolve_compare_kernel(
        compare_kernel, compare_config=compare_config, calculate=calculate, ani_method=ani_method,
    )
    values["compare_kernel"] = kernel
    return kernel, values


def compare_matrix_from_registry(
    conn,
    *,
    matrix_id: str,
    output_file: Path,
    calculate: str = "all",
    genome: str = "all",
    backend: str = "numpy",
    min_cov: int | None = None,
    ani_method: str = "popani",
    memory_limit_gb: float = 16.0,
    compare_kernel: str | None = None,
    compare_config: MatrixCompareConfig | None = None,
    logger: WorkflowLogger | None = None,
) -> str:
    """Run ZipStrain matrix compare for a registered matrix store."""
    logger = logger or WorkflowLogger()
    store = db.get_matrix_store(conn, matrix_id)
    if store is None:
        raise ValueError(f"Unknown matrix ID: {matrix_id}")
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    from zipstrain import matrix_pairs as mp

    selected_kernel, compare_kwargs = _matrix_compare_kwargs(
        compare_kernel=compare_kernel, compare_config=compare_config,
        calculate=calculate, ani_method=ani_method,
    )
    logger.emit(step="matrix-compare", status="start", matrix_id=matrix_id, calculate=calculate, compare_kernel=selected_kernel)
    mp.matrix_compare(
        matrix_db_file=store.matrix_file,
        output_file=output_file,
        min_cov=min_cov,
        ani_method=ani_method,
        genome=genome,
        memory_limit_gb=memory_limit_gb,
        backend=backend,
        calculate=normalize_calculations(calculate),
        **compare_kwargs,
    )
    compare_id = output_file.stem
    db.register_matrix_compare(
        conn,
        compare_id=compare_id,
        matrix_id=matrix_id,
        compare_db_file=output_file,
        calculate=calculate,
    )
    logger.emit(step="matrix-compare", status="done", matrix_id=matrix_id, compare_id=compare_id)
    return compare_id


def compare_matrix_file(
    conn,
    *,
    matrix_file: Path,
    output_file: Path,
    calculate: str = "all",
    genome: str = "all",
    backend: str = "numpy",
    min_cov: int | None = None,
    ani_method: str = "popani",
    memory_limit_gb: float = 16.0,
    matrix_id: str | None = None,
    compare_config: MatrixCompareConfig | None = None,
    compare_kernel: str | None = None,
    register: bool = True,
    logger: WorkflowLogger | None = None,
) -> str:
    """Run ZipStrain matrix compare using the HDF5 file as the durable handle."""
    logger = logger or WorkflowLogger()
    context = read_matrix_file_context(matrix_file)
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    from zipstrain import matrix_pairs as mp

    selected_kernel, compare_kwargs = _matrix_compare_kwargs(
        compare_kernel=compare_kernel, compare_config=compare_config,
        calculate=calculate, ani_method=ani_method,
    )
    logger.emit(step="matrix-compare", status="start", matrix=context.matrix_file, calculate=calculate, compare_kernel=selected_kernel)
    mp.matrix_compare(
        matrix_db_file=context.matrix_file,
        output_file=output_file,
        min_cov=min_cov,
        ani_method=ani_method,
        genome=genome,
        memory_limit_gb=memory_limit_gb,
        backend=backend,
        calculate=normalize_calculations(calculate),
        **compare_kwargs,
    )
    compare_id = output_file.stem
    if register:
        db.register_matrix_compare(
            conn,
            compare_id=compare_id,
            matrix_id=matrix_id or str(context.matrix_file),
            compare_db_file=output_file,
            calculate=calculate,
        )
    logger.emit(step="matrix-compare", status="done", matrix=context.matrix_file, compare_id=compare_id)
    return compare_id


def read_matrix_file_context(matrix_file: Path) -> MatrixFileContext:
    """Read matrix metadata and materialized samples from a ZipStrain HDF5 store."""
    path = Path(matrix_file).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Matrix store file does not exist: {path}")
    h5py = _import_h5py()
    with h5py.File(str(path), "r") as handle:
        if "metadata" not in handle:
            raise ValueError(f"Matrix store is missing metadata group: {path}")
        metadata = {str(key): str(value) for key, value in handle["metadata"].attrs.items()}
        genome = metadata.get("genome_scope", "all")
        layout = metadata.get("layout", "dense")
        if "samples" not in handle or "sample_name" not in handle["samples"]:
            sample_ids: tuple[str, ...] = ()
        else:
            sample_dataset = handle["samples"]["sample_name"]
            committed_count = int(
                handle.attrs.get(
                    matrix_hdf5.MATRIX_COMMITTED_SAMPLE_COUNT_ATTR,
                    sample_dataset.shape[0],
                )
            )
            if committed_count < 0 or committed_count > int(sample_dataset.shape[0]):
                raise ValueError(f"Matrix store has an invalid committed sample count: {path}")
            sample_ids = tuple(
                _decode_hdf5_value(value)
                for value in sample_dataset[:committed_count]
            )
        filters = db.MatrixFilters(
            min_coverage=_optional_float_metadata(metadata, "metatrawl_min_coverage"),
            min_breadth=_optional_float_metadata(metadata, "metatrawl_min_breadth"),
            min_ber=_optional_float_metadata(metadata, "metatrawl_min_ber"),
            min_sylph_abundance=_optional_float_metadata(metadata, "metatrawl_min_sylph_abundance"),
        )
    return MatrixFileContext(
        matrix_file=path,
        genome=genome,
        storage_layout=layout,
        sample_ids=sample_ids,
        filters=filters,
    )


@dataclass(frozen=True)
class MatrixBuildPlan:
    """Genome work derived only from filtered stats and HDF5 membership."""

    missing: tuple[str, ...]
    behind: tuple[str, ...]
    up_to_date: tuple[str, ...]
    skipped: tuple[str, ...]

    @property
    def pending(self) -> list[str]:
        """Genomes needing work, missing matrices first so they dispatch first."""
        return [*self.missing, *self.behind]


def plan_matrix_sync_build(
    conn,
    *,
    matrix_dir: Path,
    genomes: list[str],
    filters: db.MatrixFilters,
    logger: WorkflowLogger | None = None,
) -> MatrixBuildPlan:
    """Plan builds from compact genome-stat summaries and HDF5 checkpoints."""
    logger = logger or WorkflowLogger()
    matrix_dir = Path(matrix_dir)
    missing: list[str] = []
    behind: list[str] = []
    up_to_date: list[str] = []
    skipped: list[str] = []
    logger.emit(step="matrix-sync-build", status="stats-start", genomes=len(genomes))
    summaries = db.eligible_genome_summaries(conn, genomes=genomes, filters=filters)
    logger.emit(step="matrix-sync-build", status="stats-done", genomes=len(summaries))
    eligible_genomes = {summary.genome for summary in summaries}
    skipped.extend(genome for genome in genomes if genome not in eligible_genomes)
    for checked, summary in enumerate(summaries, start=1):
        decision = classify_matrix_sync_build(summary, matrix_dir=matrix_dir)
        if decision.status == "missing":
            missing.append(summary.genome)
        elif decision.status == "behind":
            behind.append(summary.genome)
        else:
            up_to_date.append(summary.genome)
        if checked % 100 == 0 or checked == len(summaries):
            logger.emit(
                step="matrix-sync-build",
                status="checking",
                checked=checked,
                total=len(summaries),
            )
    logger.emit(
        step="matrix-sync-build",
        status="planned",
        candidates=len(genomes),
        missing=len(missing),
        behind=len(behind),
        up_to_date=len(up_to_date),
        skipped=len(skipped),
    )
    return MatrixBuildPlan(
        missing=tuple(missing),
        behind=tuple(behind),
        up_to_date=tuple(up_to_date),
        skipped=tuple(skipped),
    )


def read_matrix_file_build_status(matrix_file: Path, *, upgrade_legacy: bool = True) -> MatrixFileBuildStatus:
    """Read compact completion metadata, upgrading older complete matrices once."""
    path = Path(matrix_file).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Matrix store file does not exist: {path}")
    h5py = _import_h5py()
    mode = "r+" if upgrade_legacy else "r"
    with h5py.File(str(path), mode) as handle:
        if "samples" not in handle or "sample_name" not in handle["samples"]:
            raise ValueError(f"Matrix store is missing its sample catalog: {path}")
        sample_dataset = handle["samples"]["sample_name"]
        sample_count = int(sample_dataset.shape[0])
        has_state = matrix_hdf5.MATRIX_BUILD_STATE_ATTR in handle.attrs
        has_committed = matrix_hdf5.MATRIX_COMMITTED_SAMPLE_COUNT_ATTR in handle.attrs
        if has_state != has_committed:
            raise ValueError(f"Matrix store has incomplete checkpoint metadata: {path}")
        state = (
            _decode_hdf5_value(handle.attrs[matrix_hdf5.MATRIX_BUILD_STATE_ATTR])
            if has_state
            else matrix_hdf5.MATRIX_BUILD_STATE_COMPLETE
        )
        committed_count = (
            int(handle.attrs[matrix_hdf5.MATRIX_COMMITTED_SAMPLE_COUNT_ATTR])
            if has_committed
            else sample_count
        )
        if committed_count < 0 or committed_count > sample_count:
            raise ValueError(f"Matrix store has an invalid committed sample count: {path}")
        if state == matrix_hdf5.MATRIX_BUILD_STATE_COMPLETE and committed_count != sample_count:
            raise ValueError(f"Completed matrix has uncommitted sample rows: {path}")

        has_required_count = matrix_hdf5.MATRIX_REQUIRED_SAMPLE_COUNT_ATTR in handle.attrs
        has_required_digest = matrix_hdf5.MATRIX_REQUIRED_SAMPLE_DIGEST_ATTR in handle.attrs
        required_dataset = handle["samples"].get(matrix_hdf5.MATRIX_REQUIRED_SAMPLE_DATASET)
        if has_required_count != has_required_digest or has_required_count != (required_dataset is not None):
            raise ValueError(f"Matrix store has incomplete required-sample metadata: {path}")
        legacy = not has_required_count
        if legacy:
            committed_names = [
                _decode_hdf5_value(value)
                for value in sample_dataset[:committed_count]
            ]
            required_count = committed_count
            required_digest = matrix_hdf5.sample_id_set_digest(committed_names)
            if upgrade_legacy:
                matrix_hdf5.set_required_sample_catalog(handle, committed_names, h5py_module=h5py)
                if not has_state:
                    handle.attrs[matrix_hdf5.MATRIX_BUILD_STATE_ATTR] = state
                    handle.attrs[matrix_hdf5.MATRIX_COMMITTED_SAMPLE_COUNT_ATTR] = committed_count
                handle.flush()
        else:
            required_count = int(handle.attrs[matrix_hdf5.MATRIX_REQUIRED_SAMPLE_COUNT_ATTR])
            required_digest = _decode_hdf5_value(
                handle.attrs[matrix_hdf5.MATRIX_REQUIRED_SAMPLE_DIGEST_ATTR]
            )
            if required_count != int(required_dataset.shape[0]):
                raise ValueError(f"Matrix required-sample count does not match its catalog: {path}")
        return MatrixFileBuildStatus(
            state=state,
            committed_count=committed_count,
            required_count=required_count,
            required_digest=required_digest,
            legacy_required_catalog=legacy,
        )


def classify_matrix_sync_build(
    summary: db.GenomeEligibilitySummary,
    *,
    matrix_dir: Path,
) -> MatrixBuildDecision:
    """Classify one genome without reading any matrix or profile-position values."""
    matrix_file = matrix_file_for_genome(matrix_dir, summary.genome)
    if not matrix_file.exists():
        status = "missing"
    else:
        try:
            checkpoint = read_matrix_file_build_status(matrix_file)
        except (OSError, ValueError):
            status = "behind"
        else:
            status = (
                "up_to_date"
                if checkpoint.state == matrix_hdf5.MATRIX_BUILD_STATE_COMPLETE
                and checkpoint.committed_count == checkpoint.required_count
                and checkpoint.required_count == summary.sample_count
                and checkpoint.required_digest == summary.sample_digest
                else "behind"
            )
    return MatrixBuildDecision(
        genome=summary.genome,
        matrix_file=matrix_file,
        status=status,
        expected_count=summary.sample_count,
        expected_digest=summary.sample_digest,
    )


def _write_matrix_hdf5_metatrawl_metadata(matrix_file: Path, *, filters: db.MatrixFilters) -> None:
    h5py = _import_h5py()
    with h5py.File(str(Path(matrix_file).expanduser().resolve()), "r+") as handle:
        metadata = handle.require_group("metadata")
        metadata.attrs["metatrawl_min_coverage"] = _metadata_float(filters.min_coverage)
        metadata.attrs["metatrawl_min_breadth"] = _metadata_float(filters.min_breadth)
        metadata.attrs["metatrawl_min_ber"] = _metadata_float(filters.min_ber)
        metadata.attrs["metatrawl_min_sylph_abundance"] = _metadata_float(filters.min_sylph_abundance)


def _import_h5py():
    try:
        import h5py  # type: ignore
    except ImportError as exc:
        raise RuntimeError("HDF5 matrix operations require h5py. Install MetaTrawl with matrix dependencies.") from exc
    return h5py


def _decode_hdf5_value(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _metadata_float(value: float | None) -> str:
    return "" if value is None else str(value)


def _optional_float_metadata(metadata: dict[str, str], key: str) -> float | None:
    value = metadata.get(key)
    if value in (None, ""):
        return None
    return float(value)


def _fixed_reference_mode(
    *,
    reference_genome: Path | None,
    reference_genome_genes: Path | None,
    reference_stb: Path | None,
) -> bool:
    values = {
        "--reference-genome": reference_genome,
        "--reference-genome-genes": reference_genome_genes,
        "--reference-stb": reference_stb,
    }
    if not any(value is not None for value in values.values()):
        return False
    missing = [option for option, value in values.items() if value is None]
    if missing:
        raise ValueError(
            "Fixed-reference profiling requires --reference-genome, "
            "--reference-genome-genes, and --reference-stb together; missing: "
            + ", ".join(missing)
        )
    return True


def _prepare_fixed_reference_context(
    *,
    reference_genome: Path | None,
    reference_genome_genes: Path | None,
    reference_stb: Path | None,
    cache_dir: Path,
    runtime: WorkflowRuntime,
    logger: WorkflowLogger,
    alignment_engine: str = "bowtie2",
    profile_config: ProfileConfig | None = None,
) -> FixedReferenceContext | None:
    """Prepare one content-addressed reference and index shared by all samples."""
    if not _fixed_reference_mode(
        reference_genome=reference_genome,
        reference_genome_genes=reference_genome_genes,
        reference_stb=reference_stb,
    ):
        return None
    assert reference_genome is not None
    assert reference_genome_genes is not None
    assert reference_stb is not None
    sources = {
        "reference": Path(reference_genome).expanduser().resolve(),
        "genes": Path(reference_genome_genes).expanduser().resolve(),
        "stb": Path(reference_stb).expanduser().resolve(),
    }
    for label, path in sources.items():
        if not _valid_file(path):
            raise FileNotFoundError(f"Fixed-reference {label} file is missing or empty: {path}")
    source_hashes = {label: _sha256_file(path) for label, path in sources.items()}
    engine = get_alignment_engine(alignment_engine)
    cache_settings = {"sources": source_hashes, "null_model": provenance.null_model_settings(profile_config),
                      "profile_generation": 2}
    # Reference assets and indices are separate across profile generations/aligners.
    if engine.name != "bowtie2":
        cache_settings["alignment"] = engine.scientific_contract()
    digest = hashlib.sha256(json.dumps(cache_settings, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    root = Path(cache_dir) / "fixed_references" / digest
    cached = _fixed_reference_context_from_dir(root, digest, alignment_engine=engine.name)
    if cached is not None:
        logger.emit(step="fixed-reference", status="cached", reference_key=digest, path=root)
        return cached

    root.parent.mkdir(parents=True, exist_ok=True)
    temporary = root.with_name(f".{digest}.{uuid.uuid4().hex}.tmp")
    temporary.mkdir(parents=True)
    sample = f"fixed-reference-{digest[:12]}"
    logger.emit(step="fixed-reference", status="preparing", reference_key=digest, path=root)
    try:
        staged_reference = temporary / "reference.fna"
        staged_genes = temporary / "genes.fna"
        staged_stb = temporary / "reference.stb"
        _atomic_copy(sources["reference"], staged_reference)
        _atomic_copy(sources["genes"], staged_genes)
        _atomic_copy(sources["stb"], staged_stb)
        assets_dir = temporary / "profiling_assets"
        runtime.run(
            "prepare_profile",
            [
                "zipstrain",
                "utilities",
                "prepare_profiling",
                *provenance.null_model_options(profile_config),
                "--reference-fasta",
                str(staged_reference),
                "--gene-fasta",
                str(staged_genes),
                "--stb-file",
                str(staged_stb),
                "--output-dir",
                str(assets_dir),
            ],
            sample=sample,
        )
        shared_reference = assets_dir / "reference.fasta"
        required_assets = (
            shared_reference,
            assets_dir / "genomes_bed_file.bed",
            assets_dir / "gene_info.parquet",
            assets_dir / "reference_codons.parquet",
            assets_dir / "null_model.parquet",
            assets_dir / "profiling_contract.json",
        )
        missing = [str(path) for path in required_assets if not _valid_file(path)]
        if missing:
            raise RuntimeError("Fixed-reference preparation did not produce: " + ", ".join(missing))
        _ensure_reference_fai(
            profile_work=assets_dir,
            run_id=sample,
            logger=logger,
            runtime=runtime,
        )
        engine.prepare_index(runtime, shared_reference, sample=sample)
        if not engine.index_complete(shared_reference):
            raise RuntimeError(f"Fixed-reference {engine.name} index is incomplete: {shared_reference}")
        (temporary / "manifest.json").write_text(
            json.dumps(
                {
                    "reference_key": digest,
                    "source_files": {label: str(path) for label, path in sources.items()},
                    "sha256": source_hashes,
                    "alignment_engine": engine.name,
                },
                indent=2,
                sort_keys=True,
            )
            + "\n"
        )
        (temporary / ".ready").write_text("ready\n")
        if root.exists():
            cached = _fixed_reference_context_from_dir(root, digest, alignment_engine=engine.name)
            if cached is None:
                raise RuntimeError(f"Fixed-reference cache is incomplete: {root}")
            shutil.rmtree(temporary)
            return cached
        temporary.replace(root)
    except Exception:
        shutil.rmtree(temporary, ignore_errors=True)
        raise
    prepared = _fixed_reference_context_from_dir(root, digest, alignment_engine=engine.name)
    if prepared is None:
        raise RuntimeError(f"Fixed-reference cache publication failed: {root}")
    logger.emit(step="fixed-reference", status="ready", reference_key=digest, path=root)
    return prepared


def _fixed_reference_context_from_dir(
    root: Path, reference_key: str, *, alignment_engine: str = "bowtie2",
) -> FixedReferenceContext | None:
    assets = root / "profiling_assets"
    reference_fasta = assets / "reference.fasta"
    required = (
        root / ".ready",
        root / "genes.fna",
        root / "reference.stb",
        reference_fasta,
        assets / "genomes_bed_file.bed",
        assets / "gene_info.parquet",
        assets / "reference_codons.parquet",
        assets / "null_model.parquet",
        assets / "profiling_contract.json",
        Path(str(reference_fasta) + ".fai"),
    )
    if not all(_valid_file(path) for path in required) or not get_alignment_engine(alignment_engine).index_complete(reference_fasta):
        return None
    return FixedReferenceContext(
        reference=cache.PreparedReference(
            reference_fasta=reference_fasta,
            gene_fasta=root / "genes.fna",
            stb_file=root / "reference.stb",
        ),
        bed_file=assets / "genomes_bed_file.bed",
        gene_range_table=assets / "gene_info.parquet",
        null_model_file=assets / "null_model.parquet",
        profiling_contract_file=assets / "profiling_contract.json",
        reference_key=reference_key,
    )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


@dataclass(frozen=True)
class ReferencePlan:
    contract: dict
    sylph_sha256: str | None
    directory: Path | None

    @property
    def scope(self):
        return self.contract["scope"]


def _reference_plan(conn, profile, *, sylph_db, reference_dir, fixed, logger):
    if fixed and (reference_dir or profile.gene_calling_engine):
        raise ValueError("Fixed references bypass reference resolution and gene calling. "
                         "Remove --reference-dir and gene_calling_engine.")
    contract = provenance.profiling_contract(profile, scope=provenance.database_scope(conn), fixed=fixed)
    digest = None
    if not fixed and sylph_db is not None:
        path = _resolve_existing_sylph_db(sylph_db)
        logger.emit(step="sylph-db", status="hashing", path=path)
        digest = provenance.sha256_file(path)
        logger.emit(step="sylph-db", status="hashed", sha256=digest)
    return ReferencePlan(contract, digest, reference_dir)


def _workflow_cache(cache_dir, config, runtime, logger, plan, resolutions, allow):
    engine = get_gene_calling_engine(plan.scope, config.profile.gene_calling_engine)

    def download(accession, output, **kwargs):
        cache.download_genome_with_datasets(
            accession, output, **kwargs,
            command_runner=lambda cmd: runtime.run("genome_download", cmd, sample=accession))

    resolver = (LocalReferenceResolver(plan.directory) if plan.directory is not None
                else NCBIAssemblyResolver(download))

    def call_genes(genome, output):
        # Keep local crash retries, without multiplying configured stage retries.
        stage = config.stage("gene_calling")
        retry_delays = () if stage.retries or stage.execution == "slurm" else cache.PRODIGAL_RETRY_DELAYS
        cache.run_gene_caller(
            genome, output, engine=engine, threads=runtime.threads("gene_calling"),
            retry_delays=retry_delays,
            command_runner=lambda command: launch_caller(command, genome, output),
        )

    def launch_caller(command, genome, output):
        # Probe on the compute node: the coordinator may have a different environment.
        checks = [f"command -v {shlex.quote(tool)} >/dev/null || "
                  f"{{ echo {shlex.quote('Gene caller requires ' + tool + ' in PATH')} >&2; exit 127; }}"
                  for tool in engine.required_executables()]
        if engine.version_args:
            version = shlex.join([command[0], *engine.version_args])
            checks.append(f"{version} > {shlex.quote(str(output.with_suffix('.version')))} 2>&1 || true")
        runtime.run_shell("gene_calling", "; ".join([*checks, "exec " + shlex.join(command)]), sample=genome.stem)

    return cache.GenomeCache(
        cache_dir, logger=logger, engine=engine, caller_runner=call_genes,
        resolutions=resolutions, allow_changes=allow, resolver=resolver,
        download_workers=config.stage("genome_download").workers,
        prodigal_workers=config.stage("gene_calling").workers,
    )


def profile_sra_runs(
    *,
    run_ids: list[str],
    db_file: Path,
    cache_dir: Path,
    scratch_dir: Path,
    sylph_db: Path | None = None,
    output_dir: Path | None = None,
    accessions_dir: Path | None = None,
    reference_genome: Path | None = None,
    reference_genome_genes: Path | None = None,
    reference_stb: Path | None = None,
    threads: int = 8,
    workflow_config: WorkflowConfig | None = None,
    logger: WorkflowLogger | None = None,
    raise_on_error: bool = True,
    completion_callback: Callable[[str], None] | None = None,
    reference_dir: Path | None = None,
    reference_plan: ReferencePlan | None = None,
    allow_incompatible_profiles: bool = False,
) -> dict[str, str]:
    """Profile SRA runs, retaining failed stage outputs for resumable retries.

    ``completion_callback`` runs serially in the coordinator thread as soon as a
    sample finishes. Sync uses a fast, bounded enqueue callback; a dedicated
    single-writer thread performs DuckDB imports while the coordinator replenishes
    sample workers. A full queue blocks the callback and provides disk backpressure.
    """
    logger = logger or WorkflowLogger()
    workflow_config = workflow_config or WorkflowConfig.legacy(threads=threads, sample_count=len(run_ids))
    with db.connect(db_file) as conn:
        sample_inputs = db.sample_inputs_for_runs(conn, run_ids)
        if reference_plan is None:
            fixed = _fixed_reference_mode(reference_genome=reference_genome,
                                          reference_genome_genes=reference_genome_genes, reference_stb=reference_stb)
            reference_plan = _reference_plan(conn, workflow_config.profile, sylph_db=sylph_db,
                                             reference_dir=reference_dir, fixed=fixed, logger=logger)
            check_id = provenance.start_run(conn, contract=reference_plan.contract,
                details={"command": "profile-sra-preflight", "sylph_sha256": reference_plan.sylph_sha256},
                allow=allow_incompatible_profiles)
            provenance.finish_run(conn, check_id, "complete")
        resolutions = provenance.load_resolutions(conn)
    runtime = WorkflowRuntime(workflow_config, state_dir=Path(scratch_dir), logger=logger, runner=subprocess.run)
    fixed_reference = _prepare_fixed_reference_context(
        reference_genome=reference_genome,
        reference_genome_genes=reference_genome_genes,
        reference_stb=reference_stb,
        cache_dir=Path(cache_dir),
        runtime=runtime,
        logger=logger,
        alignment_engine=workflow_config.profile.alignment_engine,
        profile_config=workflow_config.profile,
    )
    cache_manager: cache.GenomeCache | None = None
    if fixed_reference is None:
        cache_manager = _workflow_cache(cache_dir, workflow_config, runtime, logger, reference_plan,
                                        resolutions, allow_incompatible_profiles)
        logger.emit(step="gene-calling", status="configured", scope=reference_plan.scope,
                    engine=reference_plan.contract["gene_calling"]["engine"],
                    gene_range_dir=getattr(cache_manager, "gene_ranges_dir", None))
        sylph_db = _resolve_existing_sylph_db(sylph_db) if sylph_db is not None else None
    elif sylph_db is not None:
        logger.emit(step="sylph", status="skipped-fixed-reference", syldb=sylph_db)
    max_workers = max(1, min(len(run_ids), workflow_config.sample_workers))
    logger.emit(step="profile-sra", status="start", samples=len(run_ids), workers=max_workers,
                backend=workflow_config.profile.backend, alignment_engine=workflow_config.profile.alignment_engine, db=db_file)
    failures: dict[str, str] = {}
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        pending_run_ids = iter(run_ids)
        futures: dict[object, str] = {}

        def submit_next_sample() -> bool:
            try:
                run_id = next(pending_run_ids)
            except StopIteration:
                return False
            future = executor.submit(
                _profile_one_sra_run,
                reference_plan=reference_plan,
                run_id=run_id,
                sample_input=sample_inputs[run_id],
                cache_manager=cache_manager,
                fixed_reference=fixed_reference,
                scratch_dir=Path(scratch_dir),
                sylph_db=sylph_db,
                output_dir=Path(output_dir) if output_dir is not None else None,
                accessions_dir=Path(accessions_dir) if accessions_dir is not None else None,
                runtime=runtime,
                profile_config=workflow_config.profile,
                allow_incompatible_profiles=allow_incompatible_profiles,
                logger=logger,
            )
            futures[future] = run_id
            return True

        for _ in range(max_workers):
            if not submit_next_sample():
                break

        while futures:
            completed, _not_completed = wait(
                tuple(futures),
                return_when=FIRST_COMPLETED,
            )
            for future in completed:
                run_id = futures.pop(future)
                try:
                    future.result()
                    if completion_callback is not None:
                        completion_callback(run_id)
                    sample_scratch = Path(scratch_dir) / run_id
                    if sample_scratch.exists():
                        shutil.rmtree(sample_scratch)
                        logger.emit(sample=run_id, step="cleanup", status="done", removed=sample_scratch)
                except Exception as exc:
                    failures[run_id] = str(exc)
                    logger.emit(sample=run_id, step="profile-sra", status="failed", error=exc)
                    logger.emit(
                        sample=run_id,
                        step="checkpoint",
                        status="retained",
                        path=Path(scratch_dir) / run_id,
                    )
                finally:
                    submit_next_sample()
    logger.emit(
        step="profile-sra",
        status="done",
        samples=len(run_ids),
        completed=len(run_ids) - len(failures),
        failed=len(failures),
    )
    if failures and raise_on_error:
        details = "; ".join(f"{run_id}: {error}" for run_id, error in sorted(failures.items()))
        raise RuntimeError(f"{len(failures)} sample profiling job(s) failed: {details}")
    return failures


def sync_remaining_profiles(
    *,
    db_file: Path,
    cache_dir: Path,
    scratch_dir: Path,
    output_dir: Path,
    sylph_db: Path | None = None,
    accessions_dir: Path | None = None,
    reference_genome: Path | None = None,
    reference_genome_genes: Path | None = None,
    reference_stb: Path | None = None,
    threads: int = 8,
    workflow_config: WorkflowConfig | None = None,
    check_dependencies: bool = True,
    reference_dir: Path | None = None,
    cleanup_outputs: bool = True,
    allow_incompatible_profiles: bool = False,
    logger: WorkflowLogger | None = None,
) -> SyncSummary:
    """Profile remaining SRA runs and import completed output bundles."""
    logger = logger or WorkflowLogger()
    fixed_reference_mode = _fixed_reference_mode(
        reference_genome=reference_genome,
        reference_genome_genes=reference_genome_genes,
        reference_stb=reference_stb,
    )
    with db.connect(db_file) as conn:
        run_ids = db.remaining_runs(conn)
        scope = provenance.database_scope(conn)
    workflow_config = workflow_config or WorkflowConfig.legacy(threads=threads, sample_count=len(run_ids))
    if check_dependencies:
        logger.emit(step="dependency-check", status="start")
        required_executables = healthcheck.REQUIRED_EXECUTABLES
        selected_engine = workflow_config.profile.alignment_engine if workflow_config is not None else "bowtie2"
        if selected_engine != "bowtie2":
            # The adapter checks its executable in the actual local/Slurm stage
            # environment. Optional aligners need not exist on the coordinator.
            required_executables = tuple(command for command in required_executables if command != "bowtie2")
        if fixed_reference_mode:
            skipped = {"sylph", "datasets", "prodigal"}
            required_executables = tuple(command for command in required_executables if command not in skipped)
        else:
            caller = get_gene_calling_engine(scope, workflow_config.profile.gene_calling_engine)
            stage = workflow_config.stage("gene_calling")
            skipped = {"prodigal"}
            if reference_dir:
                skipped.add("datasets")
            required_executables = tuple(command for command in required_executables if command not in skipped)
            if stage.execution == "local" and "PATH" not in stage.environment:
                required_executables += caller.required_executables()
        healthcheck.assert_dependencies(healthcheck.collect_checks(executables=required_executables))
        logger.emit(step="dependency-check", status="done")

    if not run_ids:
        logger.emit(step="sync", status="done", remaining=0, imported=0)
        return SyncSummary(requested=0, imported=0, skipped=0, failed=0, cleaned_files=0)

    with db.connect(db_file) as conn:
        plan = _reference_plan(conn, workflow_config.profile, sylph_db=sylph_db, reference_dir=reference_dir,
                               fixed=fixed_reference_mode, logger=logger)
        workflow_run_id = provenance.start_run(
            conn, contract=plan.contract,
            allow=allow_incompatible_profiles,
            details={"command": "sync-profile", "software": provenance.package_versions(),
                     "config": provenance.operational_config(workflow_config), "db": str(db_file),
                     "fixed_reference": fixed_reference_mode, "sylph_sha256": plan.sylph_sha256},
        )
    logger.emit(step="sync", status="start", remaining=len(run_ids), output_dir=output_dir)
    skipped = 0
    importer = _ProfileBundleImporter(
        db_file=db_file,
        output_dir=output_dir,
        cache_dir=cache_dir,
        config=workflow_config.profile_import,
        cleanup_outputs=cleanup_outputs,
        logger=logger,
        allow_incompatible_profiles=allow_incompatible_profiles,
        workflow_run_id=workflow_run_id,
    )
    run_status = "failed"
    try:
        failures = profile_sra_runs(
            reference_plan=plan,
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
            workflow_config=workflow_config,
            logger=logger,
            raise_on_error=False,
            completion_callback=importer.submit,
            allow_incompatible_profiles=allow_incompatible_profiles,
        ) or {}
        run_status = "complete" if not failures else "failed"
    finally:
        try:
            importer.finish()
        except BaseException:
            run_status = "failed"
            raise
        finally:
            with db.connect(db_file) as conn:
                provenance.finish_run(conn, workflow_run_id, "failed" if importer.failures else run_status)
    failures.update(importer.failures)
    if failures:
        with db.connect(db_file) as conn:
            for run_id, error in failures.items():
                db.mark_run_failed(conn, run_id=run_id, error=error)

    failed = len(failures)
    logger.emit(
        step="sync",
        status="done",
        remaining=len(run_ids),
        imported=importer.imported,
        skipped=skipped,
        failed=failed,
        cleaned_files=importer.cleaned_files,
    )
    return SyncSummary(
        requested=len(run_ids),
        imported=importer.imported,
        skipped=skipped,
        failed=failed,
        cleaned_files=importer.cleaned_files,
    )


def discover_profile_bundle(*, output_dir: Path, run_id: str) -> db.ProfileBundle:
    """Find the conventional output files for one profiled SRA run."""
    output_dir = Path(output_dir)
    profile_file = _first_existing_path(
        output_dir,
        [
            f"{run_id}.profile.parquet",
            f"{run_id}.parquet",
        ],
        required_name="profile_file",
        run_id=run_id,
    )
    genome_stats_file = _first_existing_path(
        output_dir,
        [
            f"{run_id}.genome_stats.parquet",
            f"{run_id}_genome_stats.parquet",
        ],
        required_name="genome_stats_file",
        run_id=run_id,
    )
    sylph_abundance_file = _optional_existing_path(
        output_dir,
        [
            f"{run_id}.sylph.parquet",
            f"{run_id}.sylph.csv",
            f"{run_id}.sylph.tsv",
            f"{run_id}_sylph.parquet",
            f"{run_id}_sylph.csv",
            f"{run_id}_sylph.tsv",
        ],
    )
    gene_stats_file = _optional_existing_path(
        output_dir,
        [
            f"{run_id}.gene_stats.parquet",
            f"{run_id}_gene_stats.parquet",
        ],
    )
    return db.ProfileBundle(
        run_id=run_id,
        profile_file=profile_file,
        genome_stats_file=genome_stats_file,
        gene_stats_file=gene_stats_file,
        sylph_abundance_file=sylph_abundance_file,
        gene_info_file=_optional_existing_path(output_dir, [f"{run_id}.gene_info.parquet"]),
        reference_codons_file=_optional_existing_path(output_dir, [f"{run_id}.reference_codons.parquet"]),
        codon_counts_file=_optional_existing_path(output_dir, [f"{run_id}.codon_counts.parquet"]),
    )


def cleanup_profile_bundle(bundle: db.ProfileBundle) -> int:
    """Delete per-sample output files after they have been imported."""
    removed = 0
    paths = [
        bundle.profile_file,
        bundle.genome_stats_file,
        bundle.gene_stats_file,
        bundle.sylph_abundance_file,
        bundle.gene_info_file,
        bundle.reference_codons_file,
        bundle.codon_counts_file,
        bundle.provenance_file or provenance.manifest_path(bundle.profile_file),
    ]
    seen: set[Path] = set()
    for path in paths:
        if path is None:
            continue
        clean_path = Path(path)
        if clean_path in seen:
            continue
        seen.add(clean_path)
        if clean_path.exists():
            clean_path.unlink()
            removed += 1
    _profile_bundle_ready_marker(bundle.profile_file.parent, bundle.run_id).unlink(missing_ok=True)
    return removed


def _profile_bundle_size(bundle: db.ProfileBundle) -> int:
    paths = {
        Path(path)
        for path in (
            bundle.profile_file,
            bundle.genome_stats_file,
            bundle.gene_stats_file,
            bundle.sylph_abundance_file,
            bundle.gene_info_file,
            bundle.reference_codons_file,
            bundle.codon_counts_file,
        )
        if path is not None
    }
    return sum(path.stat().st_size for path in paths)


def _profile_one_sra_run(
    *,
    run_id: str,
    sample_input: db.SampleInput,
    cache_manager: cache.GenomeCache | None,
    fixed_reference: FixedReferenceContext | None,
    scratch_dir: Path,
    sylph_db: Path | None,
    output_dir: Path | None,
    accessions_dir: Path | None,
    runtime: WorkflowRuntime,
    profile_config: ProfileConfig,
    reference_plan: ReferencePlan | None = None,
    logger: WorkflowLogger,
    allow_incompatible_profiles: bool = False,
) -> None:
    if output_dir is not None and _published_profile_bundle_complete(
        run_id=run_id,
        output_dir=Path(output_dir),
        require_sylph=fixed_reference is None,
        reference_key=fixed_reference.reference_key if fixed_reference is not None else None,
        collect_codons=profile_config.collect_codons,
    ):
        if reference_plan:
            manifest = provenance.read_manifest(Path(output_dir) / f"{run_id}.profile.parquet", run_id)
            if manifest:
                changes = provenance.contract_differences(manifest["contract"], reference_plan.contract)
                if manifest["details"].get("sylph_sha256") != reference_plan.sylph_sha256:
                    changes.append("sylph.database_hash")
                if changes:
                    raise ValueError(f"sample={run_id} published checkpoint differs: {changes}. "
                                     "Import the original bundle separately or use a new output directory.")
        logger.emit(
            sample=run_id,
            step="checkpoint",
            status="published-bundle",
            path=Path(output_dir),
        )
        return
    if fixed_reference is not None and output_dir is not None:
        _remove_published_sylph_outputs(Path(output_dir), run_id)
    sample_scratch = Path(scratch_dir) / run_id
    sample_scratch.mkdir(parents=True, exist_ok=True)
    if reference_plan:
        checkpoint = sample_scratch / "selection.json"
        current = {"scope": reference_plan.scope, "sylph_sha256": reference_plan.sylph_sha256,
                   "gene_calling": reference_plan.contract["gene_calling"],
                   "reference_dir": str(reference_plan.directory.resolve()) if reference_plan.directory else None}
        if checkpoint.exists() and json.loads(checkpoint.read_text()) != current:
            raise ValueError(f"sample={run_id} reference selection checkpoint changed. Use a new scratch directory.")
        if not checkpoint.exists():
            if ((sample_scratch / "accessions.txt").exists() or (sample_scratch / "reference").exists()) and (
                    reference_plan.scope != "prokaryotic" or reference_plan.sylph_sha256 or reference_plan.directory):
                raise ValueError(f"sample={run_id} legacy reference selection is unknown. Use a new scratch directory.")
            _write_checkpoint(checkpoint, current)
    if fixed_reference is not None:
        _checkpoint_fixed_reference(sample_scratch, fixed_reference.reference_key, run_id=run_id, logger=logger)
    reads_dir = sample_scratch / "reads"
    reads_dir.mkdir(parents=True, exist_ok=True)
    sra_dir = sample_scratch / "sra"
    sra_archive = sra_dir / run_id / f"{run_id}.sra"

    bam_file = sample_scratch / f"{run_id}.bam"
    read_layout = _read_layout(sample_scratch)
    if not _sample_fastqs(sample_scratch, required=False) and not (
        _valid_file(bam_file) and read_layout is not None
    ):
        if sample_input.input_type == "local":
            logger.emit(sample=run_id, step="stage-reads", status="start")
            fastqs = _stage_local_reads(
                sample_input,
                reads_dir=reads_dir,
                runtime=runtime,
            )
            _write_read_layout(sample_scratch, fastqs)
            logger.emit(
                sample=run_id,
                step="stage-reads",
                status="done",
                fastqs=len(fastqs),
                layout="paired" if len(fastqs) == 2 else "single",
            )
        else:
            logger.emit(sample=run_id, step="download", status="start")
            conversion_dir = sample_scratch / ".fasterq"
            fastqs = _download_and_convert(runtime, run_id, sample_scratch, sra_archive, logger)
            for fastq in fastqs:
                fastq.replace(reads_dir / fastq.name)
            fastqs = [reads_dir / fastq.name for fastq in fastqs]
            _write_read_layout(sample_scratch, fastqs)
            (sample_scratch / "fastq_conversion.pending").unlink()
            shutil.rmtree(conversion_dir)
            removed_bytes = _remove_path(sra_dir)
            logger.emit(
                sample=run_id,
                step="download",
                status="done",
                fastqs=len(fastqs),
                freed_sra_gb=f"{removed_bytes / 1024**3:.2f}",
            )
    elif _valid_file(bam_file) and read_layout is not None:
        logger.emit(
            sample=run_id,
            step="stage-reads" if sample_input.input_type == "local" else "download",
            status="checkpointed-bam",
            bam=bam_file,
        )
    else:
        fastqs = _sample_fastqs(sample_scratch)
        _write_read_layout(sample_scratch, fastqs)
        if sample_input.input_type == "local":
            logger.emit(sample=run_id, step="stage-reads", status="cached", fastqs=len(fastqs))
        else:
            removed_bytes = _remove_path(sra_dir)
            logger.emit(
                sample=run_id,
                step="download",
                status="cached",
                fastqs=len(fastqs),
                freed_sra_gb=f"{removed_bytes / 1024**3:.2f}",
            )

    if fixed_reference is not None:
        reference = fixed_reference.reference
        logger.emit(
            sample=run_id,
            step="reference",
            status="fixed",
            reference=reference.reference_fasta,
            reference_key=fixed_reference.reference_key,
        )
    else:
        accessions_file = sample_scratch / "accessions.txt"
        if not accessions_file.exists() and accessions_dir is not None:
            source = _find_sample_accessions_file(accessions_dir, run_id)
            if source is not None:
                shutil.copy2(source, accessions_file)
                logger.emit(sample=run_id, step="sylph", status="using-accessions-file", file=source)
        sylph_output = sample_scratch / f"{run_id}.sylph.tsv"
        if not accessions_file.exists():
            if sylph_db is None:
                raise FileNotFoundError(
                    f"sample={run_id} step=sylph missing accession list and no Sylph database was provided. "
                    "Pass --sylph-db so MetaTrawl can run `sylph profile`, or pass --accessions-dir as a manual override."
                )
            logger.emit(sample=run_id, step="sylph", status="start", syldb=sylph_db)
            _run_sylph_profile(
                sylph_db=sylph_db,
                sample_scratch=sample_scratch,
                run_id=run_id,
                runtime=runtime,
                output_file=sylph_output,
                logger=logger,
            )
            accessions = extract_accessions_from_sylph_table(sylph_output)
            if not accessions:
                raise ValueError(f"sample={run_id} step=sylph produced no nonzero genome accessions: {sylph_output}")
            _write_accessions_file(accessions_file, accessions)
            logger.emit(sample=run_id, step="sylph", status="done", genomes=len(accessions), output=sylph_output)
        else:
            logger.emit(sample=run_id, step="sylph", status="cached", file=accessions_file)
        if output_dir is not None and _valid_file(sylph_output):
            output_dir.mkdir(parents=True, exist_ok=True)
            published_sylph = output_dir / f"{run_id}.sylph.tsv"
            _atomic_copy(sylph_output, published_sylph)
            logger.emit(sample=run_id, step="sylph", status="published", file=published_sylph)

        accessions = cache.read_accessions_file(accessions_file)
        reference_dir = sample_scratch / "reference"
        reference = _cached_reference(reference_dir, require_metadata=reference_plan is not None)
        if reference is None:
            if cache_manager is None:
                raise RuntimeError(f"sample={run_id} step=cache genome cache is unavailable")
            reference = cache_manager.prepare_reference(
                accessions=accessions,
                output_dir=reference_dir,
                sample=run_id,
            )
            _write_checkpoint(reference_dir / "resolution.json", {
                "resolutions": {k: asdict(v) for k, v in (reference.resolutions or {}).items()},
                "callers": reference.callers or {},
            })
        else:
            logger.emit(sample=run_id, step="cache", status="cached-reference", reference=reference.reference_fasta)
    logger.emit(sample=run_id, step="profile", status="ready", reference=reference.reference_fasta)
    if output_dir is not None:
        _run_alignment_and_profile(
            run_id=run_id,
            reference_plan=reference_plan,
            sample_scratch=sample_scratch,
            reference=reference,
            output_dir=output_dir,
            runtime=runtime,
            profile_config=profile_config,
            fixed_reference=fixed_reference,
            allow_incompatible_profiles=allow_incompatible_profiles,
            sample_input=sample_input,
            logger=logger,
        )


def _valid_file(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _download_and_convert(runtime, run_id, sample_scratch, sra_archive, logger):
    threads = runtime.threads("sra_download")
    root = staging_path(runtime, "sra_download")
    conversion = sample_scratch / ".fasterq"
    if root:
        (sample_scratch / "fastq_conversion.pending").touch()
        # Never mix the results of a retry with FASTQs from an interrupted conversion.
        destination = conversion / uuid.uuid4().hex
        stage = StageIO(root, destination)
        commands = ["mkdir -p sra tmp"]
        archive = Path("sra") / run_id / sra_archive.name
        if _valid_file(sra_archive):
            stage.input(sra_archive, str(archive.parent))
        else:
            commands.append(shlex.join(["prefetch", "--max-size", "u", "--output-directory", "sra", run_id]))
        commands.append(f"test -s {shlex.quote(str(archive))} || "
                        "{ echo 'Missing or empty SRA archive after prefetch' >&2; exit 1; }")
        commands.append(shlex.join(["fasterq-dump", str(archive), "--outdir", "out",
                                    "--threads", str(threads), "--force", "--temp", "tmp"]))
        destination.mkdir(parents=True)
        try:
            stage.run(runtime, "sra_download", run_id, "\n".join(commands), fastqs=True)
            return _sample_fastqs(destination)
        except BaseException:
            # Only this attempt's handoff is disposable, not the shared archive.
            shutil.rmtree(destination)
            raise

    sra_dir = sra_archive.parent.parent
    if not _valid_file(sra_archive):
        sra_dir.mkdir(parents=True, exist_ok=True)
        runtime.run("sra_download", ["prefetch", "--max-size", "u", "--output-directory", str(sra_dir), run_id],
                    sample=run_id)
    else:
        logger.emit(sample=run_id, step="prefetch", status="cached", file=sra_archive)
    if not _valid_file(sra_archive):
        raise RuntimeError(
            f"sample={run_id} step=download prefetch completed but the expected SRA archive "
            f"is missing or empty: {sra_archive}. Check the prefetch output and stage "
            "working directory; rerun sync-profile to retry the download."
        )
    runtime.run("sra_download", _fasterq_command(
        sample_scratch=sample_scratch, sra_archive=sra_archive, threads=threads), sample=run_id)
    return _sample_fastqs(conversion)


def _fasterq_command(*, sample_scratch: Path, sra_archive: Path, threads: int) -> list[str]:
    """Keep incomplete conversions out of reusable FASTQs, including on retry."""
    conversion_dir = sample_scratch / ".fasterq"
    conversion_dir.mkdir(exist_ok=True)
    temp_dir = conversion_dir / "tmp"
    temp_dir.mkdir(exist_ok=True)
    (sample_scratch / "fastq_conversion.pending").touch()
    return [
        "fasterq-dump", str(sra_archive), "--outdir", str(conversion_dir),
        "--threads", str(threads), "--force", "--temp", str(temp_dir),
    ]


def _checkpoint_fixed_reference(
    sample_scratch: Path,
    reference_key: str,
    *,
    run_id: str,
    logger: WorkflowLogger,
) -> None:
    """Invalidate reference-dependent sample checkpoints when inputs change."""
    marker = sample_scratch / "fixed_reference.json"
    current_key: str | None = None
    if marker.is_file():
        try:
            current_key = str(json.loads(marker.read_text()).get("reference_key"))
        except (json.JSONDecodeError, OSError, AttributeError):
            current_key = None
    if current_key == reference_key:
        return
    removed = 0
    for path in (
        sample_scratch / f"{run_id}.bam",
        sample_scratch / f"{run_id}.bam.tmp",
        sample_scratch / "zipstrain_profile",
        sample_scratch / "reference",
    ):
        removed += _remove_path(path)
    if current_key is not None or removed:
        logger.emit(
            sample=run_id,
            step="checkpoint",
            status="reference-changed",
            previous_reference_key=current_key,
            reference_key=reference_key,
            removed_gb=f"{removed / 1024**3:.2f}",
        )
    temporary = marker.with_name(f".{marker.name}.{uuid.uuid4().hex}.tmp")
    temporary.write_text(json.dumps({"reference_key": reference_key}, sort_keys=True) + "\n")
    temporary.replace(marker)


def _read_layout(sample_scratch: Path) -> str | None:
    path = sample_scratch / "read_layout.txt"
    if not path.is_file():
        return None
    value = path.read_text().strip()
    return value if value in {"paired", "single"} else None


def _write_read_layout(sample_scratch: Path, fastqs: list[Path]) -> str:
    primary, _orphans = split_alignment_reads(fastqs)
    layout = "paired" if len(primary) == 2 else "single"
    path = sample_scratch / "read_layout.txt"
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    temporary.write_text(layout + "\n")
    temporary.replace(path)
    return layout


def _stage_local_reads(
    sample_input: db.SampleInput,
    *,
    reads_dir: Path,
    runtime: WorkflowRuntime,
) -> list[Path]:
    """Copy registered local reads into disposable scratch atomically."""
    if sample_input.input_type != "local" or sample_input.read_1_file is None:
        raise ValueError(f"sample={sample_input.sample_id} has no registered local read_1")
    sources = [sample_input.read_1_file]
    if sample_input.read_2_file is not None:
        sources.append(sample_input.read_2_file)
    reads_dir.mkdir(parents=True, exist_ok=True)
    destinations: list[Path] = []
    for index, source in enumerate(sources, start=1):
        source = Path(source)
        if not _valid_file(source):
            raise FileNotFoundError(
                f"sample={sample_input.sample_id} step=stage-reads "
                f"source is missing or empty: {source}"
            )
        suffix = _fastq_suffix(source)
        stem = sample_input.sample_id if len(sources) == 1 else f"{sample_input.sample_id}_{index}"
        destination = reads_dir / f"{stem}{suffix}"
        if not _valid_file(destination):
            temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
            try:
                runtime.run(
                    "sra_download",
                    ["cp", str(source), str(temporary)],
                    sample=sample_input.sample_id,
                )
                if not _valid_file(temporary):
                    raise RuntimeError(
                        f"sample={sample_input.sample_id} step=stage-reads "
                        f"copy produced an empty file: {temporary}"
                    )
                temporary.replace(destination)
            finally:
                temporary.unlink(missing_ok=True)
        destinations.append(destination)
    return destinations


def _fastq_suffix(path: Path) -> str:
    name = path.name.lower()
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(suffix):
            return suffix
    raise ValueError(f"Local read file must use a FASTQ extension: {path}")


def _remove_path(path: Path) -> int:
    """Remove a scratch path and return its approximate released bytes."""
    path = Path(path)
    if not path.exists():
        return 0
    if path.is_dir():
        size = sum(item.stat().st_size for item in path.rglob("*") if item.is_file())
        shutil.rmtree(path)
        return size
    size = path.stat().st_size
    path.unlink()
    return size


def _write_checkpoint(path: Path, data: dict) -> None:
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(provenance.canonical(data))
    tmp.replace(path)


def _cached_reference(reference_dir: Path, *, require_metadata=False) -> cache.PreparedReference | None:
    info_file = reference_dir / "resolution.json"
    if require_metadata and not info_file.is_file():
        return None
    info = json.loads(info_file.read_text()) if info_file.exists() else {}
    reference = cache.PreparedReference(
        reference_fasta=reference_dir / "reference.fna",
        gene_fasta=reference_dir / "genes.fna",
        stb_file=reference_dir / "reference.stb",
        resolutions={k: Resolution(**v) for k, v in info.get("resolutions", {}).items()},
        callers=info.get("callers", {}),
    )
    if all(_valid_file(path) for path in (reference.reference_fasta, reference.gene_fasta, reference.stb_file)):
        return reference
    return None


def _run(cmd: list[str], *, sample: str, step: str) -> None:
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"sample={sample} step={step} command failed: {' '.join(cmd)}\n{exc.stderr}"
        ) from exc


class _DirectRuntime:
    """Compatibility adapter for direct/private helper use and focused tests."""

    def __init__(self, threads: int) -> None:
        self._threads = threads

    def threads(self, stage: str) -> int:
        return self._threads

    def run(self, stage: str, cmd: list[str], *, sample: str, stdout_file: Path | None = None) -> None:
        if stdout_file is None:
            _run(cmd, sample=sample, step=stage.replace("_", "-"))
            return
        try:
            with stdout_file.open("w") as handle:
                subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.PIPE, text=True)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"sample={sample} step={stage} command failed: {' '.join(cmd)}\n{exc.stderr}") from exc

    def run_shell(self, stage: str, command: str, *, sample: str) -> None:
        _run_alignment_shell(command=command, sample=sample)


def _run_alignment_and_profile(
    *,
    run_id: str,
    sample_scratch: Path,
    reference: cache.PreparedReference,
    output_dir: Path,
    runtime: WorkflowRuntime | _DirectRuntime | None = None,
    profile_config: ProfileConfig | None = None,
    reference_plan: ReferencePlan | None = None,
    fixed_reference: FixedReferenceContext | None = None,
    threads: int | None = None,
    logger: WorkflowLogger,
    allow_incompatible_profiles: bool = False,
    sample_input: db.SampleInput | None = None,
) -> None:
    runtime = runtime or _DirectRuntime(threads or 1)
    profile_config = profile_config or ProfileConfig()
    engine = get_alignment_engine(profile_config.alignment_engine)
    scientific_contract = (reference_plan.contract if reference_plan else
                           provenance.profiling_contract(profile_config, fixed=fixed_reference is not None))
    if reference.stb_file is None:
        raise ValueError(f"sample={run_id} step=profile missing STB file from cache reference preparation")
    output_dir.mkdir(parents=True, exist_ok=True)
    profile_work = sample_scratch / "zipstrain_profile"
    profile_work.mkdir(parents=True, exist_ok=True)
    # Never stamp changed settings onto an existing checkpoint.
    settings_checkpoint = sample_scratch / "profiling_settings.json"
    legacy_marker = sample_scratch / "legacy_checkpoint_acknowledged"
    legacy_checkpoint = legacy_marker.exists() or (
        not settings_checkpoint.exists()
        and ((sample_scratch / f"{run_id}.bam").exists() or any(profile_work.iterdir()))
    )
    if legacy_checkpoint:
        provenance.require_compatible([f"sample={run_id} existing scratch checkpoint has unknown historical settings"], allow_incompatible_profiles)
        legacy_marker.touch()
    if settings_checkpoint.exists():
        previous = json.loads(settings_checkpoint.read_text())
        changes = provenance.contract_differences(previous, scientific_contract)
        if changes:
            raise ValueError(f"sample={run_id} checkpoint settings differ: {'; '.join(changes)}. "
                             "Use a new scratch directory to regenerate this sample.")
    else:
        settings_checkpoint.write_text(provenance.canonical(scientific_contract) + "\n")

    references = provenance.reference_catalog(reference)
    reference_checkpoint = sample_scratch / "profiling_references.json"
    if reference_checkpoint.exists() and json.loads(reference_checkpoint.read_text()) != references:
        raise ValueError(f"sample={run_id} checkpoint reference sequence or annotation changed. Use a new scratch directory.")
    reference_checkpoint.write_text(provenance.canonical(references) + "\n")

    if fixed_reference is not None:
        bed_file = fixed_reference.bed_file
        gene_range_table = fixed_reference.gene_range_table
        null_model_file = fixed_reference.null_model_file
        profiling_contract_file = fixed_reference.profiling_contract_file
        profiling_reference_fasta = fixed_reference.reference.reference_fasta
        logger.emit(sample=run_id, step="prepare-profile", status="shared")
    else:
        prepared_outputs = (
            profile_work / "genomes_bed_file.bed",
            profile_work / "gene_info.parquet",
            profile_work / "reference_codons.parquet",
            profile_work / "profiling_contract.json",
        )
        if not all(_valid_file(path) for path in prepared_outputs):
            logger.emit(sample=run_id, step="prepare-profile", status="start")
            runtime.run(
                "prepare_profile",
                [
                    "zipstrain",
                    "utilities",
                    "prepare_profiling",
                    *provenance.null_model_options(profile_config),
                    "--reference-fasta",
                    str(reference.reference_fasta),
                    "--gene-fasta",
                    str(reference.gene_fasta),
                    "--stb-file",
                    str(reference.stb_file),
                    "--output-dir",
                    str(profile_work),
                ],
                sample=run_id,
            )
            if _valid_file(profile_work / "null_model.parquet"):
                _record_null_model_settings(profile_work, profile_config)
            logger.emit(sample=run_id, step="prepare-profile", status="done")
        else:
            logger.emit(sample=run_id, step="prepare-profile", status="cached")
        null_model_file = _ensure_null_model(
            profile_work=profile_work,
            run_id=run_id,
            logger=logger,
            runtime=runtime,
            profile_config=profile_config,
        )
        _ensure_reference_fai(profile_work=profile_work, run_id=run_id, logger=logger, runtime=runtime)
        bed_file = profile_work / "genomes_bed_file.bed"
        gene_range_table = profile_work / "gene_info.parquet"
        profiling_contract_file = profile_work / "profiling_contract.json"
        profiling_reference_fasta = profile_work / "reference.fasta"

    bam_file = sample_scratch / f"{run_id}.bam"
    if not _valid_file(bam_file):
        fastqs = _sample_fastqs(sample_scratch)
        read_layout = _write_read_layout(sample_scratch, fastqs)
        if not engine.index_complete(reference.reference_fasta):
            logger.emit(sample=run_id, step=f"{engine.name}-build", status="start", alignment_engine=engine.name)
            engine.prepare_index(runtime, reference.reference_fasta, sample=run_id)
            logger.emit(sample=run_id, step=f"{engine.name}-build", status="done", alignment_engine=engine.name)
        else:
            logger.emit(sample=run_id, step=f"{engine.name}-build", status="cached", alignment_engine=engine.name)
        logger.emit(sample=run_id, step="align", status="start", alignment_engine=engine.name,
                    read_layout=read_layout, fastq_files=len(fastqs), bam=bam_file)
        temporary_bam = bam_file.with_suffix(".bam.tmp")
        temporary_bam.unlink(missing_ok=True)
        engine.align(runtime, reference.reference_fasta, fastqs, temporary_bam, sample=run_id)
        if not _valid_file(temporary_bam):
            raise RuntimeError(f"sample={run_id} step=align did not produce a non-empty BAM: {temporary_bam}")
        _validate_bam(temporary_bam, run_id=run_id)
        temporary_bam.replace(bam_file)
        logger.emit(sample=run_id, step="align", status="done", bam=bam_file)
    else:
        _validate_bam(bam_file, run_id=run_id)
        read_layout = _read_layout(sample_scratch)
        if read_layout is None:
            fastqs = _sample_fastqs(sample_scratch, required=False)
            if not fastqs:
                raise RuntimeError(
                    f"sample={run_id} step=align has a checkpointed BAM but no read-layout checkpoint: "
                    f"{sample_scratch / 'read_layout.txt'}"
                )
            read_layout = _write_read_layout(sample_scratch, fastqs)
        logger.emit(sample=run_id, step="align", status="cached", bam=bam_file)

    read_inclusion = profile_config.read_inclusion if read_layout == "paired" else "all-mapped"
    if read_inclusion != profile_config.read_inclusion:
        logger.emit(
            sample=run_id,
            step="profile",
            status="read-inclusion-override",
            requested=profile_config.read_inclusion,
            using=read_inclusion,
            reason="single-end reads",
        )
    released = 0
    for fastq in _sample_fastqs(sample_scratch, required=False):
        released += _remove_path(fastq)
    reads_dir = sample_scratch / "reads"
    if reads_dir.exists() and not any(reads_dir.iterdir()):
        reads_dir.rmdir()
    reference_is_sample_scratch = reference.reference_fasta.resolve().is_relative_to(sample_scratch.resolve())
    if reference_is_sample_scratch:
        for index_file in engine.cleanup_paths(reference.reference_fasta):
            released += _remove_path(index_file)
    logger.emit(
        sample=run_id,
        step="scratch",
        status="released-alignment-inputs",
        freed_gb=f"{released / 1024**3:.2f}",
    )

    if not _published_profile_bundle_complete(
        run_id=run_id,
        output_dir=output_dir,
        require_sylph=fixed_reference is None,
        reference_key=fixed_reference.reference_key if fixed_reference is not None else None,
        collect_codons=profile_config.collect_codons,
    ):
        logger.emit(sample=run_id, step="profile", status="start", backend=profile_config.backend)
        profile_command = [
            "zipstrain",
            "utilities",
            "profile-single",
            "--bam-file",
            str(bam_file),
            "--bed-file",
            str(bed_file),
            "--stb-file",
            str(reference.stb_file),
            "--null-model",
            str(null_model_file),
            "--gene-range-table",
            str(gene_range_table),
            "--reference-fasta",
            str(profiling_reference_fasta),
            "--profiling-contract",
            str(profiling_contract_file),
            "--max-concurrency",
            str(runtime.threads("profile")),
            "--min-mapq",
            str(profile_config.min_mapq),
            "--min-baseq",
            str(profile_config.min_baseq),
            "--min-freq",
            str(profile_config.min_freq),
            "--read-inclusion",
            read_inclusion,
            "--output-dir",
            str(profile_work),
        ]
        profile_command.extend(["--min-read-ani", str(scientific_contract["profile"]["min_read_ani"])])
        profile_command.extend(["--threads", str(runtime.threads("profile")),
                                "--allele-integration", profile_config.allele_integration])
        if profile_config.collect_codons:
            profile_command.append("--collect-codons")
        # Omitting the built-in default also supports older ZipStrain installs.
        if profile_config.backend != "python":
            profile_command.extend(["--backend", profile_config.backend])
        _execute_profile(runtime, run_id, profile_command)
        _publish_profile_outputs(
            run_id=run_id, profile_work=profile_work, output_dir=output_dir,
            gene_info_file=gene_range_table, collect_codons=profile_config.collect_codons,
        )
        provenance.write_manifest(
            profile_file=output_dir / f"{run_id}.profile.parquet", sample_id=run_id,
            contract=scientific_contract, references=references,
            details={"software": provenance.package_versions(), "software_scope": "coordinator",
                     "profile_backend": profile_config.backend,
                     "sylph_sha256": reference_plan.sylph_sha256 if reference_plan else None,
                     "reference_resolutions": {k: asdict(v) for k, v in (reference.resolutions or {}).items()},
                     "gene_callers": reference.callers or {},
                     "alignment_engine": engine.name,
                     "legacy_checkpoint_acknowledged": legacy_checkpoint,
                     "input": {"type": sample_input.input_type,
                               "sample_id": sample_input.sample_id,
                               "read_1": str(sample_input.read_1_file) if sample_input.read_1_file else None,
                               "read_2": str(sample_input.read_2_file) if sample_input.read_2_file else None} if sample_input else None,
                     "read_layout": read_layout, "effective_read_inclusion": read_inclusion,
                     "null_model_sha256": provenance.sha256_file(null_model_file),
                     "zipstrain_asset_contract": json.loads(profiling_contract_file.read_text()),
                     "profile_command": profile_command},
            status="user-declared" if legacy_checkpoint else "recorded",
        )
        _publish_bundle_ready_marker(
            output_dir,
            run_id,
            require_sylph=fixed_reference is None,
            reference_key=fixed_reference.reference_key if fixed_reference is not None else None,
        )
        logger.emit(sample=run_id, step="profile", status="done", output_dir=output_dir)
    else:
        _publish_bundle_ready_marker(
            output_dir,
            run_id,
            require_sylph=fixed_reference is None,
            reference_key=fixed_reference.reference_key if fixed_reference is not None else None,
        )
        logger.emit(sample=run_id, step="profile", status="cached", output_dir=output_dir)
    released = _remove_path(bam_file)
    released += _remove_path(profile_work)
    reference_parent = reference.reference_fasta.parent
    if reference_parent.resolve().is_relative_to(sample_scratch.resolve()):
        released += _remove_path(reference_parent)
    logger.emit(
        sample=run_id,
        step="scratch",
        status="released-profile-inputs",
        freed_gb=f"{released / 1024**3:.2f}",
    )


def _sample_fastqs(sample_scratch: Path, *, required: bool = True) -> list[Path]:
    # A failed conversion can leave perfectly non-empty but truncated FASTQs.
    if (sample_scratch / "fastq_conversion.pending").exists():
        if required:
            raise RuntimeError(f"Incomplete FASTQ conversion in {sample_scratch}; resume the download stage.")
        return []
    fastqs: list[Path] = []
    for pattern in ("*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz"):
        fastqs.extend(sorted(sample_scratch.rglob(pattern)))
    fastqs = [
        path for path in fastqs
        if _valid_file(path) and ".fasterq" not in path.relative_to(sample_scratch).parts[:-1]
    ]
    if required and not fastqs:
        raise FileNotFoundError(f"step=align found no FASTQ files in {sample_scratch}")
    return fastqs


def _validate_bam(bam_file: Path, *, run_id: str) -> None:
    _run(
        ["samtools", "quickcheck", str(bam_file)],
        sample=run_id,
        step="align-validation",
    )


def _bowtie_index_paths(reference_fasta: Path) -> list[Path]:
    return Bowtie2AlignmentEngine().index_paths(reference_fasta)


def _bowtie_index_complete(reference_fasta: Path) -> bool:
    return Bowtie2AlignmentEngine().index_complete(reference_fasta)


def _profile_bundle_ready_marker(output_dir: Path, run_id: str) -> Path:
    return Path(output_dir) / f".{run_id}.bundle.ready"


def _remove_published_sylph_outputs(output_dir: Path, run_id: str) -> None:
    for suffix in (
        ".sylph.parquet",
        ".sylph.csv",
        ".sylph.tsv",
        "_sylph.parquet",
        "_sylph.csv",
        "_sylph.tsv",
    ):
        (Path(output_dir) / f"{run_id}{suffix}").unlink(missing_ok=True)


def _publish_bundle_ready_marker(
    output_dir: Path,
    run_id: str,
    *,
    require_sylph: bool = True,
    reference_key: str | None = None,
) -> None:
    if not _published_profile_bundle_complete(
        run_id=run_id,
        output_dir=output_dir,
        require_sylph=require_sylph,
        reference_key=None,
    ):
        raise RuntimeError(f"sample={run_id} step=profile cannot publish an incomplete output bundle")
    marker = _profile_bundle_ready_marker(output_dir, run_id)
    temporary = marker.with_name(f".{marker.name}.{uuid.uuid4().hex}.tmp")
    payload = {"status": "ready", "reference_key": reference_key}
    temporary.write_text(json.dumps(payload, sort_keys=True) + "\n")
    temporary.replace(marker)


def _published_profile_bundle_complete(
    *,
    run_id: str,
    output_dir: Path,
    require_sylph: bool = True,
    reference_key: str | None = None,
    collect_codons: bool = False,
) -> bool:
    required = [
        output_dir / f"{run_id}.profile.parquet",
        output_dir / f"{run_id}.genome_stats.parquet",
        output_dir / f"{run_id}.gene_stats.parquet",
    ]
    if require_sylph:
        required.append(output_dir / f"{run_id}.sylph.tsv")
    if not all(_valid_file(path) for path in required):
        return False
    if collect_codons and not _valid_file(output_dir / f"{run_id}.codon_counts.parquet"):
        return False
    try:
        import pyarrow.parquet as pq
        meta = pq.ParquetFile(required[0]).metadata.metadata or {}
        if meta.get(b"zipstrain_profile_schema") == b"2":
            if not all(_valid_file(output_dir / f"{run_id}.{name}.parquet")
                       for name in ("gene_info", "reference_codons")):
                return False
            stats_meta = pq.ParquetFile(required[2]).metadata.metadata or {}
            if stats_meta.get(b"zipstrain_selection_method", b"not_calculated") != b"not_calculated":
                if not _valid_file(output_dir / f"{run_id}.codon_counts.parquet"):
                    return False
    except (OSError, ValueError):
        return False
    if reference_key is None:
        return True
    marker = _profile_bundle_ready_marker(output_dir, run_id)
    if not marker.is_file():
        return False
    try:
        payload = json.loads(marker.read_text())
    except (json.JSONDecodeError, OSError):
        return False
    return payload.get("reference_key") == reference_key


def _record_null_model_settings(profile_work: Path, profile_config: ProfileConfig | None) -> None:
    marker = profile_work / "null_model_settings.json"
    temporary = marker.with_name(f".{marker.name}.{uuid.uuid4().hex}.tmp")
    temporary.write_text(provenance.canonical(provenance.null_model_settings(profile_config)) + "\n")
    temporary.replace(marker)


def _ensure_null_model(
    *, profile_work: Path, run_id: str, logger: WorkflowLogger,
    runtime: WorkflowRuntime, profile_config: ProfileConfig | None = None,
) -> Path:
    null_model = profile_work / "null_model.parquet"
    settings = provenance.null_model_settings(profile_config)
    marker = profile_work / "null_model_settings.json"
    if _valid_file(null_model):
        if marker.exists():
            if json.loads(marker.read_text()) != settings:
                raise ValueError(f"sample={run_id} cached null-model settings differ; use a new scratch directory.")
        elif settings != provenance.zipstrain_defaults()["null_model"]:
            raise ValueError(
                f"sample={run_id} cannot verify custom null-model parameters for {null_model}; "
                "use a new scratch directory rather than relabelling cached assets."
            )
        return null_model
    logger.emit(sample=run_id, step="null-model", status="start", output=null_model, **settings)
    runtime.run(
        "prepare_profile",
        [
            "zipstrain",
            "utilities",
            "build-null-model",
            *provenance.null_model_options(profile_config),
            "--output-file",
            str(null_model),
        ],
        sample=run_id,
    )
    if not _valid_file(null_model):
        raise RuntimeError(f"sample={run_id} step=null-model missing or empty output: {null_model}")
    # Older prepare routes omit the model; keep their asset contract consistent.
    contract_file = profile_work / "profiling_contract.json"
    if contract_file.exists():
        contract = json.loads(contract_file.read_text())
        contract["null_model_hash"] = provenance.sha256_file(null_model)
        temporary = contract_file.with_name(f".{contract_file.name}.{uuid.uuid4().hex}.tmp")
        temporary.write_text(json.dumps(contract, sort_keys=True) + "\n")
        temporary.replace(contract_file)
    _record_null_model_settings(profile_work, profile_config)
    logger.emit(sample=run_id, step="null-model", status="done", output=null_model)
    return null_model


def _ensure_reference_fai(*, profile_work: Path, run_id: str, logger: WorkflowLogger, runtime: WorkflowRuntime) -> Path:
    """Build the FASTA index once before concurrent mpileup workers can race on it."""
    reference_fasta = profile_work / "reference.fasta"
    if not reference_fasta.exists():
        raise FileNotFoundError(f"sample={run_id} step=reference-index missing reference FASTA: {reference_fasta}")
    fai_file = Path(str(reference_fasta) + ".fai")
    logger.emit(sample=run_id, step="reference-index", status="start", reference=reference_fasta)
    fai_file.unlink(missing_ok=True)
    runtime.run(
        "prepare_profile",
        ["samtools", "faidx", str(reference_fasta)],
        sample=run_id,
    )
    if not _valid_file(fai_file):
        raise RuntimeError(f"sample={run_id} step=reference-index did not produce FASTA index: {fai_file}")
    logger.emit(sample=run_id, step="reference-index", status="done", index=fai_file)
    return fai_file


def _execute_profile(runtime, run_id: str, command: list[str]) -> None:
    root = staging_path(runtime, "profile")
    if not root:
        runtime.run("profile", command, sample=run_id)
        return
    # Keep the original, persistent paths in the sample's provenance manifest.
    local = command.copy()
    output_index = local.index("--output-dir") + 1
    stage = StageIO(root, Path(local[output_index]))
    local[output_index] = "out"
    for option in ("--bam-file", "--bed-file", "--stb-file", "--null-model",
                   "--gene-range-table", "--reference-fasta", "--profiling-contract"):
        index = local.index(option) + 1
        source = Path(local[index])
        local[index] = str(stage.input(source))
        if option == "--reference-fasta":
            stage.input(Path(f"{source}.fai"))
        elif option == "--gene-range-table":
            stage.input(source.with_name("reference_codons.parquet"))
    tables = ["profile", "genome_stats", "gene_stats"]
    if "--collect-codons" in command:
        tables.append("codon_counts")
    outputs = [Path(f"{run_id}_{table}.parquet") for table in tables]
    stage.run(runtime, "profile", run_id, shlex.join(local), outputs=[outputs])


def _run_alignment_shell(*, command: str, sample: str) -> None:
    try:
        subprocess.run(command, check=True, shell=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"sample={sample} step=align command failed: {command}\n{exc.stderr}") from exc


def _publish_profile_outputs(
    *, run_id: str, profile_work: Path, output_dir: Path,
    gene_info_file: Path | None = None, collect_codons: bool = False,
) -> None:
    outputs = {
        profile_work / f"{run_id}_profile.parquet": output_dir / f"{run_id}.profile.parquet",
        profile_work / f"{run_id}_genome_stats.parquet": output_dir / f"{run_id}.genome_stats.parquet",
        profile_work / f"{run_id}_gene_stats.parquet": output_dir / f"{run_id}.gene_stats.parquet",
    }
    shared_assets: set[Path] = set()
    if gene_info_file is not None:
        outputs[gene_info_file] = output_dir / f"{run_id}.gene_info.parquet"
        outputs[gene_info_file.with_name("reference_codons.parquet")] = output_dir / f"{run_id}.reference_codons.parquet"
        shared_assets = {gene_info_file, gene_info_file.with_name("reference_codons.parquet")}
    if collect_codons:
        outputs[profile_work / f"{run_id}_codon_counts.parquet"] = output_dir / f"{run_id}.codon_counts.parquet"
    missing = [str(source) for source in outputs if not _valid_file(source)]
    if missing:
        detail = ""
        profile_file = profile_work / f"{run_id}_profile.parquet"
        if _valid_file(profile_file) and not _valid_file(profile_work / f"{run_id}_genome_stats.parquet"):
            try:
                import pyarrow.parquet as pq
                rows = pq.ParquetFile(profile_file).metadata.num_rows
                if rows == 0:
                    detail = " The profile has zero rows; check whether any reads survived the configured filters."
                else:
                    detail = (
                        f" The profile contains {rows} rows, but genome stats are absent. "
                        "Check the profile job's samtools/read-location logs; empty or failed "
                        "read-location extraction can be silently skipped by older ZipStrain versions."
                    )
            except (OSError, ValueError):
                detail = f" The profile parquet may be incomplete or unreadable: {profile_file}."
        raise FileNotFoundError(
            f"sample={run_id} step=profile missing expected ZipStrain outputs: {', '.join(missing)}."
            f"{detail} No bundle was published. The BAM and profiling workspace are retained; "
            "do not remove them or fabricate stats. Fix the underlying error before resuming."
        )
    for source, destination in outputs.items():
        # Fixed-reference annotations are shared by all sample workers.
        if source in shared_assets:
            _atomic_copy(source, destination)
        else:
            _atomic_publish(source, destination)


def _atomic_publish(source: Path, destination: Path) -> None:
    """Move one finished ZipStrain output into the durable output directory.

    ``profile_work`` is deleted immediately after publication, so copying wrote
    every profile parquet twice and doubled peak disk for the duration. A rename
    is atomic within one filesystem; node-local scratch with networked output is
    a different device, so that case still copies.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not _valid_file(source):
        raise RuntimeError(f"Refusing to publish an empty or missing output: {source}")
    try:
        os.replace(source, destination)
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise
        _atomic_copy(source, destination)


def _atomic_copy(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
    try:
        shutil.copy2(source, temporary)
        if not _valid_file(temporary):
            raise RuntimeError(f"Atomic publication produced an empty file: {temporary}")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def _run_sylph_profile(
    *, sylph_db: Path, sample_scratch: Path, run_id: str,
    runtime: WorkflowRuntime | _DirectRuntime | None = None, threads: int | None = None, output_file: Path,
    logger: WorkflowLogger | None = None,
) -> None:
    """Profile one sample, keeping any split-3 singletons for alignment only."""
    runtime = runtime or _DirectRuntime(threads or 1)
    fastqs, orphans = split_alignment_reads(_sample_fastqs(sample_scratch))
    if orphans:
        (logger or WorkflowLogger()).emit(
            sample=run_id, step="sylph", status="orphan-fastq-skipped",
            file=orphans[0], reason="singletons retained for alignment",
        )
    root = staging_path(runtime, "sylph")
    if root:
        stage = StageIO(root, output_file.parent)
        fastqs = [stage.input(path, f"reads/{i}") for i, path in enumerate(fastqs)]
        sylph_db = sylph_db.absolute()
    if len(fastqs) == 2:
        cmd = ["sylph", "profile", str(sylph_db), "-1", str(fastqs[0]), "-2", str(fastqs[1]), "-t", str(runtime.threads("sylph"))]
    else:
        cmd = ["sylph", "profile", str(sylph_db), *[str(path) for path in fastqs], "-t", str(runtime.threads("sylph"))]
    if root:
        command = shlex.join(cmd) + " > " + shlex.quote(f"out/{output_file.name}")
        stage.run(runtime, "sylph", run_id, command, outputs=[[output_file]])
    else:
        runtime.run("sylph", cmd, sample=run_id, stdout_file=output_file)


def _resolve_existing_sylph_db(sylph_db: Path | str) -> Path:
    path = Path(sylph_db).expanduser()
    if not path.exists():
        raise FileNotFoundError(
            f"step=sylph Sylph database does not exist: {path}. "
            "Pass an absolute --sylph-db path or run from the directory containing the .syldb file."
        )
    return path.resolve()


def extract_accessions_from_sylph_table(sylph_output: Path) -> list[str]:
    table = _read_sylph_table(sylph_output)
    if table.is_empty():
        return []
    genome_col = _first_matching_column(table.columns, SYLPH_GENOME_COLUMNS)
    if genome_col is None:
        raise ValueError(
            f"step=sylph could not find a genome column in {sylph_output}. "
            f"Expected one of: {', '.join(SYLPH_GENOME_COLUMNS)}"
        )
    table = _filter_nonzero_abundance_rows(table)
    if table.is_empty():
        return []
    return sorted({reference_id(value) for value in table[genome_col].cast(pl.String).drop_nulls()})


def _read_sylph_table(path: Path) -> pl.DataFrame:
    return read_sylph_table(path)


def _filter_nonzero_abundance_rows(table: pl.DataFrame) -> pl.DataFrame:
    numeric_cols = [
        name
        for name, dtype in table.schema.items()
        if dtype.is_numeric()
    ]
    preferred = _first_matching_column(table.columns, SYLPH_ABUNDANCE_COLUMNS)
    if preferred is not None:
        cols_to_check = [preferred]
    else:
        abundance_like = [name for name in table.columns if ("abund" in name.lower()) or ("cov" in name.lower())]
        cols_to_check = abundance_like if abundance_like else numeric_cols
    if not cols_to_check:
        return table
    table = table.with_columns([numeric_column(table, name) for name in cols_to_check])
    return table.filter(
        pl.any_horizontal([pl.col(name).cast(pl.Float64, strict=False).fill_null(0.0) > 0.0 for name in cols_to_check])
    )


def _write_accessions_file(path: Path, accessions: list[str]) -> None:
    path.write_text("".join(f"{accession}\n" for accession in accessions))


def _first_matching_column(columns: list[str], preferred: list[str]) -> str | None:
    by_lower = {column.lower(): column for column in columns}
    for name in preferred:
        match = by_lower.get(name.lower())
        if match is not None:
            return match
    return None


def _find_sample_accessions_file(accessions_dir: Path, run_id: str) -> Path | None:
    return _optional_existing_path(
        Path(accessions_dir),
        [
            f"{run_id}.accessions.txt",
            f"{run_id}.accessions.csv",
            f"{run_id}.txt",
            f"{run_id}.csv",
            f"{run_id}/accessions.txt",
            f"{run_id}/accessions.csv",
        ],
    )


def _first_existing_path(output_dir: Path, names: list[str], *, required_name: str, run_id: str) -> Path:
    found = _optional_existing_path(output_dir, names)
    if found is None:
        candidates = ", ".join(str(output_dir / name) for name in names)
        raise FileNotFoundError(f"sample={run_id} step=import missing {required_name}; looked for: {candidates}")
    return found


def _optional_existing_path(output_dir: Path, names: list[str]) -> Path | None:
    for name in names:
        path = output_dir / name
        if path.exists():
            return path
    return None
