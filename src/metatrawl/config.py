"""Validated workflow configuration for MetaTrawl execution stages."""
from __future__ import annotations
from dataclasses import dataclass, field
import json
import math
from pathlib import Path
import tomllib
from typing import Any

from metatrawl.alignment import get_alignment_engine

STAGED_STAGES = {"sra_download", "sylph", "bowtie_build", "alignment", "profile"}

STAGE_NAMES = (
    "sra_download",
    "sylph",
    "genome_download",
    "gene_calling",
    "prepare_profile",
    "bowtie_build",
    "alignment",
    "profile",
    "matrix_build",
    "matrix_compare",
    "genome_view",
)
READ_INCLUSION_CHOICES = ("proper-pairs", "paired", "all-mapped")
LINKAGE_METHOD_CHOICES = ("single", "complete", "average", "weighted")
MATRIX_COMPARE_KERNEL_DEFAULT = "anchor"
MATRIX_COMPARE_KERNEL_ALIASES = {"pairwise": "anchor", "gemm": "block"}
MATRIX_COMPARE_KERNEL_CHOICES = ("anchor", "block", *MATRIX_COMPARE_KERNEL_ALIASES)


def normalize_matrix_compare_kernel(value: str) -> str:
    """Resolve legacy kernel names before invoking ZipStrain or Slurm."""
    if value not in MATRIX_COMPARE_KERNEL_CHOICES:
        raise ValueError("matrix_compare.compare_kernel must be 'anchor' or 'block' "
                         "('pairwise' and 'gemm' remain accepted aliases).")
    return MATRIX_COMPARE_KERNEL_ALIASES.get(value, value)

@dataclass(frozen=True)
class SlurmConfig:
    time: str = "01:00:00"
    memory_gb: int = 8
    memory_retry_coefficient: float = 1.0
    time_retry_coefficient: float = 1.0
    partition: str | None = None
    account: str | None = None
    extra: dict[str, str] = field(default_factory=dict)

@dataclass(frozen=True)
class StageConfig:
    workers: int = 1
    threads: int = 1
    execution: str = "local"
    retries: int = 0
    retry_delay_seconds: float = 0.0
    environment: dict[str, str] = field(default_factory=dict)
    slurm: SlurmConfig = field(default_factory=SlurmConfig)
    node_local: bool = False
    node_local_path: str = "/tmp"

@dataclass(frozen=True)
class MatrixBuildConfig:
    memory_limit_gb: float | None = None
    export_batch_mb: float | None = None
    duckdb_export_threads: int | None = None
    storage_mode: str | None = None
    count_dtype: str | None = None
    min_cov: int | None = None


@dataclass(frozen=True)
class MatrixCompareConfig:
    calculate: str | None = None
    genome: str | None = None
    backend: str | None = None
    min_cov: int | None = None
    ani_method: str | None = None
    memory_limit_gb: float | None = None
    anchor_queue_size: int | None = None
    target_queue_size: int | None = None
    result_transfer_batch_size: int | None = None
    loader_executor_kind: str | None = None
    writer_executor_kind: str | None = None
    compare_kernel: str | None = None

    def __post_init__(self) -> None:
        if self.compare_kernel is not None:
            object.__setattr__(self, "compare_kernel", normalize_matrix_compare_kernel(self.compare_kernel))

    def kwargs(self) -> dict[str, Any]:
        values = {
            "compare_kernel": self.compare_kernel,
            "anchor_queue_size": self.anchor_queue_size,
            "target_queue_size": self.target_queue_size,
            "result_transfer_batch_size": self.result_transfer_batch_size,
            "loader_executor_kind": self.loader_executor_kind,
            "writer_executor_kind": self.writer_executor_kind,
        }
        return {key: value for key, value in values.items() if value is not None}


@dataclass(frozen=True)
class GenomeViewConfig:
    min_comp_len: int | None = None
    impute_ani: float | None = None
    max_null_fraction: float | None = None
    max_null_samples: int | None = None
    linkage_method: str | None = None
    neighbor_k: int | None = None
    clonal_cluster_threshold: float | None = None
    strain_cluster_threshold: float | None = None

@dataclass(frozen=True)
class NullModelConfig:
    """Optional overrides; unset fields inherit installed ZipStrain defaults."""

    error_rate: float | None = None
    max_total_reads: int | None = None
    p_threshold: float | None = None
    model_type: str | None = None

    def __post_init__(self) -> None:
        for key in ("error_rate", "p_threshold"):
            value = getattr(self, key)
            if value is not None and (
                type(value) not in (int, float) or not math.isfinite(value) or not 0 < value < 1
            ):
                raise ValueError(f"profile.null_model.{key} must be finite and strictly between 0 and 1.")
        if self.max_total_reads is not None and (type(self.max_total_reads) is not int or self.max_total_reads <= 0):
            raise ValueError("profile.null_model.max_total_reads must be a positive integer.")
        if self.model_type is not None and self.model_type != "poisson":
            raise ValueError("profile.null_model.model_type must be 'poisson'.")


@dataclass(frozen=True)
class ProfileConfig:
    min_mapq: int = 0
    min_baseq: int = 13
    min_freq: float = 0.01
    min_read_ani: float | None = 0.95
    read_inclusion: str = "paired"
    backend: str = "python"
    alignment_engine: str = "bowtie2"
    gene_calling_engine: str | None = None
    collect_codons: bool = False
    allele_integration: str = "consensus"
    null_model: NullModelConfig = field(default_factory=NullModelConfig)

    def __post_init__(self) -> None:
        if type(self.collect_codons) is not bool:
            raise ValueError("profile.collect_codons must be true or false")
        if self.allele_integration not in ("consensus", "weighted"):
            raise ValueError("profile.allele_integration must be consensus or weighted")


def normalize_profile_backend(value: Any) -> str:
    """Accept ZipStrain's built-in backend or an entry-point plugin name."""
    if not isinstance(value, str) or not value.strip() or any(char.isspace() for char in value.strip()):
        raise ValueError("profile.backend must be a non-empty backend name (for example, python or rust_profiler).")
    return value.strip()


@dataclass(frozen=True)
class ProfileImportConfig:
    """Backpressure and transaction limits for the single DuckDB importer."""

    queue_max_samples: int = 8
    queue_max_gb: float = 32.0
    batch_max_samples: int = 4
    batch_max_gb: float = 8.0
    batch_wait_seconds: float = 1.0

@dataclass(frozen=True)
class WorkflowConfig:
    sample_workers: int
    stages: dict[str, StageConfig]
    profile: ProfileConfig = field(default_factory=ProfileConfig)
    profile_import: ProfileImportConfig = field(default_factory=ProfileImportConfig)
    matrix_build: MatrixBuildConfig = field(default_factory=MatrixBuildConfig)
    matrix_compare: MatrixCompareConfig = field(default_factory=MatrixCompareConfig)
    genome_view: GenomeViewConfig = field(default_factory=GenomeViewConfig)

    def stage(self, name: str) -> StageConfig:
        if name == "prodigal":
            name = "gene_calling"
        try:
            return self.stages[name]
        except KeyError as exc:
            raise ValueError(f"Unknown workflow stage: {name}") from exc

    @classmethod
    def legacy(cls, *, threads: int, sample_count: int) -> "WorkflowConfig":
        sample_workers = max(1, min(sample_count or 1, threads))
        stage_threads = max(1, threads // sample_workers)
        stages = {name: StageConfig(workers=sample_workers, threads=stage_threads) for name in STAGE_NAMES}
        stages["genome_download"] = StageConfig(workers=4, threads=1)
        stages["gene_calling"] = StageConfig(workers=1, threads=1)
        stages["matrix_build"] = StageConfig(workers=1, threads=max(1, threads))
        stages["matrix_compare"] = StageConfig(workers=1, threads=max(1, threads))
        stages["genome_view"] = StageConfig(workers=1, threads=max(1, threads))
        return cls(sample_workers=sample_workers, stages=stages)

def load_workflow_config(path: Path | None, *, threads: int, sample_count: int) -> WorkflowConfig:
    if path is None:
        return WorkflowConfig.legacy(threads=threads, sample_count=sample_count)
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Workflow configuration does not exist: {path}")
    with path.open("rb") as handle:
        if path.suffix.lower() == ".toml":
            raw = tomllib.load(handle)
        elif path.suffix.lower() == ".json":
            raw = json.load(handle)
        else:
            raise ValueError("Workflow configuration must use .toml or .json.")
    if not isinstance(raw, dict):
        raise ValueError("Workflow configuration must contain an object/table at its root.")
    return _parse(raw, threads=threads, sample_count=sample_count)

def _parse(raw: dict[str, Any], *, threads: int, sample_count: int) -> WorkflowConfig:
    defaults = WorkflowConfig.legacy(threads=threads, sample_count=sample_count)
    sample_workers = _positive(raw.get("sample_workers", defaults.sample_workers), "sample_workers")
    staging = raw.get("node_local", {})
    if not isinstance(staging, dict) or set(staging) - {"path"}:
        raise ValueError("node_local must be a table with an optional path.")
    default_root = staging.get("path", "/tmp")
    if not isinstance(default_root, str) or not default_root.strip():
        raise ValueError("node_local.path must be a nonempty directory path.")
    stage_values = raw.get("stages", {})
    if not isinstance(stage_values, dict):
        raise ValueError("stages must be a TOML table or JSON object.")
    if "prodigal" in stage_values:
        if "gene_calling" in stage_values:
            raise ValueError("Use either stages.gene_calling or its legacy alias stages.prodigal, not both.")
        stage_values = dict(stage_values)
        stage_values["gene_calling"] = stage_values.pop("prodigal")
    unknown = set(stage_values) - set(STAGE_NAMES)
    if unknown:
        raise ValueError(f"Unknown workflow stages: {', '.join(sorted(unknown))}")
    stages = {}
    for name in STAGE_NAMES:
        default = defaults.stage(name)
        value = stage_values.get(name, {})
        if not isinstance(value, dict):
            raise ValueError(f"stages.{name} must be a table/object.")
        node_local = value.get("node_local", False)
        if not isinstance(node_local, bool):
            raise ValueError(f"stages.{name}.node_local must be true or false.")
        if node_local and name not in STAGED_STAGES:
            raise ValueError(f"Node-local staging is not supported for stages.{name}.")
        root = value.get("node_local_path", default_root)
        if not isinstance(root, str) or not root.strip():
            raise ValueError(f"stages.{name}.node_local_path must be a nonempty directory path.")
        execution = str(value.get("execution", default.execution)).lower()
        if execution not in {"local", "slurm"}:
            raise ValueError(f"stages.{name}.execution must be 'local' or 'slurm'.")
        slurm_value = value.get("slurm", {})
        if not isinstance(slurm_value, dict):
            raise ValueError(f"stages.{name}.slurm must be a table/object.")
        stages[name] = StageConfig(
            node_local=node_local,
            node_local_path=root,
            workers=_positive(value.get("workers", default.workers), f"stages.{name}.workers"),
            threads=_positive(value.get("threads", default.threads), f"stages.{name}.threads"),
            execution=execution,
            retries=_nonnegative_int(value.get("retries", default.retries), f"stages.{name}.retries"),
            retry_delay_seconds=_nonnegative_float(
                value.get("retry_delay_seconds", default.retry_delay_seconds),
                f"stages.{name}.retry_delay_seconds",
            ),
            environment=_mapping(value.get("environment", {}), f"stages.{name}.environment"),
            slurm=SlurmConfig(
                time=str(slurm_value.get("time", "01:00:00")),
                memory_gb=_positive(slurm_value.get("memory_gb", 8), f"stages.{name}.slurm.memory_gb"),
                memory_retry_coefficient=_at_least_one_float(
                    slurm_value.get("memory_retry_coefficient", 1.0),
                    f"stages.{name}.slurm.memory_retry_coefficient",
                ),
                time_retry_coefficient=_at_least_one_float(
                    slurm_value.get("time_retry_coefficient", 1.0),
                    f"stages.{name}.slurm.time_retry_coefficient",
                ),
                partition=_optional_string(slurm_value.get("partition")),
                account=_optional_string(slurm_value.get("account")),
                extra=_mapping(slurm_value.get("extra", {}), f"stages.{name}.slurm.extra"),
            ),
        )
    build = raw.get("matrix_build", {})
    if not isinstance(build, dict):
        raise ValueError("matrix_build must be a table/object.")
    compare = raw.get("matrix_compare", {})
    if not isinstance(compare, dict):
        raise ValueError("matrix_compare must be a table/object.")
    view = raw.get("genome_view", {})
    if not isinstance(view, dict):
        raise ValueError("genome_view must be a table/object.")
    profile = raw.get("profile", {})
    if not isinstance(profile, dict):
        raise ValueError("profile must be a table/object.")
    null_model = profile.get("null_model", {})
    if not isinstance(null_model, dict):
        raise ValueError("profile.null_model must be a table/object.")
    unknown_model_keys = set(null_model) - {"error_rate", "max_total_reads", "p_threshold", "model_type"}
    if unknown_model_keys:
        raise ValueError(f"Unknown profile.null_model settings: {', '.join(sorted(unknown_model_keys))}")
    profile_import = raw.get("profile_import", {})
    if not isinstance(profile_import, dict):
        raise ValueError("profile_import must be a table/object.")
    read_inclusion = str(profile.get("read_inclusion", ProfileConfig.read_inclusion)).strip()
    if read_inclusion not in READ_INCLUSION_CHOICES:
        raise ValueError(f"profile.read_inclusion must be one of: {', '.join(READ_INCLUSION_CHOICES)}")
    return WorkflowConfig(sample_workers=sample_workers, stages=stages, profile=ProfileConfig(
        min_mapq=_nonnegative_int(profile.get("min_mapq", ProfileConfig.min_mapq), "profile.min_mapq"),
        min_baseq=_nonnegative_int(profile.get("min_baseq", ProfileConfig.min_baseq), "profile.min_baseq"),
        min_freq=_probability(profile.get("min_freq", ProfileConfig.min_freq), "profile.min_freq"),
        min_read_ani=_optional_probability(
            profile.get("min_read_ani", ProfileConfig.min_read_ani),
            "profile.min_read_ani",
        ),
        read_inclusion=read_inclusion,
        backend=normalize_profile_backend(profile.get("backend", ProfileConfig.backend)),
        alignment_engine=get_alignment_engine(profile.get("alignment_engine", ProfileConfig.alignment_engine)).name,
        gene_calling_engine=_optional_string(profile.get("gene_calling_engine")),
        collect_codons=profile.get("collect_codons", False),
        allele_integration=str(profile.get("allele_integration", "consensus")),
        null_model=NullModelConfig(**null_model),
    ), profile_import=ProfileImportConfig(
        queue_max_samples=_positive(
            profile_import.get("queue_max_samples", ProfileImportConfig.queue_max_samples),
            "profile_import.queue_max_samples",
        ),
        queue_max_gb=_positive_float(
            profile_import.get("queue_max_gb", ProfileImportConfig.queue_max_gb),
            "profile_import.queue_max_gb",
        ),
        batch_max_samples=_positive(
            profile_import.get("batch_max_samples", ProfileImportConfig.batch_max_samples),
            "profile_import.batch_max_samples",
        ),
        batch_max_gb=_positive_float(
            profile_import.get("batch_max_gb", ProfileImportConfig.batch_max_gb),
            "profile_import.batch_max_gb",
        ),
        batch_wait_seconds=_nonnegative_float(
            profile_import.get("batch_wait_seconds", ProfileImportConfig.batch_wait_seconds),
            "profile_import.batch_wait_seconds",
        ),
    ), matrix_build=MatrixBuildConfig(
        memory_limit_gb=_optional_positive_float(build.get("memory_limit_gb"), "matrix_build.memory_limit_gb"),
        export_batch_mb=_optional_positive_float(build.get("export_batch_mb"), "matrix_build.export_batch_mb"),
        duckdb_export_threads=_optional_positive(build.get("duckdb_export_threads"), "matrix_build.duckdb_export_threads"),
        storage_mode=_choice(build.get("storage_mode"), "matrix_build.storage_mode", ("bitmask", "counts")),
        count_dtype=_choice(build.get("count_dtype"), "matrix_build.count_dtype", ("auto", "uint16", "uint32")),
        min_cov=_optional_positive(build.get("min_cov"), "matrix_build.min_cov"),
    ), matrix_compare=MatrixCompareConfig(
        calculate=_optional_string(compare.get("calculate")),
        genome=_optional_string(compare.get("genome")),
        backend=_optional_string(compare.get("backend")),
        min_cov=_optional_positive(compare.get("min_cov"), "matrix_compare.min_cov"),
        ani_method=_optional_string(compare.get("ani_method")),
        compare_kernel=_choice(compare.get("compare_kernel"), "matrix_compare.compare_kernel", MATRIX_COMPARE_KERNEL_CHOICES),
        memory_limit_gb=_optional_positive_float(compare.get("memory_limit_gb"), "matrix_compare.memory_limit_gb"),
        anchor_queue_size=_optional_positive(compare.get("anchor_queue_size"), "matrix_compare.anchor_queue_size"),
        target_queue_size=_optional_positive(compare.get("target_queue_size"), "matrix_compare.target_queue_size"),
        result_transfer_batch_size=_optional_positive(compare.get("result_transfer_batch_size"), "matrix_compare.result_transfer_batch_size"),
        loader_executor_kind=_optional_string(compare.get("loader_executor_kind")),
        writer_executor_kind=_optional_string(compare.get("writer_executor_kind")),
    ), genome_view=GenomeViewConfig(
        min_comp_len=(
            None
            if view.get("min_comp_len") is None
            else _nonnegative_int(view.get("min_comp_len"), "genome_view.min_comp_len")
        ),
        impute_ani=_optional_bounded_float(view.get("impute_ani"), "genome_view.impute_ani", 0, 100),
        max_null_fraction=_optional_probability(
            view.get("max_null_fraction"),
            "genome_view.max_null_fraction",
        ),
        max_null_samples=(
            None
            if view.get("max_null_samples") is None
            else _nonnegative_int(view.get("max_null_samples"), "genome_view.max_null_samples")
        ),
        linkage_method=_choice(
            view.get("linkage_method"),
            "genome_view.linkage_method",
            LINKAGE_METHOD_CHOICES,
        ),
        neighbor_k=_optional_positive(view.get("neighbor_k"), "genome_view.neighbor_k"),
        clonal_cluster_threshold=_optional_bounded_float(
            view.get("clonal_cluster_threshold"),
            "genome_view.clonal_cluster_threshold",
            0,
            100,
        ),
        strain_cluster_threshold=_optional_bounded_float(
            view.get("strain_cluster_threshold"),
            "genome_view.strain_cluster_threshold",
            0,
            100,
        ),
    ))

def _positive(value: Any, key: str) -> int:
    try:
        result = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a positive integer.") from exc
    if result < 1:
        raise ValueError(f"{key} must be a positive integer.")
    return result

def _nonnegative_int(value: Any, key: str) -> int:
    try:
        result = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a non-negative integer.") from exc
    if result < 0:
        raise ValueError(f"{key} must be a non-negative integer.")
    return result

def _optional_positive(value: Any, key: str) -> int | None:
    return None if value is None else _positive(value, key)


def _choice(value: Any, key: str, choices: tuple[str, ...]) -> str | None:
    if value is None:
        return None
    result = str(value).strip().lower()
    if result not in choices:
        raise ValueError(f"{key} must be one of: {', '.join(choices)}")
    return result

def _nonnegative_float(value: Any, key: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a non-negative number.") from exc
    if result < 0:
        raise ValueError(f"{key} must be a non-negative number.")
    return result

def _optional_positive_float(value: Any, key: str) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a positive number.") from exc
    if result <= 0:
        raise ValueError(f"{key} must be a positive number.")
    return result


def _positive_float(value: Any, key: str) -> float:
    result = _optional_positive_float(value, key)
    if result is None:
        raise ValueError(f"{key} must be a positive number.")
    return result


def _at_least_one_float(value: Any, key: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a number greater than or equal to 1.") from exc
    if result < 1:
        raise ValueError(f"{key} must be a number greater than or equal to 1.")
    return result


def _optional_bounded_float(
    value: Any,
    key: str,
    minimum: float,
    maximum: float,
) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be between {minimum} and {maximum}.") from exc
    if not minimum <= result <= maximum:
        raise ValueError(f"{key} must be between {minimum} and {maximum}.")
    return result

def _optional_probability(value: Any, key: str) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be between 0 and 1.") from exc
    if not 0.0 <= result <= 1.0:
        raise ValueError(f"{key} must be between 0 and 1.")
    return result

def _probability(value: Any, key: str) -> float:
    result = _optional_probability(value, key)
    if result is None:
        raise ValueError(f"{key} must be between 0 and 1.")
    return result

def _optional_string(value: Any) -> str | None:
    return None if value in (None, "") else str(value)

def _mapping(value: Any, key: str) -> dict[str, str]:
    if not isinstance(value, dict):
        raise ValueError(f"{key} must be a table/object.")
    return {str(name): str(item) for name, item in value.items()}
