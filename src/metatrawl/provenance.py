"""Small, transactional database and profiling provenance records.

This module never reads profile_positions. Unknown historical settings remain
unknown; acknowledging a mismatch never changes an existing contract.
"""
from __future__ import annotations

from dataclasses import asdict
from functools import lru_cache
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path
import time
import uuid

from metatrawl.alignment import get_alignment_engine
from metatrawl.config import NullModelConfig
from metatrawl.gene_calling import DEFAULT_CALLERS, get_gene_calling_engine

SCHEMA_VERSION = 3
SCOPES = tuple(DEFAULT_CALLERS)
MANIFEST_VERSION = 1

_RESOLUTIONS_SQL = """
    CREATE TABLE reference_resolutions (
        requested VARCHAR PRIMARY KEY,
        effective VARCHAR NOT NULL,
        reason VARCHAR NOT NULL,
        recorded_at DOUBLE NOT NULL
    )
"""


def canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def fingerprint(value) -> str:
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def package_versions() -> dict:
    result = {}
    for name in ("metatrawl", "zipstrain", "duckdb"):
        try:
            result[name] = version(name)
        except PackageNotFoundError:
            result[name] = "unknown"
    return result


def table_exists(conn, name: str) -> bool:
    return conn.execute("SELECT 1 FROM information_schema.tables WHERE table_schema='main' AND table_name=?", [name]).fetchone() is not None


class DatabaseVersionError(ValueError):
    """The database exists but this MetaTrawl release must not open it this way."""


def check_schema(conn, *, writable: bool = False) -> None:
    """Reject unsupported schemas before any DDL.

    Every MetaTrawl database stays readable. Only databases MetaTrawl 2 created
    are writable; older ones keep the release that created them.
    """
    if not table_exists(conn, "database_metadata"):
        if writable and conn.execute("SELECT 1 FROM information_schema.tables WHERE table_schema='main' LIMIT 1").fetchone():
            raise DatabaseVersionError("This database predates MetaTrawl versioning (MetaTrawl 0.x). MetaTrawl 2 opens it "
                             "read-only; write to it with the MetaTrawl 0.x or 1.x release or container that created it.")
        return
    rows = conn.execute("SELECT schema_version, origin FROM database_metadata").fetchall()
    if writable and len(rows) == 1 and rows[0][1] == "legacy-adopted":
        raise DatabaseVersionError("This database was adopted from a MetaTrawl 0.x registry and holds ZipStrain 1 profiles. "
                                   "MetaTrawl 2 opens it read-only; use a new database for ZipStrain v2 profiles.")
    if writable and len(rows) == 1 and rows[0][0] == 2:
        raise DatabaseVersionError("Schema v2 is read-only until explicitly upgraded. "
                                   "Run metatrawl db migrate --db PATH before writing.")
    supported = (SCHEMA_VERSION,) if writable else (1, 2, SCHEMA_VERSION)
    if len(rows) != 1 or rows[0][0] not in supported:
        raise DatabaseVersionError(f"Unsupported MetaTrawl database schema: {[row[0] for row in rows]!r}; writable schema={SCHEMA_VERSION}. "
                         "Use MetaTrawl 1.x for schema-v1 writes; use a new database for ZipStrain v2 profiles.")


def database_scope(conn) -> str | None:
    """Never infer a scope for unversioned/v1 projects."""
    if not table_exists(conn, "database_metadata"):
        return None
    version, origin = conn.execute("SELECT schema_version, origin FROM database_metadata WHERE id=1").fetchone()
    if version < 3:
        return "prokaryotic" if version == 2 and origin == "new" else None
    scope = conn.execute("SELECT scope FROM database_metadata WHERE id=1").fetchone()[0]
    if scope not in SCOPES:
        raise DatabaseVersionError(f"Invalid database scope: {scope!r}")
    return scope


def migrate_v2(conn) -> bool:
    """Explicit, transactional metadata upgrade. Never initialize or scan registry tables."""
    check_schema(conn)
    if not table_exists(conn, "database_metadata"):
        raise DatabaseVersionError("Only native MetaTrawl schema v2 databases can be migrated.")
    version, origin = conn.execute("SELECT schema_version, origin FROM database_metadata WHERE id=1").fetchone()
    if origin != "new" or version not in (2, 3):
        raise DatabaseVersionError("Only native MetaTrawl schema v2 databases can be migrated.")
    if version == 3:
        return False
    conn.execute("BEGIN TRANSACTION")
    try:
        conn.execute("ALTER TABLE database_metadata ADD COLUMN scope VARCHAR DEFAULT 'prokaryotic'")
        conn.execute(_RESOLUTIONS_SQL)
        conn.execute("INSERT INTO metatrawl_migrations VALUES ('schema_v3', ?)", [time.time()])
        event(conn, kind="schema-migration", details={"from": 2, "to": 3, "scope": "prokaryotic"})
        conn.execute("UPDATE database_metadata SET schema_version=3 WHERE id=1")
        conn.execute("COMMIT")
    except Exception:
        conn.rollback()
        raise
    return True


def install_metadata(conn, *, scope=None) -> None:
    """Create version and provenance tables for a new database, once."""
    if scope is not None and scope not in SCOPES:
        raise DatabaseVersionError(f"Unsupported database scope: {scope!r}")
    if table_exists(conn, "database_metadata"):
        if scope is not None and database_scope(conn) != scope:
            raise DatabaseVersionError("Database scope is immutable. Create a separate database for another scope.")
        return
    conn.execute("BEGIN TRANSACTION")
    try:
        conn.execute('''
            CREATE TABLE database_metadata (
                id INTEGER PRIMARY KEY CHECK (id=1), database_uuid VARCHAR NOT NULL,
                schema_version INTEGER NOT NULL, created_at DOUBLE NOT NULL,
                created_by VARCHAR NOT NULL, origin VARCHAR NOT NULL,
                accepted_contract_id VARCHAR, scope VARCHAR NOT NULL CHECK(scope IN ('prokaryotic','viral')));
            CREATE TABLE profiling_contracts (
                contract_id VARCHAR PRIMARY KEY, parameters_json VARCHAR NOT NULL,
                created_at DOUBLE NOT NULL);
            CREATE TABLE workflow_runs (
                run_id VARCHAR PRIMARY KEY, started_at DOUBLE NOT NULL, finished_at DOUBLE,
                status VARCHAR NOT NULL, contract_id VARCHAR, details_json VARCHAR NOT NULL);
            CREATE TABLE sample_provenance (
                sample_id VARCHAR PRIMARY KEY, contract_id VARCHAR, provenance_status VARCHAR NOT NULL,
                workflow_run_id VARCHAR, manifest_json VARCHAR NOT NULL, updated_at DOUBLE NOT NULL);
            CREATE TABLE profile_references (
                genome VARCHAR NOT NULL, reference_id VARCHAR NOT NULL,
                details_json VARCHAR NOT NULL, PRIMARY KEY(genome, reference_id));
            CREATE TABLE profiling_contract_assets (
                contract_id VARCHAR NOT NULL, asset_kind VARCHAR NOT NULL,
                asset_hash VARCHAR NOT NULL, PRIMARY KEY(contract_id, asset_kind));
            CREATE TABLE provenance_events (
                event_id VARCHAR PRIMARY KEY, created_at DOUBLE NOT NULL,
                sample_id VARCHAR, workflow_run_id VARCHAR, kind VARCHAR NOT NULL, details_json VARCHAR NOT NULL);
            CREATE TABLE IF NOT EXISTS metatrawl_migrations (
                name VARCHAR PRIMARY KEY, applied_at DOUBLE NOT NULL);
        ''')
        now = time.time()
        conn.execute(_RESOLUTIONS_SQL)
        conn.execute("INSERT INTO database_metadata VALUES (1, ?, ?, ?, ?, 'new', NULL, ?)",
                     [str(uuid.uuid4()), SCHEMA_VERSION, now, package_versions()["metatrawl"], scope or "prokaryotic"])
        conn.execute("INSERT INTO metatrawl_migrations VALUES ('provenance_schema_v1', ?)", [now])
        conn.execute("COMMIT")
    except Exception:
        conn.execute("ROLLBACK")
        raise


@lru_cache(maxsize=1)
def zipstrain_defaults() -> dict:
    # Resolve defaults from the installed producer, not today's MetaTrawl defaults.
    from zipstrain import profile, utils
    return {
        "min_read_ani": profile.PROFILE_MIN_READ_ANI_DEFAULT,
        "null_model": {"error_rate": utils.NULL_MODEL_ERROR_RATE_DEFAULT,
                       "max_total_reads": utils.NULL_MODEL_MAX_COVERAGE_DEFAULT,
                       "p_threshold": utils.NULL_MODEL_P_THRESHOLD_DEFAULT,
                       "model_type": "poisson"},
    }


def profiling_contract(config, *, scope="prokaryotic", fixed=False) -> dict:
    values = asdict(config)
    caller = values.pop("gene_calling_engine")
    calling = ({"engine": "provided"} if fixed else
               get_gene_calling_engine(scope, caller).scientific_contract())
    values.pop("null_model", None)
    # Backend choice is operational; scientific filters and hashes stay stable.
    values.pop("backend", None)
    engine = get_alignment_engine(values.pop("alignment_engine", "bowtie2"))
    defaults = zipstrain_defaults()
    if values["min_read_ani"] is None:
        values["min_read_ani"] = defaults["min_read_ani"]
    return {"contract_version": 3, "profile_generation": 2, "profile": values,
            "scope": scope, "gene_calling": calling,
            "null_model": null_model_settings(config),
            "alignment": engine.scientific_contract(),
            "single_end_read_inclusion": "all-mapped"}


def validate_contract(contract: dict) -> None:
    if not isinstance(contract, dict) or contract.get("contract_version") not in (1, 2, 3):
        raise ValueError("Unsupported or missing profiling contract_version (expected 1, 2 or 3).")
    if contract["contract_version"] == 3:
        calling = contract.get("gene_calling")
        if (contract.get("scope") not in SCOPES or not isinstance(calling, dict)
                or not isinstance(calling.get("engine"), str) or not calling["engine"]):
            raise ValueError("V3 contracts require scope and gene_calling.engine.")
        name = calling["engine"]
        if name in DEFAULT_CALLERS.values() and DEFAULT_CALLERS[contract["scope"]] != name:
            raise ValueError(f"Gene calling engine {name} does not support scope {contract['scope']}.")
    required = {"min_mapq", "min_baseq", "min_freq", "min_read_ani", "read_inclusion"}
    if not isinstance(contract.get("profile"), dict) or not required <= contract["profile"].keys():
        raise ValueError("Profiling contract must contain all effective profile settings.")
    if not all(key in contract for key in ("null_model", "alignment", "single_end_read_inclusion")):
        raise ValueError("Profiling contract is missing null_model, alignment, or single_end_read_inclusion.")
    profile = contract["profile"]
    if contract["contract_version"] >= 2:
        if contract.get("profile_generation") != 2:
            raise ValueError("V2 profiling contracts require profile_generation=2")
        if type(profile.get("collect_codons")) is not bool:
            raise ValueError("Invalid profiling contract collect_codons")
        if profile.get("allele_integration") not in ("consensus", "weighted"):
            raise ValueError("Invalid profiling contract allele_integration")
    for key in ("min_mapq", "min_baseq"):
        if type(profile[key]) is not int or profile[key] < 0:
            raise ValueError(f"Invalid profiling contract {key}.")
    for key in ("min_freq", "min_read_ani"):
        if type(profile[key]) not in (int, float) or not 0 <= profile[key] <= 1:
            raise ValueError(f"Invalid profiling contract {key}.")
    if profile["read_inclusion"] not in ("paired", "proper-pairs", "all-mapped"):
        raise ValueError("Invalid profiling contract read_inclusion.")
    model = contract["null_model"]
    if not isinstance(model, dict) or not {"error_rate", "max_total_reads", "p_threshold", "model_type"} <= model.keys():
        raise ValueError("Incomplete null-model settings in profiling contract.")
    NullModelConfig(**{key: model[key] for key in ("error_rate", "max_total_reads", "p_threshold", "model_type")})
    if not isinstance(contract["alignment"], dict):
        raise ValueError("Invalid alignment settings in profiling contract.")
    canonical(contract)


def differences(expected, actual, prefix="") -> list[str]:
    if isinstance(expected, dict) and isinstance(actual, dict):
        result = []
        for key in sorted(expected.keys() | actual.keys()):
            result.extend(differences(expected.get(key), actual.get(key), f"{prefix}.{key}" if prefix else key))
        return result
    return [] if expected == actual else [f"{prefix}: database={expected!r} incoming={actual!r}"]


def contract_differences(expected: dict, actual: dict) -> list[str]:
    # Historical manifests did not distinguish provided annotations from Prodigal.
    # Compare the shared fields without rewriting the old hash or inventing evidence.
    if {expected.get("contract_version"), actual.get("contract_version")} == {2, 3}:
        old, new = (expected, actual) if expected["contract_version"] == 2 else (actual, expected)
        if new["scope"] == "prokaryotic" and new["gene_calling"] in (
                {"engine": "prodigal", "mode": "single"}, {"engine": "provided"}):
            new = {k: v for k, v in new.items() if k not in ("scope", "gene_calling")}
            new["contract_version"] = 2
            return differences(old, new) if old is expected else differences(new, old)
    return differences(expected, actual)


def compatibility_issues(conn, contract: dict | None) -> list[str]:
    issues = []
    if contract is None:
        issues.append("incoming profile has unknown historical settings (no provenance manifest)")
    else:
        validate_contract(contract)
        if contract.get("scope", "prokaryotic") != database_scope(conn):
            raise ValueError("Cannot mix database scopes, even with --allow-incompatible-profiles.")
    baseline = conn.execute("SELECT accepted_contract_id FROM database_metadata WHERE id=1").fetchone()[0]
    if baseline and contract is not None:
        expected = json.loads(conn.execute("SELECT parameters_json FROM profiling_contracts WHERE contract_id=?", [baseline]).fetchone()[0])
        issues.extend(contract_differences(expected, contract))
    if contract is not None and conn.execute("SELECT 1 FROM sample_provenance WHERE contract_id IS NULL LIMIT 1").fetchone():
        issues.append("existing samples have legacy-unknown profiling settings")
    return issues


def require_compatible(issues: list[str], allow: bool) -> None:
    if issues and allow:
        from metatrawl.logging import WorkflowLogger
        WorkflowLogger().emit(step="provenance", status="warning", differences="; ".join(issues),
                              override="--allow-incompatible-profiles")
    if issues and not allow:
        raise ValueError("Profiling compatibility cannot be established:\n  " + "\n  ".join(issues) +
                         "\nUse --allow-incompatible-profiles to acknowledge these differences; they will be recorded.")


def event(conn, *, kind, details, sample_id=None, run_id=None) -> None:
    conn.execute("INSERT INTO provenance_events VALUES (?, ?, ?, ?, ?, ?)",
                 [str(uuid.uuid4()), time.time(), sample_id, run_id, kind, canonical(details)])


def register_contract(conn, contract) -> str:
    validate_contract(contract)
    identity = fingerprint(contract)
    conn.execute("INSERT OR IGNORE INTO profiling_contracts VALUES (?, ?, ?)", [identity, canonical(contract), time.time()])
    conn.execute("UPDATE database_metadata SET accepted_contract_id=? WHERE id=1 AND accepted_contract_id IS NULL", [identity])
    return identity


def sylph_hash(conn):
    """A project-wide asset, independent of changes to other contract settings."""
    row = conn.execute("""
        SELECT asset_hash FROM profiling_contract_assets
        JOIN database_metadata ON accepted_contract_id=contract_id
        WHERE asset_kind='sylph'
    """).fetchone()
    return row[0] if row else None


def _check_sylph(conn, digest, issues):
    if digest is None:
        return
    if not isinstance(digest, str) or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
        raise ValueError("Invalid Sylph SHA-256 in provenance.")
    expected = sylph_hash(conn)
    if expected and digest != expected:
        issues.append(f"sylph.database_hash: database={expected} incoming={digest}")


def _bind_sylph(conn, digest):
    if digest and sylph_hash(conn) != digest:
        conn.execute("""
            INSERT OR REPLACE INTO profiling_contract_assets
            SELECT accepted_contract_id, 'sylph', ? FROM database_metadata WHERE id=1
        """, [digest])


def load_resolutions(conn):
    from metatrawl.references import Resolution
    known = {genome: Resolution(genome, "exact") for genome, in
             conn.execute("SELECT DISTINCT genome FROM profile_references").fetchall()}
    for requested, effective, reason in conn.execute(
            "SELECT requested, effective, reason FROM reference_resolutions").fetchall():
        known[requested] = Resolution(effective, reason)
    return known


def _record_resolutions(conn, mappings, references, issues):
    """Persist the actual project mapping, not the path to a cache on one machine."""
    if not mappings:
        return
    previous = dict(conn.execute(
        "SELECT requested, effective FROM reference_resolutions WHERE requested IN (SELECT unnest(?))",
        [list(mappings)]).fetchall())
    updates = []
    for requested, row in mappings.items():
        effective = row["effective"]
        if effective not in references:
            raise ValueError(f"Resolved reference {effective} absent from sample manifest.")
        if requested not in previous and requested != effective and conn.execute(
                "SELECT 1 FROM profile_references WHERE genome=? LIMIT 1", [requested]).fetchone():
            previous[requested] = requested
        if requested in previous and previous[requested] != effective:
            issues.append(f"reference resolution {requested}: database={previous[requested]} incoming={effective}")
        if previous.get(requested) != effective:
            updates.append((requested, effective, row["reason"]))
    if updates:
        requested, effective, reasons = zip(*updates)
        conn.execute("""
            INSERT OR REPLACE INTO reference_resolutions
            SELECT unnest(?), unnest(?), unnest(?), ?
        """, [list(requested), list(effective), list(reasons), time.time()])


def start_run(conn, *, contract, details, allow=False) -> str:
    """Preflight and record one workflow invocation before expensive work starts."""
    conn.execute("BEGIN TRANSACTION")
    try:
        issues = compatibility_issues(conn, contract)
        _check_sylph(conn, details.get("sylph_sha256"), issues)
        require_compatible(issues, allow)
        identity = register_contract(conn, contract)
        _bind_sylph(conn, details.get("sylph_sha256"))
        run_id = str(uuid.uuid4())
        conn.execute("INSERT INTO workflow_runs VALUES (?, ?, NULL, 'running', ?, ?)",
                     [run_id, time.time(), identity, canonical(details)])
        if issues:
            event(conn, kind="compatibility-override", details=issues, run_id=run_id)
        conn.execute("COMMIT")
        return run_id
    except Exception:
        conn.execute("ROLLBACK")
        raise


def finish_run(conn, run_id, status) -> None:
    conn.execute("UPDATE workflow_runs SET status=?, finished_at=? WHERE run_id=?", [status, time.time(), run_id])


def manifest_path(profile_file: Path) -> Path:
    return Path(str(profile_file) + ".provenance.json")


def read_manifest(profile_file: Path, sample_id: str, explicit_path: Path | None = None) -> dict | None:
    path = explicit_path or manifest_path(profile_file)
    if not path.exists():
        if explicit_path:
            raise FileNotFoundError(f"Provenance manifest does not exist: {path}")
        return None
    value = json.loads(path.read_text())
    if not isinstance(value, dict) or value.get("manifest_version") != MANIFEST_VERSION or value.get("sample_id") != sample_id:
        raise ValueError(f"Invalid provenance manifest version or sample identity: {path}")
    validate_contract(value.get("contract"))
    if value.get("contract_id") != fingerprint(value["contract"]):
        raise ValueError(f"Provenance contract hash mismatch: {path}")
    if value.get("status") not in ("recorded", "user-declared"):
        raise ValueError(f"Invalid provenance status: {path}")
    if not isinstance(value.get("references"), dict) or not isinstance(value.get("details"), dict):
        raise ValueError(f"Invalid provenance references/details: {path}")
    for reference in value["references"].values():
        if not isinstance(reference, dict) or not {"sequence_hash", "annotation_hash", "scaffolds"} <= reference.keys():
            raise ValueError(f"Incomplete genome reference identity: {path}")
    return value


def record_import(conn, *, sample_id, manifest, allow=False, run_id=None, storage_mode="full") -> None:
    """Called inside the same transaction as profile rows and completion markers."""
    contract = manifest["contract"] if manifest else None
    issues = compatibility_issues(conn, contract)
    references = manifest.get("references", {}) if manifest else {}
    details = manifest["details"] if manifest else {}
    digest = details.get("sylph_sha256")
    _check_sylph(conn, digest, issues)
    _record_resolutions(conn, details.get("reference_resolutions"), references, issues)
    null_hash = manifest.get("details", {}).get("null_model_sha256") if manifest else None
    identity = fingerprint(contract) if contract else None
    if null_hash:
        expected = conn.execute("SELECT asset_hash FROM profiling_contract_assets WHERE contract_id=? AND asset_kind='null-model'", [identity]).fetchone()
        if expected and expected[0] != null_hash:
            issues.append(f"null-model content differs for identical profiling parameters: database={expected[0]} incoming={null_hash}")
    for genome, reference in references.items():
        previous = conn.execute("SELECT details_json FROM profile_references WHERE genome=?", [genome]).fetchall()
        changed = [json.loads(row[0]) for row in previous if json.loads(row[0]) != reference]
        if changed:
            if storage_mode == "allele-mask" and any(old.get("sequence_hash") != reference.get("sequence_hash") for old in changed):
                raise ValueError(f"Cannot change allele-mask reference sequence for {genome}, even with an override.")
            issues.append(f"reference sequence/scaffolds or gene annotation differ for genome {genome}")
    require_compatible(issues, allow)
    identity = register_contract(conn, contract) if contract else None
    if not run_id:
        _bind_sylph(conn, digest)
    if null_hash:
        conn.execute("INSERT OR IGNORE INTO profiling_contract_assets VALUES (?, 'null-model', ?)", [identity, null_hash])
    old = conn.execute("SELECT manifest_json FROM sample_provenance WHERE sample_id=?", [sample_id]).fetchone()
    if old:
        event(conn, kind="sample-provenance-replaced", details=json.loads(old[0]), sample_id=sample_id, run_id=run_id)
    conn.execute("INSERT OR REPLACE INTO sample_provenance VALUES (?, ?, ?, ?, ?, ?)",
                 [sample_id, identity, manifest["status"] if manifest else "legacy-unknown", run_id,
                  canonical(manifest or {}), time.time()])
    for genome, reference in references.items():
        conn.execute("INSERT OR IGNORE INTO profile_references VALUES (?, ?, ?)", [genome, fingerprint(reference), canonical(reference)])
    if issues:
        event(conn, kind="compatibility-override", details=issues, sample_id=sample_id, run_id=run_id)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fasta_records(path, *, full_header=False):
    name = None
    digest = None
    length = 0
    with Path(path).open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, length, digest.hexdigest()
                name = line[1:] if full_header else line[1:].split()[0]
                digest, length = hashlib.sha256(), 0
            else:
                if name is None:
                    raise ValueError(f"Invalid FASTA: {path}")
                sequence = line.upper().encode("ascii")
                digest.update(sequence)
                length += len(sequence)
    if name is not None:
        yield name, length, digest.hexdigest()


def reference_catalog(reference) -> dict:
    """Fingerprint per genome, independent of sample reference concatenation order."""
    mapping = {}
    for line in Path(reference.stb_file).read_text().splitlines():
        if line.strip():
            chrom, genome = line.split()[:2]
            if chrom in mapping:
                raise ValueError(f"Duplicate scaffold in STB: {chrom}")
            mapping[chrom] = genome
    genomes = {}
    for chrom, length, digest in fasta_records(reference.reference_fasta):
        if chrom not in mapping:
            raise ValueError(f"Reference scaffold missing from STB: {chrom}")
        entry = genomes.setdefault(mapping[chrom], {"scaffolds": [], "genes": []})
        entry["scaffolds"].append([chrom, length, digest])
    for header, length, digest in fasta_records(reference.gene_fasta, full_header=True):
        gene = header.split()[0]
        chrom = gene.rsplit("_", 1)[0]
        if chrom not in mapping:
            raise ValueError(f"Gene scaffold missing from STB: {gene}")
        genomes[mapping[chrom]]["genes"].append([gene, length, digest, header])
    return {genome: {"sequence_hash": fingerprint(sorted(entry["scaffolds"])),
                     "annotation_hash": fingerprint(sorted(entry["genes"])),
                     "scaffolds": sorted(entry["scaffolds"])} for genome, entry in genomes.items()}


def write_manifest(*, profile_file, sample_id, contract, references, details, status="recorded") -> None:
    payload = {"manifest_version": MANIFEST_VERSION, "sample_id": sample_id,
               "status": status, "contract": contract, "contract_id": fingerprint(contract),
               "references": references, "details": details, "created_at": time.time()}
    target = manifest_path(profile_file)
    temporary = target.with_name(f".{target.name}.{uuid.uuid4().hex}.tmp")
    temporary.write_text(canonical(payload) + "\n")
    temporary.replace(target)


def null_model_settings(config=None) -> dict:
    """Resolve effective values without changing historical default contracts."""
    values = dict(zipstrain_defaults()["null_model"])
    if config is not None:
        values.update({key: value for key, value in asdict(config.null_model).items() if value is not None})
    NullModelConfig(**values)
    return values


def null_model_options(config=None) -> list[str]:
    values = null_model_settings(config)
    return ["--error-rate", str(values["error_rate"]), "--max-total-reads", str(values["max_total_reads"]),
            "--p-threshold", str(values["p_threshold"]), "--model-type", values["model_type"]]


def describe(conn) -> dict:
    if not table_exists(conn, "database_metadata"):
        return {"schema_version": "legacy-unversioned", "provenance": "legacy-unknown"}
    check_schema(conn)
    names = [item[0] for item in conn.execute("SELECT * FROM database_metadata LIMIT 0").description]
    result = dict(zip(names, conn.execute("SELECT * FROM database_metadata").fetchone()))
    result["scope"] = database_scope(conn)
    if result["schema_version"] >= 3:
        result["sylph_sha256"] = sylph_hash(conn)
    if table_exists(conn, "profile_storage"):
        storage = conn.execute("SELECT mode, format_version, min_cov, codec FROM profile_storage WHERE id=1").fetchone()
        if storage:
            result["profile_storage"] = dict(zip(("mode", "format_version", "min_cov", "codec"), storage))
    result["sample_provenance"] = dict(conn.execute("SELECT provenance_status, count(*) FROM sample_provenance GROUP BY provenance_status").fetchall())
    result["contracts"] = [{"contract_id": row[0], "parameters": json.loads(row[1])} for row in conn.execute("SELECT contract_id, parameters_json FROM profiling_contracts ORDER BY contract_id").fetchall()]
    return result


def operational_config(config) -> dict:
    """Keep execution settings without persisting potentially secret env values."""
    result = asdict(config)
    for stage in result["stages"].values():
        stage["environment"] = {key: "<set>" for key in stage.get("environment", {})}
    return result
