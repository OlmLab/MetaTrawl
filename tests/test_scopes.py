"""Scope, migration, reference provenance and cache regressions."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, replace
import gzip
from io import BytesIO
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import time
import zipfile

from click.testing import CliRunner
import duckdb
import polars as pl
import pytest

from metatrawl import cache, db, open_database, provenance, references, workflows
from metatrawl.cli import cli
from metatrawl.config import ProfileConfig, load_workflow_config
from metatrawl.gene_calling import get_gene_calling_engine, validate_gene_fasta
from metatrawl.references import Resolution
from test_provenance import bundle


def v2_database(path):
    original = bundle(path.parent, "S1")
    manifest = provenance.read_manifest(original.profile_file, "S1")
    legacy = {k: v for k, v in manifest["contract"].items() if k not in {"scope", "gene_calling"}}
    legacy["contract_version"] = 2
    provenance.write_manifest(profile_file=original.profile_file, sample_id="S1", contract=legacy,
                              references={}, details={})
    with db.connect(path) as conn:
        db.import_profile_bundle(conn, original, add_run_if_missing=True)
        conn.execute("DROP TABLE reference_resolutions")
        conn.execute("CREATE TABLE old_meta AS SELECT * EXCLUDE(scope) FROM database_metadata")
        conn.execute("DROP TABLE database_metadata")
        conn.execute("""
            CREATE TABLE database_metadata (
                id INTEGER PRIMARY KEY CHECK(id=1), database_uuid VARCHAR NOT NULL,
                schema_version INTEGER NOT NULL, created_at DOUBLE NOT NULL,
                created_by VARCHAR NOT NULL, origin VARCHAR NOT NULL, accepted_contract_id VARCHAR)
        """)
        conn.execute("INSERT INTO database_metadata SELECT * REPLACE(2 AS schema_version) FROM old_meta")
        conn.execute("DROP TABLE old_meta")
        return conn.execute("SELECT database_uuid, accepted_contract_id FROM database_metadata").fetchone()


def test_explicit_metadata_only_upgrade(tmp_path):
    path = tmp_path / "test.duckdb"
    identity = v2_database(path)
    assert open_database(path).metadata()["schema_version"] == 2
    with pytest.raises(provenance.DatabaseVersionError, match="db migrate"):
        db.connect(path)
    with duckdb.connect(str(path)) as conn:
        statements = []

        class Audit:
            def execute(self, sql, *args):
                statements.append(sql)
                return conn.execute(sql, *args)

        assert provenance.migrate_v2(Audit())
        assert all("profile_positions" not in sql.lower() for sql in statements)
        assert conn.execute("SELECT database_uuid, accepted_contract_id FROM database_metadata").fetchone() == identity
        assert conn.execute("SELECT sample_id, A FROM profile_positions").fetchall() == [("S1", 5)]
    again = CliRunner().invoke(cli, ["db", "migrate", "--db", str(path)])
    assert again.exit_code == 0 and "migrated=False" in again.output
    assert open_database(path).scope == "prokaryotic"
    with db.connect(path) as conn:
        db.import_profile_bundle(conn, bundle(tmp_path, "S2"), add_run_if_missing=True)
        assert conn.execute("SELECT count(*) FROM profile_positions").fetchone()[0] == 2
        with pytest.raises(ValueError, match="min_freq"):
            db.import_profile_bundle(conn, bundle(tmp_path, "S3", config=ProfileConfig(min_freq=.1)),
                                     add_run_if_missing=True)


def test_migration_rolls_back(tmp_path):
    path = tmp_path / "test.duckdb"
    v2_database(path)
    with duckdb.connect(str(path)) as conn:
        conn.execute("CREATE TABLE reference_resolutions (existing INTEGER)")
        with pytest.raises(duckdb.Error):
            provenance.migrate_v2(conn)
        assert conn.execute("SELECT schema_version FROM database_metadata").fetchone() == (2,)
        assert "scope" not in conn.table("database_metadata").columns


@pytest.mark.parametrize("version,origin", [(1, "new"), (2, "legacy-adopted")])
def test_migration_rejects_non_native_projects(tmp_path, version, origin):
    path = tmp_path / "old.duckdb"
    v2_database(path)
    with duckdb.connect(str(path)) as conn:
        conn.execute("UPDATE database_metadata SET schema_version=?, origin=?", [version, origin])
    result = CliRunner().invoke(cli, ["db", "migrate", "--db", str(path)])
    assert result.exit_code == 1 and "Only native" in result.output
    with duckdb.connect(str(path), read_only=True) as conn:
        assert provenance.database_scope(conn) is None
        assert "scope" not in conn.table("database_metadata").columns


def test_checkpoint_published_last(tmp_path):
    for name in ("reference.fna", "genes.fna", "reference.stb"):
        (tmp_path / name).write_text("data")
    assert workflows._cached_reference(tmp_path, require_metadata=True) is None
    workflows._write_checkpoint(tmp_path / "resolution.json", {
        "resolutions": {"a": asdict(Resolution("b", "replaced"))},
    })
    assert workflows._cached_reference(tmp_path, require_metadata=True).resolutions["a"].effective == "b"


@pytest.mark.parametrize("scope,engine", [("prokaryotic", "prodigal"), ("viral", "prodigal-gv")])
def test_cli_scope_is_immutable(tmp_path, scope, engine):
    p = str(tmp_path / "x.duckdb")
    cli_runner = CliRunner()
    assert cli_runner.invoke(cli, ["init", "--db", p, "--scope", scope]).exit_code == 0
    assert cli_runner.invoke(cli, ["init", "--db", p]).exit_code == 0
    assert open_database(p).scope == scope
    template = cli_runner.invoke(cli, ["database", "contract-template", "--db", p])
    assert json.loads(template.output)["gene_calling"]["engine"] == engine
    wrong = "viral" if scope == "prokaryotic" else "prokaryotic"
    result = cli_runner.invoke(cli, ["init", "--db", p, "--scope", wrong])
    assert result.exit_code == 1 and "immutable" in result.output
    with db.connect(p) as conn, pytest.raises(ValueError, match="mix database scopes"):
        provenance.start_run(conn, contract=provenance.profiling_contract(ProfileConfig(), scope=wrong),
                             details={}, allow=True)
    assert open_database(p).scope == scope


def test_sylph_hash_once_per_invocation_override_rebinds(tmp_path, monkeypatch, capsys):
    path = tmp_path / "x.duckdb"
    with db.connect(path) as conn:
        db.add_runs(conn, ["A", "B"])
    runs, hashed = [], []
    hash_file = provenance.sha256_file
    monkeypatch.setattr(provenance, "sha256_file", lambda p: hashed.append(p) or hash_file(p))
    monkeypatch.setattr(workflows, "profile_sra_runs", lambda **kw: runs.append(kw["reference_plan"]) or {})
    index = tmp_path / "a.syldb"
    index.write_bytes(b"first")
    args = dict(db_file=path, scratch_dir=tmp_path/"scratch", cache_dir=tmp_path/"cache",
                output_dir=tmp_path/"out", check_dependencies=False)
    workflows.sync_remaining_profiles(**args, sylph_db=index)
    assert hashed == [index.resolve()]
    index = index.rename(tmp_path / "b.syldb")
    workflows.sync_remaining_profiles(**args, sylph_db=index)
    index.write_bytes(b"other")
    with pytest.raises(ValueError, match="sylph.database_hash"):
        workflows.sync_remaining_profiles(**args, sylph_db=index)
    assert len(runs) == 2
    workflows.sync_remaining_profiles(**args, sylph_db=index, allow_incompatible_profiles=True)
    assert "status=warning" in capsys.readouterr().err
    workflows.sync_remaining_profiles(**args, sylph_db=index)
    assert open_database(path).metadata()["sylph_sha256"] == hash_file(index)
    with db.connect_read_only(path) as conn:
        assert conn.execute("SELECT count(*) FROM provenance_events WHERE kind='compatibility-override'").fetchone() == (1,)


def test_stage_alias_and_contract(tmp_path):
    path = tmp_path / "config.toml"
    path.write_text('[profile]\ngene_calling_engine="prodigal-gv"\n[stages.prodigal]\nworkers=7\nexecution="slurm"\n')
    config = load_workflow_config(path, threads=1, sample_count=1)
    assert config.stage("gene_calling").workers == 7
    assert config.stage("gene_calling").execution == "slurm"
    assert provenance.profiling_contract(config.profile, scope="viral")["gene_calling"]["mode"] == "meta"
    with pytest.raises(ValueError, match="does not support"):
        provenance.profiling_contract(config.profile)
    wrong = provenance.profiling_contract(config.profile, scope="viral")
    with pytest.raises(ValueError, match="does not support"):
        provenance.validate_contract(dict(wrong, scope="prokaryotic"))
    path.write_text(path.read_text() + "\n[stages.gene_calling]\nthreads=8\n")
    with pytest.raises(ValueError, match="not both"):
        load_workflow_config(path, threads=1, sample_count=1)


def caller(genome, dest):
    dest.write_text(">c_1 # 1 # 3 # 1 # ID=1;genetic_code=11\nACG\n")


def test_caller_plugin_and_cache_selection(tmp_path, monkeypatch):
    from metatrawl import gene_calling

    class Custom(gene_calling.ProdigalEngine):
        name = "test-adapter"

        def normalize_output(self, output):
            output.write_text(output.read_text().replace("custom-header", "c_1 # 1 # 3 # 1"))

    class Entry:
        def load(self):
            return Custom

    def plugins(*, group, name):
        assert group == "metatrawl.gene_calling_engines" and name == Custom.name
        return [Entry()]

    monkeypatch.setattr(gene_calling, "entry_points", plugins)
    try:
        adapter = get_gene_calling_engine("prokaryotic", Custom.name)
        with pytest.raises(ValueError, match="does not support"):
            get_gene_calling_engine("viral", Custom.name)
        for engine, key, run in [
            (adapter, "custom", lambda _, path: path.write_text(">custom-header\nACG\n")),
            (get_gene_calling_engine("prokaryotic"), "standard", caller),
        ]:
            manager = cache.GenomeCache(tmp_path, engine=engine, caller_runner=run,
                                         downloader=lambda _, path: path.write_text(">c\nACG\n"))
            assert manager.prepare_accession(key)[1].read_text().startswith(">c_1 #")
        assert cache.sync_matrix_requirement_files(cache_dir=tmp_path).accessions == ("standard",)
        assert cache.sync_matrix_requirement_files(cache_dir=tmp_path, engine=adapter).accessions == ("custom",)
    finally:
        get_gene_calling_engine.cache_clear()


def test_replacing_project_reference_requires_acknowledgement(tmp_path):
    old, new = "GCA_123.1", "GCA_123.3"

    def download(accession, output):
        if accession == old:
            raise references.ReplacementAvailable(Resolution(new, "suppressed"))
        output.write_text(">c\nACG\n")

    manager = cache.GenomeCache(tmp_path, downloader=download, caller_runner=caller,
                                 resolutions={old: Resolution(old, "exact")})
    with pytest.raises(ValueError, match="allow-incompatible-profiles"):
        manager.prepare_accession(old)
    assert manager.resolutions[old].effective == old
    manager.allow_changes = True
    assert manager.prepare_accession(old)[0].stem == new


def test_resolution_may_not_switch_assembly_roots(monkeypatch):
    report = {"reports": [{"accession": "GCA_123.1", "current_accession": "GCA_321.1"}]}
    monkeypatch.setattr(references, "urlopen", lambda *a, **kw: BytesIO(json.dumps(report).encode()))
    with pytest.raises(ValueError, match="revision chain"):
        references.lookup_revision("GCA_123.1")


def test_fixed_reference_contract_does_not_load_a_caller(monkeypatch):
    monkeypatch.setattr(provenance, "get_gene_calling_engine", lambda *a: pytest.fail("caller selected"))
    contract = provenance.profiling_contract(ProfileConfig(), scope="viral", fixed=True)
    assert contract["gene_calling"] == {"engine": "provided"}
    assert contract["scope"] == "viral"


def test_gene_calling_slurm_script_and_retries(tmp_path, monkeypatch):
    from metatrawl.execution import WorkflowRuntime
    from metatrawl.logging import WorkflowLogger

    tool = tmp_path / "prodigal-gv"
    tool.write_text("""#!/bin/bash
set -eu
if [[ $1 == -v ]]; then echo "test-gv 1" >&2; exit 0; fi
[[ $1 == -i && $3 == -d && $5 == -p && $6 == meta ]] || exit 42
echo '>c_1 # 1 # 3 # 1 # genetic_code=11' > "$4"
echo 'ACG' >> "$4"
""")
    tool.chmod(0o700)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    path = tmp_path / "settings.toml"
    path.write_text('[stages.gene_calling]\nthreads=3\nexecution="slurm"\nretries=1\n')
    config = load_workflow_config(path, threads=1, sample_count=1)
    (tmp_path / "test.fna").write_text(">c\nACG\n")
    plan = workflows.ReferencePlan(provenance.profiling_contract(config.profile, scope="viral"), None, tmp_path)
    jobs = []

    def sbatch(cmd, **options):
        assert cmd[0] == "sbatch" and cmd[cmd.index("--cpus-per-task")+1] == "3"
        jobs.append(cmd[-1])
        if len(jobs) == 1:
            raise subprocess.CalledProcessError(1, cmd, stderr="PREEMPTED")
        return subprocess.run(["bash", cmd[-1]], **options)

    logger = WorkflowLogger()
    runtime = WorkflowRuntime(config, logger=logger, state_dir=tmp_path, runner=sbatch)
    manager = workflows._workflow_cache(tmp_path / "cache with spaces", config, runtime, logger, plan, {}, False)
    prepared = manager.prepare_reference(accessions=["test"], output_dir=tmp_path / "output")
    assert len(jobs) == 2
    assert prepared.callers["test"]["version"] == "test-gv 1"
    assert prepared.gene_fasta.read_text().strip().endswith("ACG")


def test_local_cache_shared_sequence_isolated_annotations(tmp_path):
    directory = tmp_path / "local"
    directory.mkdir()
    (directory / "custom_1.fa.gz").write_bytes(gzip.compress(b">c\nACG\n"))
    resolve = references.LocalReferenceResolver(directory)
    root = tmp_path / "cache"
    files = []
    for scope in ("prokaryotic", "viral"):
        engine = get_gene_calling_engine(scope)
        manager = cache.GenomeCache(root, resolver=resolve, engine=engine, caller_runner=caller)
        files.append(manager.prepare_accession("custom_1"))
        assert manager.gene_range_table_path("custom_1").read_text() == "c_1\tc\t1\t3\n"
        manager.caller_runner = lambda *a: pytest.fail("should have reused annotations")
        assert manager.prepare_accession("custom_1") == files[-1]
    assert files[0][0] == files[1][0] and files[0][1] != files[1][1]
    assert files[0][0].read_text() == ">c\nACG\n"
    (directory / "custom_1.fa.gz").write_bytes(gzip.compress(b">c\nTTT\n"))
    with pytest.raises(ValueError, match="differs from cached"):
        cache.GenomeCache(root, resolver=resolve, caller_runner=caller).prepare_accession("custom_1")
    assert files[0][0].read_text() == ">c\nACG\n"
    (directory / "custom_1.fna").touch()
    with pytest.raises(ValueError, match="Ambiguous"):
        references.LocalReferenceResolver(directory)


@pytest.mark.parametrize("attr", ["transl_table=15", "genetic_code=4", "transl_table=11;genetic_code=15", "ID=1"])
def test_unsupported_codes_rejected_before_publication(tmp_path, attr):
    path = tmp_path / "test.fna"
    path.write_text(f">c_1 # 1 # 3 # 1 # {attr}\nAAA\n")
    with pytest.raises(ValueError, match="genetic code"):
        validate_gene_fasta(path, require_code=True)


def test_one_lookup_and_direct_jump_to_current(tmp_path, monkeypatch):
    old, new = "GCA_123.1", "GCA_123.4"
    downloads, lookups = [], []

    def lookup(url, timeout):
        lookups.append(url)
        return BytesIO(json.dumps({"reports": [dict(accession=old, current_accession=new,
                       assembly_info={"assembly_status": "suppressed"})]}).encode())

    def command(cmd):
        acc = cmd[4]
        downloads.append(acc)
        time.sleep(.05)
        with zipfile.ZipFile(cmd[-1], "w") as f:
            if acc == new:
                f.writestr(f"ncbi_dataset/data/{new}/{new}_genomic.fna", ">c\nACG\n")

    monkeypatch.setattr(references, "urlopen", lookup)
    resolver = references.NCBIAssemblyResolver(
        lambda *a, **kw: cache.download_genome_with_datasets(*a, **kw, command_runner=command, retry_delays=()))
    manager = cache.GenomeCache(tmp_path, downloader=resolver.fetch, caller_runner=caller, download_workers=1)
    with ThreadPoolExecutor(8) as pool:
        files = list(pool.map(manager.prepare_accession, [old]*20))
    assert downloads == [old, new] and len(lookups) == 1
    assert all(pair[0].stem == new for pair in files)
    assert not manager.genome_fasta_path(old).exists()
    merged = manager.prepare_reference(accessions=[old, new], output_dir=tmp_path / "merged")
    assert merged.stb_file.read_text() == f"c\t{new}\n"
    assert merged.resolutions[old] == Resolution(new, "suppressed")


@pytest.mark.parametrize("permanent", [True, False])
def test_negative_cache_confirmed_failures_only(tmp_path, permanent):
    calls = []

    def fail(acc, path):
        calls.append(acc)
        raise cache.GenomeUnavailableError("unavailable", permanent=permanent)

    manager = cache.GenomeCache(tmp_path, downloader=fail)
    for _ in range(3):
        with pytest.raises(cache.GenomeUnavailableError):
            manager.prepare_accession("GCA_123.1")
    assert len(calls) == (1 if permanent else 3)


def test_replacement_join_and_provenance(tmp_path):
    old, new = "GCA_123.1", "GCA_123.4"
    ref = {"sequence_hash": "a", "annotation_hash": "b", "scaffolds": []}
    sample = bundle(tmp_path, "S1", references={new: ref},
                    details={"reference_resolutions": {old: asdict(Resolution(new, "suppressed"))}})
    table = tmp_path / "hits.tsv"
    table.write_text(f"Genome_file\tTaxonomic_abundance\n/db/{old}_genomic.fna\t55\n")
    sample = replace(sample, sylph_abundance_file=table)
    pl.DataFrame(dict(genome=[new], coverage=[5.0], breadth=[1.0], ber=[1.0])).write_parquet(sample.genome_stats_file)
    path = tmp_path / "project.duckdb"
    with db.connect(path) as conn:
        db.import_profile_bundle(conn, sample, add_run_if_missing=True)
        assert conn.execute("SELECT genome,accession FROM sylph_abundance").fetchone() == (new, old)
        assert db.eligible_sample_ids(conn, genome=new, filters=db.MatrixFilters(min_sylph_abundance=50)) == ["S1"]
        assert provenance.load_resolutions(conn)[old].effective == new
    assert open_database(path).reference_resolutions().collect()["requested"].to_list() == [old]


@pytest.mark.parametrize("mode", ["full", "allele-mask"])
@pytest.mark.parametrize("staged", [False, True])
def test_native_custom_reference_through_comparison(tmp_path, mode, staged, monkeypatch):
    """Exercise actual external tools on synthetic, non-biological random inputs."""
    from zipstrain import matrix_pairs

    tools = ["sylph", "prodigal-gv", "bowtie2", "bowtie2-build", "samtools", "zipstrain"]
    missing = [tool for tool in tools if not shutil.which(tool)]
    if missing:
        pytest.skip("External integration tools missing: " + ", ".join(missing))
    refdir = tmp_path / "ref"
    refdir.mkdir()
    genome = "local_123.4"
    ref = refdir / f"{genome}.fna"
    sequence = "".join(random.Random(99).choices("ACGT", k=5000))
    ref.write_text(f">test\n{sequence}\n")
    subprocess.run(["sylph", "sketch", str(ref), "-o", str(tmp_path / "index"), "-c", "10"],
                   check=True, capture_output=True)
    path = tmp_path / "project.duckdb"
    root = tmp_path / "cache"
    with db.connect(path, scope="viral") as conn:
        if mode == "allele-mask":
            db.configure_profile_storage(conn, mode=mode, min_cov=5)
        for sample in ("A", "B"):
            reads = tmp_path / f"{sample}.fastq"
            reads.write_text("".join(f"@r{i}\n{sequence[i:i+100]}\n+\n{'I'*100}\n"
                                     for i in range(0, len(sequence)-99, 10)))
            db.add_local_read_inputs(conn, [db.SampleInput(sample, "local", reads)])
    extra = []
    if staged:
        scratch = tmp_path / "node"
        scratch.mkdir()
        monkeypatch.setenv("NODE_WORK", str(scratch))
        config = tmp_path / "staging.toml"
        config.write_text('[node_local]\npath = "$NODE_WORK"\n' + "".join(
            f"[stages.{name}]\nnode_local = true\n"
            for name in ("sra_download", "sylph", "bowtie_build", "alignment", "profile")
        ))
        extra = ["--workflow-config", str(config), "--collect-codons"]
    result = CliRunner().invoke(cli, [
        "sync-profile", "--db", str(path), "--reference-dir", str(refdir),
        "--sylph-db", str(tmp_path / "index.syldb"), "--cache-dir", str(root),
        "--scratch-dir", str(tmp_path / "scratch"), "--output-dir", str(tmp_path / "out"),
        "--threads", "2", "--skip-dependency-check", "--null-model-max-total-reads", "100",
        *extra,
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    if staged:
        assert not list(scratch.iterdir())
    engine = get_gene_calling_engine("viral")
    files = cache.sync_matrix_requirement_files(cache_dir=root, engine=engine)
    matrix = tmp_path / "result.h5"
    with db.connect(path) as conn:
        assert db.remaining_runs(conn) == []
        assert conn.execute("SELECT DISTINCT genome FROM sylph_abundance").fetchall() == [(genome,)]
        manifest = json.loads(conn.execute("SELECT manifest_json FROM sample_provenance LIMIT 1").fetchone()[0])
        assert "gv" in manifest["details"]["gene_callers"][genome]["version"].lower()
        assert manifest["contract"]["gene_calling"]["engine"] == "prodigal-gv"
        workflows.build_matrix_from_database(
            conn, output_file=matrix, genome=genome, filters=db.MatrixFilters(min_sylph_abundance=1),
            bed_file=files.bed_dir / f"{genome}.bed", stb_file=files.stb_dir / f"{genome}.stb",
            gene_range_table=files.gene_range_dir / f"{genome}.gene_ranges.tsv")
    output = tmp_path / "compare.duckdb"
    matrix_pairs.matrix_compare(matrix_db_file=matrix, output_file=output, calculate="genome_ani+gene_ani", backend="numpy")
    with duckdb.connect(str(output), read_only=True) as conn:
        assert conn.execute("SELECT genome_ani FROM matrix_compare_results").fetchone()[0] == 100
        assert conn.execute("SELECT count(*) FROM matrix_compare_gene_results").fetchone()[0] > 0
