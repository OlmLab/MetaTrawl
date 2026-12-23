"""Exercise real staging scripts without a scheduler, network or cluster storage."""
from dataclasses import replace
import os
from pathlib import Path
import shlex
import signal
import subprocess
import time

import pytest

from metatrawl import workflows
from metatrawl.alignment import get_alignment_engine
from metatrawl.config import WorkflowConfig, load_workflow_config
from metatrawl.execution import WorkflowRuntime
from metatrawl.logging import WorkflowLogger
from metatrawl.staging import StageIO


def runtime(tmp_path, stage="alignment", **settings):
    config = WorkflowConfig.legacy(threads=2, sample_count=1)
    config.stages[stage] = replace(config.stage(stage), node_local=True, **settings)
    return WorkflowRuntime(config, state_dir=tmp_path, logger=WorkflowLogger())


def executable(directory, name, script):
    target = directory / name
    target.write_text("#!/bin/bash\nset -eu\n" + script + "\n")
    target.chmod(0o700)


def test_path_configuration(tmp_path):
    settings = tmp_path / "workflow.toml"
    settings.write_text("""
[node_local]
path = "${SLURM_TMPDIR}"
[stages.bowtie_build]
node_local = true
[stages.alignment]
node_local = true
node_local_path = "/scratch/$USER"
[stages.profile]
node_local = false
""")
    config = load_workflow_config(settings, threads=1, sample_count=1)
    runner = WorkflowRuntime(config, state_dir=tmp_path, logger=WorkflowLogger())
    assert runner.staging_path("bowtie_build") == "${SLURM_TMPDIR}"
    assert runner.staging_path("alignment") == "/scratch/$USER"
    assert runner.staging_path("profile") is None
    assert runner.staging_path("sylph") is None


@pytest.mark.parametrize("text", [
    '[node_local]\npath = ""', '[stages.alignment]\nnode_local = "true"',
    '[stages.profile]\nnode_local_path = 42', '[stages.matrix_build]\nnode_local = true',
])
def test_invalid_staging_config(tmp_path, text):
    settings = tmp_path / "workflow.toml"
    settings.write_text(text)
    with pytest.raises(ValueError):
        load_workflow_config(settings, threads=1, sample_count=1)


@pytest.mark.parametrize("cached", [True, False])
def test_one_slurm_job_for_sra_and_worker_only_paths(tmp_path, monkeypatch, cached):
    monkeypatch.delenv("SLURM_TMPDIR", raising=False)
    node = tmp_path / "job's disk"
    node.mkdir()
    jobs = []
    executable(tmp_path, "prefetch", """
[[ $PWD == "$SLURM_TMPDIR/"* && $4 == sra && $5 == SRR1 ]]
mkdir -p "$4/$5"
echo archive > "$4/$5/$5.sra"
""")
    executable(tmp_path, "fasterq-dump", """
[[ $(cat "$1") == archive && $3 == out && $TMPDIR == "$PWD" ]]
echo read1 > "$3/SRR1_1.fastq"
echo read2 > "$3/SRR1_2.fastq"
echo orphan > "$3/SRR1.fastq"
touch "$TMPDIR/not-for-publication"
""")

    def sbatch(cmd, **options):
        assert cmd[0] == "sbatch"
        jobs.append(Path(cmd[-1]).read_text())
        options["env"]["SLURM_TMPDIR"] = str(node)
        return subprocess.run(["bash", cmd[-1]], **options)

    worker = runtime(tmp_path, "sra_download", execution="slurm", node_local_path="${SLURM_TMPDIR}",
                     environment={"PATH": f"{tmp_path}:{os.environ['PATH']}"})
    worker.runner = sbatch
    scratch = tmp_path / "shared"
    scratch.mkdir()
    archive = scratch / "sra/SRR1/SRR1.sra"
    if cached:
        archive.parent.mkdir(parents=True)
        archive.write_text("archive")
    reads = workflows._download_and_convert(worker, "SRR1", scratch, archive, WorkflowLogger())
    assert len(jobs) == 1
    assert ("prefetch --max-size" in jobs[0]) is not cached
    assert {path.read_text().strip() for path in reads} == {"read1", "read2", "orphan"}
    assert archive.exists() is cached
    assert not list(node.iterdir())
    assert not list(scratch.rglob("not-for-publication"))


def test_conversion_error_keeps_only_reusable_checkpoint_and_pending_marker(tmp_path):
    node = tmp_path / "node"
    node.mkdir()
    scratch = tmp_path / "scratch"
    archive = scratch / "sra/SRR1/SRR1.sra"
    archive.parent.mkdir(parents=True)
    archive.write_text("original")
    executable(tmp_path, "fasterq-dump", 'echo partial > out/SRR1.fastq; exit 1')
    worker = runtime(tmp_path, "sra_download", node_local_path=str(node),
                     environment={"PATH": f"{tmp_path}:{os.environ['PATH']}"})
    with pytest.raises(RuntimeError):
        workflows._download_and_convert(worker, "SRR1", scratch, archive, WorkflowLogger())
    assert archive.read_text() == "original"
    assert (scratch / "fastq_conversion.pending").exists()
    assert not list((scratch / ".fasterq").iterdir())
    assert not list(node.iterdir())


def test_empty_root_env_fails_before_execution(tmp_path, monkeypatch):
    monkeypatch.setenv("EMPTY_STAGE_ROOT", "")
    stage = StageIO("$EMPTY_STAGE_ROOT/tmp", tmp_path)
    with pytest.raises(RuntimeError, match="directory variable missing or empty"):
        stage.run(runtime(tmp_path), "alignment", "S", "echo bad > out/bam", outputs=[[Path("bam")]])
    assert not (tmp_path / "bam").exists()


def test_retry_workspace_cleanup_and_literal_paths(tmp_path):
    root = tmp_path / "do not $(exit 9) 'interpret'"
    root.mkdir()
    sentinel = root / "keep"
    sentinel.write_text("untouched")
    original = tmp_path / "original file"
    original.write_text("OK")
    symlink = tmp_path / "reads.fq"
    symlink.symlink_to(original)
    stage = StageIO(str(root), tmp_path)
    stage.input(symlink)
    history = tmp_path / "history"
    cmd = f"""
[[ $TMP == "$PWD" && $TEMP == "$PWD" && $BWA_INDEX_TMPDIR == "$PWD" ]]
mkdir "$TMPDIR/bwa_libsais_job"
echo "$PWD" >> {shlex.quote(str(history))}
[[ $(wc -l < {shlex.quote(str(history))}) -eq 2 ]] || exit 2
mv inputs/reads.fq out/bam
"""
    stage.run(runtime(tmp_path, retries=1), "alignment", "S", cmd, outputs=[[Path("bam")]])
    assert len(set(history.read_text().splitlines())) == 2
    assert original.read_text() == (tmp_path / "bam").read_text() == "OK"
    assert symlink.is_symlink()
    assert list(root.iterdir()) == [sentinel]


@pytest.mark.parametrize("failure", ["missing", "exit", "copy"])
def test_failures_do_not_publish_or_leak(tmp_path, failure):
    root = tmp_path / "node"
    root.mkdir()
    target = tmp_path / "data"
    target.write_text("previous")
    if failure == "copy":
        executable(tmp_path, "cp", 'echo interrupted > "$2/data"; exit 9')
    runner = runtime(tmp_path, environment={"PATH": f"{tmp_path}:{os.environ['PATH']}"})
    command = {"missing": "touch out/data", "exit": "echo partial > out/data; exit 7",
               "copy": "echo complete > out/data"}[failure]
    with pytest.raises(RuntimeError):
        StageIO(str(root), tmp_path).run(runner, "alignment", "S", command, outputs=[[target]])
    assert target.read_text() == "previous"
    assert not list(root.iterdir())
    assert not list(tmp_path.glob(".metatrawl-publish.*"))


def test_partial_index_is_not_published(tmp_path):
    root = tmp_path / "node"
    root.mkdir()
    ref = tmp_path / "reference.fna"
    ref.write_text("data")
    executable(tmp_path, "bwa-mem3", 'echo partial > "$4.amb"; mkdir "$BWA_INDEX_TMPDIR/bwa_libsais_partial"')
    runner = runtime(tmp_path, "bowtie_build", node_local_path=str(root),
                     environment={"PATH": f"{tmp_path}:{os.environ['PATH']}"})
    with pytest.raises(RuntimeError, match="incomplete staged outputs"):
        get_alignment_engine("bwa-mem3").prepare_index(runner, ref, sample="S1")
    assert not list(root.iterdir())
    assert not list(tmp_path.glob("reference.fna.*"))


def test_termination_cleans_working_tree(tmp_path):
    node = tmp_path / "node"
    node.mkdir()
    runner = runtime(tmp_path)
    ready = tmp_path / "ready"

    def terminate_job(script, **kwargs):
        with subprocess.Popen(script, shell=True, start_new_session=True,
                              stderr=subprocess.PIPE, text=True) as job:
            try:
                for _ in range(200):
                    if ready.exists():
                        break
                    time.sleep(.02)
                assert ready.exists()
                os.kill(job.pid, signal.SIGTERM)
                assert job.wait(timeout=4) != 0
            finally:
                if job.poll() is None:
                    os.killpg(job.pid, signal.SIGKILL)

    runner.runner = terminate_job
    StageIO(str(node), tmp_path).run(
        runner, "alignment", "S", f"touch {shlex.quote(str(ready))}; sleep 30", outputs=[[Path("bam")]])
    assert not list(node.iterdir())
