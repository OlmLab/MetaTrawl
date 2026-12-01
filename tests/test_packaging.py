"""Release packaging keeps the native profiler installed but aligners opt-in."""

import ast
from pathlib import Path
import re
import runpy
import shlex
import tomllib

from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet
import pytest


ROOT = Path(__file__).resolve().parents[1]


def test_rust_profiler_is_a_regular_dependency():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    dependencies = {Requirement(value).name: Requirement(value) for value in project["dependencies"]}
    assert "2.0.0" in dependencies["zipstrain"].specifier
    assert "1.3.0" not in dependencies["zipstrain"].specifier
    assert "0.2.0" in dependencies["zipstrain-rust-profiler"].specifier
    assert "1.36.1" in dependencies["polars"].specifier
    assert "2.0.0" in dependencies["polars"].specifier
    assert "3.0.0" not in dependencies["zipstrain"].specifier
    assert "0.3.0" not in dependencies["zipstrain-rust-profiler"].specifier
    assert "bwa-mem3" not in dependencies
    assert "rust" not in project["optional-dependencies"]


def test_container_includes_both_alignment_and_profiling_alternatives():
    dockerfile = (ROOT / "Dockerfile").read_text()
    assert '"bwa-mem3=${BWAMEM3_VERSION}"' in dockerfile
    assert "ARG BWAMEM3_VERSION=0.14.0" in dockerfile
    assert "bwa-mem3 version" in dockerfile
    assert 'load_backend("rust_profiler")' in dockerfile
    assert 'ARG ZIPSTRAIN_PACKAGE="zipstrain>=2.0.0,<3"' in dockerfile
    assert '"${ZIPSTRAIN_PACKAGE}"' in dockerfile
    assert '{"anchor", "block"} <= set(mp.MATRIX_COMPARE_KERNELS)' in dockerfile


def _conda_run_requirements(recipe):
    source = recipe.read_text()
    minimum = re.search(r'{% set python_min = "([^"]+)" %}', source)
    if minimum is not None:
        source = source.replace("{{ python_min }}", minimum.group(1))
    run = re.search(r"^  run:\n(.*?)(?=^\S)", source, re.MULTILINE | re.DOTALL)
    assert run is not None
    return {requirement.name: requirement for requirement in (
        Requirement(line.strip()[2:]) for line in run.group(1).splitlines()
        if line.strip().startswith("- ")
    )}


def test_bioconda_recipes_require_the_same_zipstrain_generation_as_pypi():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    required = next(Requirement(item) for item in project["dependencies"] if Requirement(item).name == "zipstrain")
    for name in ("metatrawl", "zipstrain-rust-profiler"):
        recipe = ROOT / "conda-recipe" / name / "meta.yaml"
        actual = _conda_run_requirements(recipe)["zipstrain"]
        assert actual.specifier == required.specifier
        assert "1.3.0" not in actual.specifier
        assert "2.0.0" in actual.specifier
        assert "3.0.0" not in actual.specifier
    native = _conda_run_requirements(ROOT / "conda-recipe/metatrawl/meta.yaml")["zipstrain-rust-profiler"]
    assert "0.1.0" not in native.specifier
    assert "0.2.0" in native.specifier


def test_bioconda_rebuild_and_native_v2_fixture_harness():
    recipe = (ROOT / "conda-recipe/metatrawl/meta.yaml").read_text()
    if '{% set version = "2.1.0" %}' in recipe:
        build = re.search(r"^build:\n(.*?)(?=^\S)", recipe, re.MULTILINE | re.DOTALL).group(1)
        assert int(re.search(r"^  number: (\d+)$", build, re.MULTILINE).group(1)) >= 1
    harness = (ROOT / "conda-recipe/zipstrain-rust-profiler/run_test.py").read_text()
    assert "009375813bf01ba4404e728fc763c159dbf01b2f9f580d8f83fb7e22298930f8" in harness
    assert "pytest.main(" in harness
    assert "test.test_installed_backend_matches_python_fixture(output)" not in harness


def test_bioconda_python_minimum_and_build_variants():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    supported = SpecifierSet(project["requires-python"])
    assert "3.11" not in supported
    assert "3.12" in supported
    meta = (ROOT / "conda-recipe/metatrawl/meta.yaml").read_text()
    assert '{% set python_min = "3.12" %}' in meta
    assert "  host:\n    - python {{ python_min }}\n" in meta
    assert "  run:\n    - python >={{ python_min }}\n" in meta
    assert "  requires:\n    - python {{ python_min }}\n" in meta
    native = (ROOT / "conda-recipe/zipstrain-rust-profiler/meta.yaml").read_text()
    assert "  skip: true  # [py<312]\n" in native
    assert "  host:\n    - python\n" in native
    assert "  run:\n    - python >=3.12\n" in native


def test_bioconda_recipes_exclude_incompatible_duckdb_major():
    for name in ("metatrawl", "zipstrain-rust-profiler"):
        recipe = ROOT / "conda-recipe" / name / "meta.yaml"
        supported = _conda_run_requirements(recipe)["duckdb"].specifier
        assert supported == SpecifierSet(">=1.1,<2")
        assert "1.5.6" in supported
        assert "2.0.0" not in supported
        assert "2.0.1" not in supported


def test_native_parity_harness_does_not_run_in_spawned_worker(monkeypatch):
    def unexpected_run(*args, **kwargs):
        pytest.fail("Spawned workers must not rerun the parity test launcher")

    monkeypatch.setattr(pytest, "main", unexpected_run)
    harness = ROOT / "conda-recipe/zipstrain-rust-profiler/run_test.py"
    namespace = runpy.run_path(str(harness), run_name="__mp_main__")
    assert callable(namespace["main"])


def test_bioconda_inline_python_survives_yaml_line_wrapping():
    """Conda can interpret brackets on wrapped YAML lines as build selectors."""
    for name in ("metatrawl", "zipstrain-rust-profiler"):
        recipe = (ROOT / "conda-recipe" / name / "meta.yaml").read_text()
        commands = [line.removeprefix("    - ") for line in recipe.splitlines()
                    if line.startswith("    - python -c ")]
        assert commands
        for command in commands:
            assert "[" not in command and "]" not in command, command
            parts = shlex.split(command)
            assert parts[:2] == ["python", "-c"]
            assert len(parts) == 3
            ast.parse(parts[2])
