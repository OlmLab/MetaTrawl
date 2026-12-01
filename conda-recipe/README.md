# Bioconda recipe

MetaTrawl already has a recipe in
[`bioconda/bioconda-recipes`](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/metatrawl).
Update that recipe for each PyPI release rather than adding a second package.

## MetaTrawl 2.1.0

| Field | Value |
| --- | --- |
| Version | `2.1.0` |
| Build number | `1` |
| PyPI sdist | `metatrawl-2.1.0.tar.gz` |
| SHA256 | `33ec73742d9b297c1ebee5d173b07d3075c088c04b3acd4f62599b5bc3858801` |

The runtime requirements must include ZipStrain `>=2.0.0,<3`, its native
Rust profiler `>=0.2.0,<0.3`, Polars `>=1.36.1,<3`, and DuckDB `>=1.1,<2`.
Preserve these bounds
when updating the recipe; changing only the version and archive hash is not
sufficient for this major release.

DuckDB 2 removes `fetch_arrow_table()`, which ZipStrain 2.0.0 still uses.
Both recipes keep the DuckDB 1.x requirement from ZipStrain's Python metadata
until its profiling code supports the newer API.

Python 3.12 is the minimum runtime version. The noarch MetaTrawl package is
built and tested with Python 3.12. The native profiler follows Bioconda's
supported Python build variants and skips versions below 3.12. Its host
requirement must stay unversioned so the solver respects the selected build
variant instead of choosing a newer, unsupported interpreter independently.

ZipStrain 2.0.0 is available in Bioconda. This update includes the native
profiler 0.2.0 recipe alongside MetaTrawl so both can be tested together:

- [ZipStrain 2.0.0 update](https://github.com/bioconda/bioconda-recipes/pull/72008)
- [Combined MetaTrawl and Rust profiler update](https://github.com/bioconda/bioconda-recipes/pull/72016)

MetaTrawl 2.1.0 build 0 was published with stale ZipStrain 1.x requirements.
Build 1 corrects those requirements. Until build 1 and the native profiler
0.2.0 are published, use PyPI or the MetaTrawl 2 containers.

## Verify the source artifact

Use the hash published by PyPI, not the hash of a later rebuilt archive:

```bash
curl -fsSL https://pypi.org/pypi/metatrawl/2.1.0/json |
  python -c 'import json,sys; d=json.load(sys.stdin); print(next(x["digests"]["sha256"] for x in d["urls"] if x["packagetype"] == "sdist"))'
```

## Submit and test

On a branch of your Bioconda fork, copy both `conda-recipe/metatrawl` and
`conda-recipe/zipstrain-rust-profiler` into `recipes/`, run the recipe checks,
and open a pull request against `bioconda/bioconda-recipes:master`.
Use build number `0` for a new upstream version. Increment it only for a
recipe-only rebuild of the same version.

```bash
bioconda-utils lint recipes config.yml --packages zipstrain-rust-profiler metatrawl
bioconda-utils build recipes config.yml --packages zipstrain-rust-profiler metatrawl
```

The recipe installs from the source distribution without pip dependency
resolution and declares all runtime dependencies explicitly. Tests cover the
CLI, schema-v2 initialization, pair API imports, and native backend loading.
The native recipe runs the complete upstream parity suite with pytest,
including its catalog fixtures and high-depth read-count regressions. Fixture
hashes must match the published source archive, and skipped tests are errors.
Bioinformatics tools remain Conda runtime dependencies; bwa-mem3 stays optional.

After the dependencies and MetaTrawl recipe have been published:

```bash
conda create -n metatrawl-2 --strict-channel-priority -c conda-forge -c bioconda 'metatrawl=2.1.0=*_1'
conda activate metatrawl-2
metatrawl check
```
