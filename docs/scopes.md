# Project scopes and schema v3

A project has one scope, chosen at creation. Use separate project files,
scratch directories and outputs if you want both analyses for the same samples.

| `init --scope` | Default gene caller | Mode |
| --- | --- | --- |
| `prokaryotic` (default) | Prodigal | single |
| `viral` | Prodigal-GV | meta |

Scope selects a caller, not a taxonomic filter. **Choose the appropriate Sylph
sketch yourself.** MetaTrawl does not inspect the sketch's taxonomy or switch
callers based on individual hits. Fixed references supplied with genes and an
STB bypass Sylph, reference retrieval and gene calling in either scope.

## Upgrade a native v2 database

Stop writers and back up the database. Check its schema and origin before
upgrading. Use the 2.2 development installation for these commands.

```bash
metatrawl db info --db project.duckdb
metatrawl db migrate --db project.duckdb
metatrawl db info --db project.duckdb
```

The explicit, transactional migration assigns `prokaryotic` to native v2
projects, adds reference resolution metadata, and records the migration.
It does not read or rewrite profile positions, change the UUID, rehash old
contracts, or rebuild matrices or comparisons. Running it again is a no-op.
Use 2.2 for writes afterward. To keep using 2.1, retain the original v2 file.

Unversioned, schema-v1 and `legacy-adopted` files remain read-only.
See [database versions](database-provenance.md). Migration cannot infer the
Sylph file used for historical samples. The first new run with a sketch records
its hash. Do not reuse unfinished scratch or unpublished bundles of unknown
origin as if they were produced with that sketch.

## Viral project

Install the `prodigal-gv` executable on the machine that runs gene calling.
For Slurm this can be a compute node. Use a CSV with a `Run` column as in
the [quickstart](../README.md). For a custom catalog, provide the individual
FASTAs that correspond to the names in the sketch:

```bash
metatrawl init --db viral.duckdb --scope viral
metatrawl samples add-sra-ids --db viral.duckdb --input-file samples.csv
metatrawl sync-profile --db viral.duckdb \
  --sylph-db /data/viral.syldb --reference-dir /data/viral_fastas \
  --cache-dir cache --scratch-dir viral_scratch --output-dir viral_outputs
```

`--reference-dir` selects local retrieval for all hits. Use a flat directory
with one FASTA per ID (`.fa`, `.fasta`, `.fna`, optionally gzipped). For example,
`catalog/v_42.fna.gz` in the sketch can match `v_42.fa` in that directory.
Duplicate IDs are rejected. Replace the cache directory if the same ID now
refers to different content. Keep the references and sketch unchanged while
jobs are running. Without this option MetaTrawl expects NCBI assembly IDs
(`GCA_...` or `GCF_...`), not arbitrary viral identifiers.

For assemblies missing from NCBI Datasets, MetaTrawl consults the assembly
report for the current revision instead of probing successive version numbers.
It never jumps to a different accession root. A replacement is logged and
recorded at import. In `sylph_abundance`, `accession` preserves the original ID
and `genome` identifies the effective reference used for downstream joins.
Use the Python API to inspect the mappings:

```python
from metatrawl import open_database

db = open_database("viral.duckdb")
print(db.scope)
print(db.reference_resolutions().collect())
```

## Reproducibility

MetaTrawl hashes the Sylph file once per profiling invocation with work to do.
Moving an unchanged file is fine. Changing the contents stops the run by
default. An intentional change uses the existing `--allow-incompatible-profiles`
flag. It logs the differences, records the override in database history, and
makes the newly accepted hash the one checked on future runs. It does not
reprofile old samples, change the database scope or make incompatible scratch
safe to reuse.

## Gene calling and matrices

Usually there is no need to configure the caller. To select a compatible
adapter, use `--gene-calling-engine` on `sync-profile` or `profile-sra`, or set:

```toml
[profile]
gene_calling_engine = "prodigal-gv"

[stages.gene_calling]
execution = "local"
workers = 2
threads = 1
```

The previous `[stages.prodigal]` is an alias for scheduling only. The caller
and scientific settings are recorded separately from resource allocations.
For supplied genes omit the caller setting. Prodigal-GV output must declare a
genetic code supported by ZipStrain (1 or 11). Unsupported codes fail rather
than silently being translated with the wrong table.

Genome sequences, BEDs and STBs are shared. Default Prodigal annotations
retain their original paths; other callers have separate annotation directories.
Use the `gene_range_dir` logged by profiling as `matrix sync-build --gene-range-dir`.
To refresh derived files and print the paths again:

```bash
metatrawl cache sync-matrix-files --db viral.duckdb --cache-dir cache
```

Pass the same non-default adapter if you chose one. Matrix and compare formats
are unchanged. Review minimum comparison length when creating views of short
references.

To add a caller, subclass `metatrawl.gene_calling.GeneCallingEngine` and register
a zero-argument factory under the `metatrawl.gene_calling_engines` Python entry
point group. Declare its name, supported scopes, executable requirements,
command arguments and scientific contract. Normalize nucleotide FASTA headers
to the Prodigal coordinate format before the cache publishes the result.
