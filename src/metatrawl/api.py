"""Public Python API for querying a MetaTrawl project database."""

from __future__ import annotations

from dataclasses import dataclass
from numbers import Integral
from pathlib import Path
from typing import Any

import duckdb
import polars as pl

from metatrawl import db as registry
from metatrawl import provenance
from metatrawl._snps import AlleleMaskSnpQuery, full_profile_sql


class ProfileCountsUnavailableError(RuntimeError):
    """Raised when a query needs counts discarded by allele-mask storage."""


class ProfileReferenceUnavailableError(RuntimeError):
    """Raised when a legacy profile table has no reference-base column."""


class MetaTrawlDatabase:
    """Read data from a MetaTrawl DuckDB database."""

    def __init__(self, db_path: str | Path) -> None:
        self.path = Path(db_path).expanduser().resolve()
        if not self.path.is_file():
            raise FileNotFoundError(f"MetaTrawl database does not exist: {self.path}")

    def genome(self, genome: str) -> GenomeView:
        """Return a genome-centric view across all samples."""
        return GenomeView(self.path, _required_text(genome, "genome"))

    @property
    def scope(self) -> str | None:
        """Return this project's scope without upgrading its schema."""
        with registry.connect_read_only(self.path) as conn:
            return provenance.database_scope(conn)

    def reference_resolutions(self) -> Query:
        """Query requested and effective reference IDs recorded since schema v3."""
        return Query(self.path, "SELECT * FROM reference_resolutions ORDER BY requested")

    def metadata(self) -> dict:
        """Read schema identity and profiling contracts without migrating old data."""
        with duckdb.connect(str(self.path), read_only=True) as conn:
            return provenance.describe(conn)

    def pair(self, sample_1: str, sample_2: str, *, genome: str, min_cov: int | None = None,
             ani_method: str = "popani", allow_unknown_provenance: bool = False):
        """Analyze two stored samples for one genome, without a comparison DB."""
        from metatrawl.pair_api import PairView
        if min_cov is not None and (isinstance(min_cov, bool) or not isinstance(min_cov, Integral) or min_cov < 1):
            raise ValueError("min_cov must be a positive integer")
        return PairView(self.path, _required_text(sample_1, "sample_1"), _required_text(sample_2, "sample_2"),
                        _required_text(genome, "genome"), min_cov, ani_method, allow_unknown_provenance)

    def genes(self, *, genome: str | None = None) -> Query:
        """Query the shared V2 gene catalog, including annotation names and strand."""
        where = "" if genome is None else "WHERE genome = ?"
        return Query(self.path, f"SELECT * FROM gene_catalog {where}",
                     () if genome is None else (_required_text(genome, "genome"),))

    def codon_counts(self, *, sample_id: str | None = None, genome: str | None = None) -> Query:
        """Query retained read-phased codons; absent evidence produces zero rows."""
        if sample_id is None and genome is None:
            raise ValueError("codon_counts requires a sample_id or genome")
        conditions, params = [], []
        if sample_id is not None:
            conditions.append("c.sample_id = ?")
            params.append(_required_text(sample_id, "sample_id"))
        if genome is not None:
            conditions.append("g.genome = ?")
            params.append(_required_text(genome, "genome"))
        return Query(self.path, f"""
            SELECT c.sample_id, c.gene_id, c.codon_index, c.codon, c.count
            FROM codon_counts c JOIN gene_catalog g USING(gene_id)
            WHERE {' AND '.join(conditions)}
        """, tuple(params))

    def sample(self, sample_id: str) -> SampleView:
        """Return a view of all stored data for one sample."""
        return SampleView(self.path, _required_text(sample_id, "sample_id"))

    def snps(
        self,
        *,
        sample_id: str | None = None,
        genome: str | None = None,
        chrom: str | None = None,
        min_cov: int | None = None,
    ) -> Query | AlleleMaskSnpQuery:
        """Query sample-level SNPs relative to the reference for a sample or genome.

        Full profiles default to 5x adjusted coverage. Allele-mask profiles
        use their fixed import threshold and do not provide counts or frequencies.
        """
        return _snp_query(self.path, sample_id=sample_id, genome=genome, chrom=chrom, min_cov=min_cov)

    def genomes(self, pattern: str | None = None) -> Query:
        """Return profiled genomes, optionally filtered by a regular expression.

        Genome statistics contain one compact row per sample and genome. Using
        them as the catalog avoids scanning the position-level profile table.
        """
        condition = ""
        parameters: tuple[Any, ...] = ()
        if pattern is not None:
            condition = "AND regexp_matches(genome, ?)"
            parameters = (_required_text(pattern, "pattern"),)
        return Query(
            self.path,
            f"""
            SELECT DISTINCT genome
            FROM genome_stats
            WHERE genome IS NOT NULL
              {condition}
            ORDER BY genome
            """,
            parameters,
        )

    def samples(self, pattern: str | None = None, *, complete_only: bool = True) -> Query:
        """Return samples, optionally filtered by sample ID regular expression."""
        conditions: list[str] = []
        parameters: tuple[Any, ...] = ()
        if complete_only:
            conditions.append("status = 'complete'")
        if pattern is not None:
            conditions.append("regexp_matches(sample_id, ?)")
            parameters = (_required_text(pattern, "pattern"),)
        where_clause = f"WHERE {' AND '.join(conditions)}" if conditions else ""
        return Query(
            self.path,
            f"""
            SELECT sample_id, run_id, status, created_at, updated_at
            FROM samples
            {where_clause}
            ORDER BY sample_id
            """,
            parameters,
        )


@dataclass(frozen=True)
class Query:
    """A reusable, parameterized query against a MetaTrawl database."""

    db_path: Path
    sql: str
    parameters: tuple[Any, ...] = ()

    def collect(self) -> pl.DataFrame:
        """Execute the query and return an eager Polars DataFrame."""
        with duckdb.connect(str(self.db_path), read_only=True) as conn:
            provenance.check_schema(conn)
            return conn.execute(self.sql, list(self.parameters)).pl()

    def lazy(self) -> pl.LazyFrame:
        """Return the query result for additional lazy Polars operations.

        The DuckDB query is materialized when this method is called. Use
        :meth:`sink_parquet` for a streaming export that avoids Python memory.
        """
        return self.collect().lazy()

    def sink_parquet(
        self,
        output_file: str | Path,
        *,
        compression: str = "zstd",
        overwrite: bool = False,
    ) -> Path:
        """Stream the query result directly from DuckDB to Parquet."""
        path = Path(output_file).expanduser().resolve()
        if path.exists() and not overwrite:
            raise FileExistsError(f"Parquet output already exists: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)

        copy_sql = (
            f"COPY ({self.sql}) TO {_sql_string(str(path))} "
            f"(FORMAT PARQUET, COMPRESSION {_sql_string(compression)})"
        )
        with duckdb.connect(str(self.db_path), read_only=True) as conn:
            provenance.check_schema(conn)
            conn.execute(copy_sql, list(self.parameters))
        return path


@dataclass(frozen=True)
class GenomeView:
    """Queries for one genome across every sample."""

    db_path: Path
    genome: str

    def codon_counts(self, sample_id: str | None = None) -> Query:
        """Query observed codons for this genome across samples or for one sample."""
        return MetaTrawlDatabase(self.db_path).codon_counts(sample_id=sample_id, genome=self.genome)

    def snps(
        self,
        sample_id: str | None = None,
        *,
        chrom: str | None = None,
        min_cov: int | None = None,
    ) -> Query | AlleleMaskSnpQuery:
        """Query reference SNPs for this genome, optionally in one sample."""
        return _snp_query(self.db_path, sample_id=sample_id, genome=self.genome, chrom=chrom, min_cov=min_cov)

    def genome_stats(self) -> Query:
        """Return genome statistics across samples."""
        return Query(
            self.db_path,
            """
            SELECT *
            FROM genome_stats
            WHERE genome = ?
            ORDER BY sample_id
            """,
            (self.genome,),
        )

    def gene_stats(self, gene: str | None = None) -> Query:
        """Return gene statistics across samples."""
        conditions = ["genome = ?"]
        parameters: list[Any] = [self.genome]
        if gene is not None:
            conditions.append("gene = ?")
            parameters.append(_required_text(gene, "gene"))
        return Query(
            self.db_path,
            f"""
            SELECT *
            FROM gene_stats
            WHERE {' AND '.join(conditions)}
            ORDER BY sample_id, gene
            """,
            tuple(parameters),
        )

    def profiles(self) -> Query:
        """Return profile positions across samples."""
        _require_full_profile_storage(self.db_path)
        return Query(
            self.db_path,
            """
            SELECT sample_id, chrom, pos, genome, A, C, G, T, ref_base_bitmask
            FROM profile_positions
            WHERE genome = ?
            """,
            (self.genome,),
        )

    def sylph_abundance(self) -> Query:
        """Return Sylph rows matching this genome or accession."""
        return Query(
            self.db_path,
            """
            SELECT sample_id, genome, accession, abundance
            FROM sylph_abundance
            WHERE genome = ? OR accession = ?
            ORDER BY sample_id
            """,
            (self.genome, self.genome),
        )


@dataclass(frozen=True)
class SampleView:
    """Queries for one sample across its genomes and genes."""

    db_path: Path
    sample_id: str

    def codon_counts(self, genome: str | None = None) -> Query:
        """Query read-phased codons retained for this sample."""
        return MetaTrawlDatabase(self.db_path).codon_counts(sample_id=self.sample_id, genome=genome)

    def snps(
        self,
        genome: str | None = None,
        *,
        chrom: str | None = None,
        min_cov: int | None = None,
    ) -> Query | AlleleMaskSnpQuery:
        """Query reference SNPs for this sample, optionally in one genome."""
        return _snp_query(self.db_path, sample_id=self.sample_id, genome=genome, chrom=chrom, min_cov=min_cov)

    def genome_stats(self, genome: str | None = None) -> Query:
        """Return genome statistics stored for this sample."""
        return self._filtered_query(
            table="genome_stats",
            columns="*",
            genome=genome,
            order_by="genome",
        )

    def gene_stats(self, genome: str | None = None, gene: str | None = None) -> Query:
        """Return gene statistics stored for this sample."""
        return self._filtered_query(
            table="gene_stats",
            columns="*",
            genome=genome,
            gene=gene,
            order_by="genome, gene",
        )

    def profile(self, genome: str | None = None) -> Query:
        """Return profile positions stored for this sample."""
        _require_full_profile_storage(self.db_path)
        return self._filtered_query(
            table="profile_positions",
            columns="sample_id, chrom, pos, genome, A, C, G, T, ref_base_bitmask",
            genome=genome,
        )

    def sylph_abundance(self, genome: str | None = None) -> Query:
        """Return Sylph abundance rows stored for this sample."""
        conditions = ["sample_id = ?"]
        parameters: list[Any] = [self.sample_id]
        if genome is not None:
            value = _required_text(genome, "genome")
            conditions.append("(genome = ? OR accession = ?)")
            parameters.extend([value, value])
        return Query(
            self.db_path,
            f"""
            SELECT sample_id, genome, accession, abundance
            FROM sylph_abundance
            WHERE {' AND '.join(conditions)}
            ORDER BY genome, accession
            """,
            tuple(parameters),
        )

    def _filtered_query(
        self,
        *,
        table: str,
        columns: str,
        genome: str | None = None,
        gene: str | None = None,
        order_by: str | None = None,
    ) -> Query:
        conditions = ["sample_id = ?"]
        parameters: list[Any] = [self.sample_id]
        if genome is not None:
            conditions.append("genome = ?")
            parameters.append(_required_text(genome, "genome"))
        if gene is not None:
            conditions.append("gene = ?")
            parameters.append(_required_text(gene, "gene"))
        order_clause = f"ORDER BY {order_by}" if order_by else ""
        return Query(
            self.db_path,
            f"""
            SELECT {columns}
            FROM {table}
            WHERE {' AND '.join(conditions)}
            {order_clause}
            """,
            tuple(parameters),
        )


def open_database(db_path: str | Path) -> MetaTrawlDatabase:
    """Open a MetaTrawl database for genome- and sample-centric queries."""
    return MetaTrawlDatabase(db_path)


def _require_full_profile_storage(db_path: Path) -> None:
    with duckdb.connect(str(db_path), read_only=True) as conn:
        storage = registry.profile_storage_config(conn)
    if storage.mode == "allele-mask":
        raise ProfileCountsUnavailableError(
            "This database uses allele-mask profile storage and does not retain "
            "A/C/G/T counts. Use snps() for variants without counts. Build "
            "a bitmask matrix for popANI comparisons."
        )


def _snp_query(
    db_path: Path,
    *,
    sample_id: str | None,
    genome: str | None,
    chrom: str | None,
    min_cov: int | None,
) -> Query | AlleleMaskSnpQuery:
    if sample_id is None and genome is None:
        raise ValueError("snps() requires a sample_id or genome to scope the query")
    if min_cov is not None and (
        isinstance(min_cov, bool) or not isinstance(min_cov, Integral) or min_cov < 1
    ):
        raise ValueError("min_cov must be a positive integer")
    scope = {
        key: _required_text(value, key)
        for key, value in (("sample_id", sample_id), ("genome", genome), ("chrom", chrom))
        if value is not None
    }
    with duckdb.connect(str(db_path), read_only=True) as conn:
        provenance.check_schema(conn)
        storage = registry.profile_storage_config(conn)
        if storage.mode == "full":
            columns = conn.execute("DESCRIBE profile_positions").fetchall()
            if not any(column[0] == "ref_base_bitmask" for column in columns):
                raise ProfileReferenceUnavailableError(
                    "This profile table has no reference bases. SNP queries in full "
                    "mode need profiles generated with a reference FASTA."
                )

    parameters = tuple(scope.values())
    if storage.mode == "allele-mask":
        if min_cov is not None and min_cov != storage.min_cov:
            raise ValueError(
                f"This allele-mask database uses fixed min_cov={storage.min_cov}; "
                "read counts were discarded, so the coverage threshold cannot change."
            )
        where = " AND ".join(
            f"{'b' if key == 'sample_id' else 's'}.{key} = ?" for key in scope
        )
        return AlleleMaskSnpQuery(db_path, f"""
            SELECT b.sample_id, s.genome, s.chrom, b.presence, b.deviation,
                   b.covered_positions, b.payload_hash
            FROM allele_mask_profile_blocks b
            JOIN allele_mask_reference_segments s USING (segment_id)
            WHERE {where}
        """, parameters)

    where = " AND ".join(f"{key} = ?" for key in scope)
    return Query(db_path, full_profile_sql(where), (*parameters, 5 if min_cov is None else int(min_cov)))


def _required_text(value: str, name: str) -> str:
    clean = str(value).strip()
    if not clean:
        raise ValueError(f"{name} cannot be empty")
    return clean


def _sql_string(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"
