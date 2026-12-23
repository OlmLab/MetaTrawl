"""Gene callers provide argv and normalized nucleotide FASTA, not scheduling."""
from abc import ABC, abstractmethod
from functools import lru_cache
from importlib.metadata import entry_points
from pathlib import Path
import re

DEFAULT_CALLERS = {"prokaryotic": "prodigal", "viral": "prodigal-gv"}


class GeneCallingEngine(ABC):
    name: str
    scopes: frozenset[str]
    version_args: tuple[str, ...] = ()
    require_genetic_code = False

    @abstractmethod
    def command(self, genome: Path, output: Path, threads: int) -> list[str]:
        """Return argv to produce the nucleotide FASTA at output."""

    @abstractmethod
    def required_executables(self) -> tuple[str, ...]:
        """Return programs required in the executing stage."""

    @abstractmethod
    def scientific_contract(self) -> dict:
        """Return effective scientific settings, not paths or thread counts."""

    def normalize_output(self, output: Path) -> None:
        """Adapt tool-specific output in place to ZipStrain coordinate headers."""


class ProdigalEngine(GeneCallingEngine):
    name = "prodigal"
    scopes = frozenset({"prokaryotic"})
    mode = "single"
    version_args = ("-v",)

    def command(self, genome, output, threads):
        return [self.name, "-i", str(genome), "-d", str(output), "-p", self.mode, "-q"]

    def required_executables(self):
        return (self.name,)

    def scientific_contract(self):
        return {"engine": self.name, "mode": self.mode}


class ProdigalGVEngine(ProdigalEngine):
    name = "prodigal-gv"
    scopes = frozenset({"viral"})
    mode = "meta"
    require_genetic_code = True


@lru_cache(maxsize=32)
def get_gene_calling_engine(scope: str, name: str | None = None) -> GeneCallingEngine:
    if scope not in DEFAULT_CALLERS:
        raise ValueError(f"Unknown scope: {scope}")
    name = DEFAULT_CALLERS[scope] if name is None else name
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
        raise ValueError(f"Invalid gene calling engine: {name!r}")
    factory = {"prodigal": ProdigalEngine, "prodigal-gv": ProdigalGVEngine}.get(name)
    if factory is None:
        matches = list(entry_points(group="metatrawl.gene_calling_engines", name=name))
        if len(matches) != 1:
            raise ValueError(f"Expected one installed gene calling engine for {name!r}, found {len(matches)}.")
        factory = matches[0].load()
    engine = factory()
    if not isinstance(engine, GeneCallingEngine) or engine.name != name or engine.scientific_contract().get("engine") != name:
        raise ValueError(f"Invalid gene calling adapter: {name}")
    if scope not in engine.scopes:
        raise ValueError(f"Gene calling engine {name!r} does not support scope {scope!r}.")
    return engine


def validate_gene_fasta(path: Path, *, require_code: bool = False) -> None:
    """Never let an alternative translation table fall through to ZipStrain's default."""
    seen = set()
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            fields = [part.strip() for part in line[1:].split("#")]
            if len(fields) < 4 or not fields[0] or "_" not in fields[0]:
                raise ValueError(f"Invalid gene FASTA header in {path}: {line.strip()}")
            gene = fields[0].split()[0]
            start, end, strand = map(int, fields[1:4])
            if gene in seen or start < 1 or end < start or strand not in (-1, 1):
                raise ValueError(f"Duplicate or invalid gene {gene} in {path}")
            seen.add(gene)
            codes = re.findall(r"(?:^|;)\s*(?:genetic_code|transl_table)=([^;]+)", fields[4] if len(fields) > 4 else "")
            if require_code and not codes:
                raise ValueError(f"Missing genetic code for {gene} in {path}")
            if any(code not in {"1", "11"} for code in codes) or len(set(codes)) > 1:
                raise ValueError(f"Unsupported genetic code {codes} for {gene} in {path}; ZipStrain requires 1 or 11.")
    if not seen:
        raise ValueError(f"No genes found in {path}")
