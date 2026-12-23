"""Reference identity and retrieval, independent of sample selection."""
from abc import ABC, abstractmethod
from dataclasses import dataclass
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
from urllib.error import HTTPError
from urllib.request import urlopen

ASSEMBLY = re.compile(r"GC[AF]_\d+(?:\.\d+)?", re.I)
_SUFFIX = re.compile(r"\.(?:fna|fa|fasta)(?:\.gz)?$", re.I)


def reference_id(value: str) -> str:
    """Keep NCBI accessions; otherwise use a safe, exact FASTA stem."""
    name = Path(value.strip()).name
    match = ASSEMBLY.search(name)
    if match:
        return match.group().upper()
    name = _SUFFIX.sub("", name)
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name):
        raise ValueError(f"Invalid reference ID {value!r}; use letters, digits, '.', '_' or '-'.")
    return name


@dataclass(frozen=True)
class Resolution:
    effective: str
    reason: str


class GenomeUnavailableError(RuntimeError):
    """Only confirmed failures may be negative-cached."""

    def __init__(self, message, *, permanent=True):
        super().__init__(message)
        self.permanent = permanent


class ReplacementAvailable(Exception):
    def __init__(self, resolution):
        self.resolution = resolution
        super().__init__(resolution.effective)


class ReferenceResolver(ABC):
    def validate_cached(self, accession: str, cached: Path) -> None:
        """Check mutable sources before trusting a previously cached sequence."""

    @abstractmethod
    def fetch(self, accession: str, output: Path) -> None:
        """Fetch only this exact reference or signal a replacement."""


class LocalReferenceResolver(ReferenceResolver):
    """Never interpret a path from Sylph as a file to open."""

    def __init__(self, directory: Path):
        self.files = {}
        if not directory.is_dir():
            raise FileNotFoundError(f"Reference directory not found: {directory}")
        for path in directory.iterdir():
            if path.is_file() and _SUFFIX.search(path.name):
                key = reference_id(path.name)
                if key in self.files:
                    raise ValueError(f"Ambiguous reference ID {key}: {self.files[key]} and {path}")
                self.files[key] = path

    def _open(self, accession):
        source = self.files.get(accession)
        if source is None:
            raise FileNotFoundError(f"No local reference FASTA for {accession}; check --reference-dir.")
        opener = gzip.open if source.suffix.lower() == ".gz" else open
        return opener(source, "rb")

    def validate_cached(self, accession, cached):
        with self._open(accession) as src, cached.open("rb") as dest:
            if hashlib.file_digest(src, "sha256").digest() != hashlib.file_digest(dest, "sha256").digest():
                raise ValueError(f"Local FASTA differs from cached reference {cached}. Use a fresh cache directory.")

    def fetch(self, accession, output):
        with self._open(accession) as src, output.open("wb") as dest:
            shutil.copyfileobj(src, dest)


def lookup_revision(accession: str) -> Resolution | None:
    """Resolve all superseded versions in one historical assembly report."""
    if not ASSEMBLY.fullmatch(accession):
        raise ValueError(f"Invalid NCBI accession: {accession}")
    url = (f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/"
           "dataset_report?filters.assembly_version=all_assemblies")
    try:
        with urlopen(url, timeout=20) as stream:
            reports = json.load(stream).get("reports", [])
    except HTTPError as exc:
        if exc.code == 404:
            return None
        raise
    for record in reports:
        identifier = record.get("accession", "")
        if identifier != accession and not ("." not in accession and identifier.split(".")[0] == accession):
            continue
        current = record.get("current_accession") or identifier
        status = record.get("assembly_info", {}).get("assembly_status", "unknown")
        if not ASSEMBLY.fullmatch(current) or current.split(".")[0] != accession.split(".")[0]:
            raise ValueError(f"Unexpected NCBI revision chain: {accession} -> {current}")
        return Resolution(current, status)
    return None


class NCBIAssemblyResolver(ReferenceResolver):
    def __init__(self, download):
        self.download = download

    def fetch(self, accession, output):
        if not ASSEMBLY.fullmatch(accession):
            raise ValueError(f"{accession} is not an NCBI assembly. Supply --reference-dir for custom FASTAs.")
        self.download(accession, output, revision_lookup=lookup_revision)
