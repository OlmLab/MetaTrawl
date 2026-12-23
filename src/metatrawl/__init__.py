"""MetaTrawl: registry tooling for SRA-scale ZipStrain profiling projects."""

from importlib.metadata import PackageNotFoundError, version

from metatrawl.api import MetaTrawlDatabase, Query, open_database


try:
    __version__ = version("metatrawl")
except PackageNotFoundError:
    __version__ = "2.2.0.dev0"


__all__ = ["MetaTrawlDatabase", "Query", "open_database"]
