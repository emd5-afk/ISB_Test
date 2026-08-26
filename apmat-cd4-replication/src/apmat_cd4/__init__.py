"""
apmat_cd4 — replication library for Zhang et al. 2026 APMAT-CD4 study.
"""

from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("apmat-cd4")
except PackageNotFoundError:
    __version__ = "0.0.0+dev"

__all__ = ["__version__"]
