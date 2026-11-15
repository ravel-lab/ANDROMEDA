"""Shared helpers."""

import logging
import shutil
from pathlib import Path

log = logging.getLogger("andromeda")


class AndromedaError(Exception):
    """An error with a message meant for the user (no traceback is shown)."""


def setup_logging(verbose: bool = False, quiet: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.WARNING if quiet else logging.INFO
    logging.basicConfig(
        level=level,
        format="[%(asctime)s] %(levelname)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def require_executable(name: str, explicit: str = None) -> str:
    """Return the path to an executable, from an explicit path or from PATH."""
    if explicit:
        p = Path(explicit)
        if p.is_file():
            return str(p)
        found = shutil.which(explicit)
        if found:
            return found
        raise AndromedaError(f"{name} not found at '{explicit}'.")
    found = shutil.which(name)
    if not found:
        raise AndromedaError(
            f"'{name}' was not found on your PATH. Install it (e.g. "
            f"`conda install -c bioconda {name}`) or pass its location explicitly."
        )
    return found


FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq.bz2", ".fq.bz2", ".fastq", ".fq")


def sample_name_from_fastq(path) -> str:
    name = Path(path).name
    for suf in FASTQ_SUFFIXES:
        if name.endswith(suf):
            return name[: -len(suf)]
    return Path(name).stem


def check_output_prefix(prefix: str) -> Path:
    p = Path(prefix)
    if p.parent and not p.parent.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
    return p
