"""Locating the files of an ANDROMEDA database release.

A database folder holds the bowtie2 index, the gene length table, the gene
taxonomy table and the gene functional annotation table. Files are found
through an optional manifest (``andromeda_db.json``) or, failing that, by name:

    andromeda_db.json            (optional) {"version": ..., "index": ...,
                                  "gene_lengths": ..., "gene_taxa": ...,
                                  "gene_functions": ...}
    <PREFIX>.1.bt2 / .1.bt2l     bowtie2 index
    *GENE_LENGTHS*.tsv           gene, length
    *GENE_TAXA*.tsv              gene, taxa
    *FUNCTION*.tsv / *emapper*   gene + eggNOG-mapper columns

Paths in the manifest are relative to the database folder.
"""

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .utils import AndromedaError, log

MANIFEST_NAME = "andromeda_db.json"
INDEX_SUFFIXES = (".1.bt2", ".1.bt2l")


@dataclass
class Database:
    root: Path
    version: str
    index: Optional[str]
    gene_lengths: Optional[Path]
    gene_taxa: Optional[Path]
    gene_functions: Optional[Path]


def index_exists(prefix: str) -> bool:
    return any(Path(prefix + s).exists() for s in INDEX_SUFFIXES)


def find_index_prefix(folder: Path) -> Optional[str]:
    prefixes = set()
    for suf in INDEX_SUFFIXES:
        for f in folder.glob(f"*{suf}"):
            if f.name.endswith(".rev" + suf):
                continue
            prefixes.add(str(f)[: -len(suf)])
    if len(prefixes) > 1:
        raise AndromedaError(
            f"Found several bowtie2 indexes in {folder}: {sorted(prefixes)}. "
            f"Add an '{MANIFEST_NAME}' manifest or pass the index explicitly."
        )
    return prefixes.pop() if prefixes else None


def _find_one(folder: Path, patterns, label: str) -> Optional[Path]:
    hits = []
    for pat in patterns:
        hits.extend(p for p in folder.iterdir() if p.is_file() and _match(p.name, pat))
    hits = sorted(set(hits))
    if len(hits) > 1:
        raise AndromedaError(
            f"Found several candidate {label} files in {folder}: "
            f"{[h.name for h in hits]}. Add an '{MANIFEST_NAME}' manifest or pass the file explicitly."
        )
    return hits[0] if hits else None


def _match(name: str, pattern: str) -> bool:
    n = name.lower()
    return pattern.lower() in n and n.endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz"))


def load_database(path) -> Database:
    root = Path(path).expanduser().resolve()
    if not root.is_dir():
        raise AndromedaError(f"Database folder not found: {root}")

    manifest = root / MANIFEST_NAME
    if manifest.exists():
        with open(manifest) as fh:
            m = json.load(fh)

        def rel(key):
            v = m.get(key)
            return (root / v) if v else None

        idx = rel("index")
        db = Database(
            root=root,
            version=str(m.get("version", "unknown")),
            index=str(idx) if idx else None,
            gene_lengths=rel("gene_lengths"),
            gene_taxa=rel("gene_taxa"),
            gene_functions=rel("gene_functions"),
        )
    else:
        db = Database(
            root=root,
            version=root.name,
            index=find_index_prefix(root),
            gene_lengths=_find_one(root, ["GENE_LENGTH"], "gene length"),
            gene_taxa=_find_one(root, ["GENE_TAXA"], "gene taxonomy"),
            gene_functions=_find_one(root, ["FUNCTION", "emapper", "eggnog"], "functional annotation"),
        )

    for label, p in [("gene lengths", db.gene_lengths), ("gene taxa", db.gene_taxa),
                     ("gene functions", db.gene_functions)]:
        if p is not None and not p.exists():
            raise AndromedaError(f"The {label} file listed for the database does not exist: {p}")
    log.debug("Database: %s", db)
    return db


def resolve_index(index_arg: Optional[str], db_arg: Optional[str]) -> str:
    """Return a bowtie2 index prefix from -x or --db."""
    if index_arg:
        if not index_exists(index_arg):
            raise AndromedaError(
                f"No bowtie2 index found with prefix '{index_arg}' "
                f"(expected {index_arg}.1.bt2 or {index_arg}.1.bt2l)."
            )
        return index_arg
    if db_arg:
        db = load_database(db_arg)
        if not db.index or not index_exists(db.index):
            raise AndromedaError(f"No bowtie2 index found in database folder {db.root}.")
        return db.index
    raise AndromedaError("Provide the bowtie2 index with -x/--index or a database folder with --db.")
