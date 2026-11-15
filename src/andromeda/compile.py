"""ANDROMEDA compile: combine per-sample gene counts into one annotated .h5ad.

Output AnnData
--------------
X     samples x genes, raw read counts (integer, sparse CSR)
obs   one row per sample: total_reads, genes_detected
var   one row per detected gene: length, taxa, and every column of the
      functional annotation table (raw strings; parsed later by `relabd` and
      `function_by_taxa`). Genes without a taxonomic assignment have
      taxa = UNDEF_TAXA; genes without functional annotation have '-'.
uns   'andromeda': package version, database version, build date, the fraction
      of annotated genes with more than one value per annotation column.
"""

import datetime
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import __version__
from .annotations import UNDEF_TAXA, feature_columns, multi_value_fraction
from .db import load_database
from .utils import AndromedaError, log

CHUNK = 1_000_000


def add_arguments(p):
    p.add_argument("-i", "--input", nargs="+", required=True, metavar="PATH",
                   help="Folder(s) containing <SAMPLE>.out files from `ANDROMEDA map`, "
                        "and/or individual .out files.")
    p.add_argument("-o", "--output", required=True, metavar="FILE.h5ad", help="Output .h5ad file.")
    p.add_argument("--db", metavar="DIR",
                   help="ANDROMEDA database folder with the annotation tables.")
    p.add_argument("--lengths", metavar="TSV", help="Gene length table (overrides --db).")
    p.add_argument("--taxa", metavar="TSV", help="Gene taxonomy table (overrides --db).")
    p.add_argument("--functions", metavar="TSV", help="Gene functional annotation table (overrides --db).")
    p.add_argument("--drop-unannotated-taxa", action="store_true",
                   help=f"Leave out genes with no taxonomic assignment ({UNDEF_TAXA}). By default "
                        "they are kept, since they may still carry functional annotations.")
    p.add_argument("--no-compression", action="store_true",
                   help="Write the .h5ad uncompressed (faster, larger file).")
    p.add_argument("-f", "--force", action="store_true", help="Overwrite an existing output file.")


def collect_out_files(inputs):
    files = []
    for item in inputs:
        p = Path(item)
        if p.is_dir():
            files.extend(sorted(p.glob("*.out")))
        elif p.is_file():
            files.append(p)
        else:
            raise AndromedaError(f"Input not found: {p}")
    if not files:
        raise AndromedaError("No .out files found in the input.")
    samples = [f.name[:-4] if f.name.endswith(".out") else f.name for f in files]
    dupes = sorted({s for s in samples if samples.count(s) > 1})
    if dupes:
        raise AndromedaError(f"Duplicate sample names across inputs: {', '.join(dupes)}")
    order = np.argsort(samples, kind="stable")
    return [files[i] for i in order], [samples[i] for i in order]


def read_counts(files):
    """Return (samples x genes CSR count matrix, sorted gene IDs)."""
    gene_arrays, count_arrays = [], []
    for i, f in enumerate(files):
        df = pd.read_csv(f, sep="\t", dtype={"Gene": str})
        if list(df.columns[:2]) != ["Gene", "Count"]:
            raise AndromedaError(f"{f} does not look like an ANDROMEDA map output (expected columns Gene, Count).")
        if df["Gene"].duplicated().any():
            raise AndromedaError(f"{f} lists the same gene more than once.")
        gene_arrays.append(df["Gene"].to_numpy(dtype=object))
        count_arrays.append(df["Count"].to_numpy(dtype=np.int64))
        if (i + 1) % 50 == 0 or i + 1 == len(files):
            log.info("Read %d/%d count files", i + 1, len(files))

    all_genes = np.concatenate(gene_arrays) if gene_arrays else np.array([], dtype=object)
    genes, gene_idx = np.unique(all_genes, return_inverse=True)
    rows = np.repeat(np.arange(len(files)), [len(a) for a in gene_arrays])
    data = np.concatenate(count_arrays)
    dtype = np.int32 if data.size == 0 or data.max() < np.iinfo(np.int32).max else np.int64
    X = sp.csr_matrix((data.astype(dtype), (rows, gene_idx.ravel())), shape=(len(files), len(genes)))
    return X, genes


def _read_filtered(path, genes, label):
    """Read an annotation table (first column = gene ID), keeping only `genes`."""
    keep = set(genes)
    parts = []
    for chunk in pd.read_csv(path, sep="\t", dtype=str, chunksize=CHUNK, keep_default_na=False):
        gcol = chunk.columns[0]
        parts.append(chunk[chunk[gcol].isin(keep)])
    df = pd.concat(parts, ignore_index=True)
    gcol = df.columns[0]
    if df[gcol].duplicated().any():
        n = int(df[gcol].duplicated().sum())
        log.warning("%s table: %d genes appear more than once; keeping the first row.", label, n)
        df = df.drop_duplicates(subset=gcol, keep="first")
    return df.set_index(gcol)


def _pick_column(df, wanted, label, path):
    lower = {c.lower(): c for c in df.columns}
    if wanted in lower:
        return lower[wanted]
    if len(df.columns) == 1:
        return df.columns[0]
    raise AndromedaError(f"Could not find a '{wanted}' column in the {label} table {path}.")


def load_annotations(genes, lengths_path, taxa_path, functions_path):
    var = pd.DataFrame(index=pd.Index(genes, name="gene"))

    log.info("Loading gene lengths: %s", lengths_path)
    lt = _read_filtered(lengths_path, genes, "Gene length")
    lcol = _pick_column(lt, "length", "gene length", lengths_path)
    var["length"] = pd.to_numeric(lt[lcol].reindex(var.index), errors="coerce")
    bad = var["length"].isna() | (var["length"] <= 0)
    if bad.any():
        ex = ", ".join(var.index[bad][:5])
        raise AndromedaError(
            f"{int(bad.sum())} detected genes have no valid length in {lengths_path} (e.g. {ex}). "
            "Check that the counts and the database come from the same ANDROMEDA release."
        )
    var["length"] = var["length"].astype(np.int64)

    log.info("Loading gene taxonomy: %s", taxa_path)
    tt = _read_filtered(taxa_path, genes, "Gene taxonomy")
    tcol = _pick_column(tt, "taxa", "gene taxonomy", taxa_path)
    taxa = tt[tcol].reindex(var.index)
    taxa = taxa.where(taxa.notna() & (taxa.str.strip() != ""), UNDEF_TAXA)
    var["taxa"] = taxa.astype(str)

    if functions_path:
        log.info("Loading functional annotations: %s", functions_path)
        ft = _read_filtered(functions_path, genes, "Functional annotation")
        ft = ft.reindex(var.index).fillna("-")
        clash = [c for c in ft.columns if c.lower() in ("length", "taxa")]
        if clash:
            ft = ft.drop(columns=clash)
            log.warning("Ignoring columns %s in the functional table (reserved names).", clash)
        n_annot = int((ft.ne("-")).any(axis=1).sum())
        log.info("  %d/%d detected genes have at least one functional annotation", n_annot, len(var))
        var = var.join(ft)
    else:
        log.warning("No functional annotation table given; only taxa will be available.")
    return var


def run(args):
    import anndata as ad

    out = Path(args.output)
    if out.exists() and not args.force:
        raise AndromedaError(f"{out} already exists. Use --force to overwrite.")

    db = load_database(args.db) if args.db else None
    lengths = Path(args.lengths) if args.lengths else (db.gene_lengths if db else None)
    taxa = Path(args.taxa) if args.taxa else (db.gene_taxa if db else None)
    functions = Path(args.functions) if args.functions else (db.gene_functions if db else None)
    if lengths is None or taxa is None:
        raise AndromedaError("Gene length and taxonomy tables are required: pass --db, or --lengths and --taxa.")

    files, samples = collect_out_files(args.input)
    log.info("Compiling %d samples", len(samples))
    X, genes = read_counts(files)
    log.info("%d genes detected across %d samples", len(genes), len(samples))

    var = load_annotations(genes, lengths, taxa, functions)

    if args.drop_unannotated_taxa:
        keep = (var["taxa"] != UNDEF_TAXA).to_numpy()
        log.info("Dropping %d genes without taxonomic assignment", int((~keep).sum()))
        X = X[:, keep]
        var = var.loc[keep]
    else:
        log.info("%d genes have no taxonomic assignment (%s)", int((var["taxa"] == UNDEF_TAXA).sum()), UNDEF_TAXA)

    obs = pd.DataFrame(index=pd.Index(samples, name="sample"))
    obs["total_reads"] = np.asarray(X.sum(axis=1)).ravel().astype(np.int64)
    obs["genes_detected"] = np.diff(X.indptr).astype(np.int64)

    multi = {}
    for col in feature_columns(var.columns):
        if col == "taxa":
            continue
        frac, n = multi_value_fraction(var[col].to_numpy(), col)
        multi[col] = frac
        log.info("  %-14s %9d genes annotated, %5.1f%% with more than one value", col, n, 100 * frac)

    for col in var.columns:
        if var[col].dtype == object:
            var[col] = var[col].astype("category")
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.uns["andromeda"] = {
        "package_version": __version__,
        "database_version": db.version if db else "unknown",
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "command": " ".join(sys.argv),
        "dropped_unannotated_taxa": bool(args.drop_unannotated_taxa),
        "multi_value_fraction": multi,
    }

    out.parent.mkdir(parents=True, exist_ok=True)
    log.info("Writing %s", out)
    adata.write_h5ad(out, compression=None if args.no_compression else "gzip")
    log.info("Done: %d samples x %d genes", adata.n_obs, adata.n_vars)
    return 0
