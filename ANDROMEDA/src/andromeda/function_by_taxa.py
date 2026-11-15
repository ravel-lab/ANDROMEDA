"""ANDROMEDA function_by_taxa: how much each taxon contributes to each function.

Output: <PREFIX>.<FEATURE>.by_taxa.contribution.tsv.gz

    function  taxa  <sample1>  <sample2>  ...

One row per (function, taxon) pair seen in any sample; one column per sample.
Each value is the taxon's gene-length-corrected share of that function in that
sample, so within a sample the values of one function sum to 1 over taxa (or
are all 0 if the function was not detected in that sample).

With --raw-counts, <PREFIX>.<FEATURE>.by_taxa.counts.tsv.gz has the same layout
with read counts instead (no length correction; fractional with --multi split
or redistribution). Summing it over taxa reproduces `relabd --raw-counts`.

Genes without a taxonomic assignment are reported as UNDEF_TAXA, so a function
carried mostly by unassigned genes is not attributed entirely to named species.

With --redistribute, species with fewer than --min-genes detected genes in a
sample (counted over all their genes, as in `relabd -f taxa`) pass their reads
for each feature to well-supported species of the same genus that also carry
that feature in the sample. If none does, --orphan decides: 'keep' leaves the
reads with the original species, 'drop' removes them.
"""

import gzip

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .annotations import MULTI_MODES, UNDEF_TAXA, build_feature_matrix, get_genus, resolve_feature
from .redistribute import ORPHAN_MODES, REDISTRIBUTE_MODES
from .relabd import load_h5ad
from .utils import AndromedaError, check_output_prefix, log


def add_arguments(p):
    p.add_argument("-i", "--input", required=True, metavar="FILE.h5ad",
                   help="Compiled counts from `ANDROMEDA compile`.")
    p.add_argument("-f", "--feature", required=True, metavar="NAME",
                   help="Functional annotation column, e.g. KEGG_ko, COG_category, EC, CAZy, PFAMs, "
                        "KEGG_Pathway, KEGG_Module, GOs (aliases KEGG, COG, PFAM, GO also work).")
    p.add_argument("-o", "--output", required=True, metavar="PREFIX",
                   help="Output prefix -> <PREFIX>.<FEATURE>.by_taxa.contribution.tsv.gz")
    p.add_argument("--raw-counts", action="store_true",
                   help="Also write read counts (no length correction) in the same layout: "
                        "<PREFIX>.<FEATURE>.by_taxa.counts.tsv.gz")
    p.add_argument("--multi", choices=MULTI_MODES, default="first",
                   help="Genes with several values in the feature column: 'first', 'split' or 'full' "
                        "(see `ANDROMEDA relabd -h`; default: first).")
    p.add_argument("--include-unannotated", action="store_true",
                   help="Also report reads from genes with no functional annotation as feature UNANNOTATED.")

    r = p.add_argument_group("genus-level redistribution")
    r.add_argument("--redistribute", choices=REDISTRIBUTE_MODES, default="none",
                   help="Move reads of species with fewer than --min-genes detected genes to well-supported "
                        "species of the same genus that carry the same feature: 'even', 'proportional' "
                        "(to the recipients' length-corrected abundance of that feature), or 'none' "
                        "(default: none).")
    r.add_argument("--min-genes", type=int, default=10,
                   help="Minimum detected genes for a species to count as well supported (default: 10).")
    r.add_argument("--orphan", choices=ORPHAN_MODES, default="keep",
                   help="If no well-supported relative carries the feature: 'keep' leaves the reads with the "
                        "original species; 'drop' removes them (default: keep).")


def redistribute_sample(df, low_taxa, genus_of, mode, orphan):
    """Redistribute one sample's (taxa, feature) table.

    df columns: taxa (int code), feature (int code), reads, lc
    low_taxa : boolean array over taxa codes (True = undersupported, never UNDEF_TAXA)
    genus_of : array of genus codes over taxa codes
    Returns (new df, summary dict)."""
    df = df.copy()
    df["genus"] = genus_of[df["taxa"].to_numpy()]
    is_low = low_taxa[df["taxa"].to_numpy()]
    donors = df[is_low]
    rest = df[~is_low]
    summary = {"entries_redistributed": 0, "entries_orphaned": 0, "reads_moved": 0.0, "reads_dropped": 0.0}
    if donors.empty:
        return rest.drop(columns="genus"), summary

    recipients = rest[rest["genus"] >= 0][["taxa", "feature", "genus", "lc"]]
    pairs = donors.reset_index(drop=True).reset_index().rename(columns={"index": "donor"}).merge(
        recipients, on=["feature", "genus"], suffixes=("", "_r"))

    if not pairs.empty:
        if mode == "proportional":
            tot = pairs.groupby("donor")["lc_r"].transform("sum")
            n = pairs.groupby("donor")["lc_r"].transform("size")
            w = np.where(tot > 0, pairs["lc_r"] / tot, 1.0 / n)
        else:
            w = 1.0 / pairs.groupby("donor")["lc_r"].transform("size")
        transfers = pd.DataFrame({
            "taxa": pairs["taxa_r"].to_numpy(),
            "feature": pairs["feature"].to_numpy(),
            "reads": pairs["reads"].to_numpy() * w,
            "lc": pairs["lc"].to_numpy() * w,
        })
    else:
        transfers = pd.DataFrame(columns=["taxa", "feature", "reads", "lc"])

    matched = np.zeros(len(donors), dtype=bool)
    if not pairs.empty:
        matched[pairs["donor"].unique()] = True
    dn = donors.reset_index(drop=True)
    summary["entries_redistributed"] = int(matched.sum())
    summary["entries_orphaned"] = int((~matched).sum())
    summary["reads_moved"] = float(dn.loc[matched, "reads"].sum())
    orphans = dn.loc[~matched]
    if orphan == "drop":
        summary["reads_dropped"] = float(orphans["reads"].sum())
        orphans = orphans.iloc[0:0]

    out = pd.concat([rest.drop(columns="genus"), orphans.drop(columns="genus"), transfers], ignore_index=True)
    out = out.groupby(["taxa", "feature"], as_index=False)[["reads", "lc"]].sum()
    return out, summary


def run(args):
    if args.min_genes < 0:
        raise AndromedaError("--min-genes must be >= 0")
    adata, X = load_h5ad(args.input)
    column = resolve_feature(args.feature, adata.var.columns)
    if column == "taxa":
        raise AndromedaError("Use `ANDROMEDA relabd -f taxa` for taxa; function_by_taxa needs a functional feature.")
    prefix = str(check_output_prefix(args.output))

    M, features = build_feature_matrix(adata.var[column].astype(str).to_numpy(), column,
                                       multi=args.multi, include_unannotated=args.include_unannotated)
    M = sp.csr_matrix(M)
    lengths = adata.var["length"].to_numpy(dtype=np.float64)
    taxa_codes, taxa_names = pd.factorize(adata.var["taxa"].astype(str).to_numpy())
    taxa_names = np.asarray(taxa_names, dtype=object)
    n_taxa = len(taxa_names)
    undef = taxa_names == UNDEF_TAXA

    genus_names = np.array([get_genus(t) for t in taxa_names], dtype=object)
    genus_codes, _ = pd.factorize(genus_names)
    genus_codes = np.where(undef, -1, genus_codes)  # UNDEF_TAXA has no genus: never donor or recipient

    samples = adata.obs_names.to_numpy()
    do_redist = args.redistribute != "none"
    log.info("Computing %s by taxa for %d samples (%d features, %d taxa; redistribution: %s)",
             column, len(samples), len(features), n_taxa, args.redistribute)

    # collect non-zero (pair, sample, value) triples; pair = feature * n_taxa + taxa
    pair_parts, sample_parts, contrib_parts, reads_parts = [], [], [], []
    summaries = []
    for s, sample in enumerate(samples):
        row = X[s]
        g = row.indices
        c = row.data.astype(np.float64)
        if g.size:
            sub = M[g]
            t = taxa_codes[g]
            T = sp.csr_matrix((np.ones(g.size), (t, np.arange(g.size))), shape=(n_taxa, g.size))
            R = (T @ sp.diags(c) @ sub).tocoo()
            Q = (T @ sp.diags(c / lengths[g]) @ sub).tocsr()
            df = pd.DataFrame({"taxa": R.row, "feature": R.col, "reads": R.data,
                               "lc": np.asarray(Q[R.row, R.col]).ravel()})
            df = df[df["reads"] > 0]
        else:
            df = pd.DataFrame(columns=["taxa", "feature", "reads", "lc"])

        if do_redist:
            detected = np.bincount(taxa_codes[g], minlength=n_taxa) if g.size else np.zeros(n_taxa, int)
            low = (detected < args.min_genes) & ~undef
            df, summ = redistribute_sample(df, low, genus_codes, args.redistribute, args.orphan)
            summaries.append({"sample": sample, **summ})

        if not df.empty:
            tot = df.groupby("feature")["lc"].transform("sum").to_numpy()
            pair_parts.append(df["feature"].to_numpy(np.int64) * n_taxa + df["taxa"].to_numpy(np.int64))
            sample_parts.append(np.full(len(df), s, dtype=np.int64))
            contrib_parts.append(np.where(tot > 0, df["lc"].to_numpy() / tot, 0.0))
            reads_parts.append(df["reads"].to_numpy(np.float64))
        if (s + 1) % 50 == 0 or s + 1 == len(samples):
            log.info("  %d/%d samples", s + 1, len(samples))

    if not pair_parts:
        raise AndromedaError(f"No reads in genes annotated with {column}; nothing to write.")
    pairs = np.concatenate(pair_parts)
    cols = np.concatenate(sample_parts)
    uniq, rows = np.unique(pairs, return_inverse=True)
    rows = rows.ravel()
    feat_of, taxa_of = features[uniq // n_taxa], taxa_names[uniq % n_taxa]
    order = np.lexsort((taxa_of.astype(str), feat_of.astype(str)))  # sort by function, then taxa

    def write_table(values, path, what):
        mat = sp.csr_matrix((values, (rows, cols)), shape=(len(uniq), len(samples)))[order]
        f_sorted, t_sorted = feat_of[order], taxa_of[order]
        with gzip.open(path, "wt") as fh:
            fh.write("\t".join(["function", "taxa", *map(str, samples)]) + "\n")
            step = 50_000
            for i in range(0, mat.shape[0], step):
                block = pd.DataFrame(mat[i:i + step].toarray(), columns=samples)
                block.insert(0, "taxa", t_sorted[i:i + step])
                block.insert(0, "function", f_sorted[i:i + step])
                block.to_csv(fh, sep="\t", header=False, index=False, float_format="%.10g")
        log.info("Wrote %s (%d function-taxa rows x %d samples): %s", what, len(uniq), len(samples), path)

    write_table(np.concatenate(contrib_parts), f"{prefix}.{column}.by_taxa.contribution.tsv.gz",
                "length-corrected contributions")
    if args.raw_counts:
        write_table(np.concatenate(reads_parts), f"{prefix}.{column}.by_taxa.counts.tsv.gz", "read counts")

    if do_redist:
        sp_path = f"{prefix}.{column}.by_taxa.redistribution_summary.tsv"
        pd.DataFrame(summaries).to_csv(sp_path, sep="\t", index=False, float_format="%.10g")
        log.info("Wrote redistribution summary: %s", sp_path)
    return 0
