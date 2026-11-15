"""ANDROMEDA relabd: per-sample relative abundance of taxa or a functional feature.

For each sample and feature:

    relabd = sum over genes in the feature of (reads / gene length)
             -------------------------------------------------------
             the same sum over all features

Gene-length correction is always applied to relative abundances.
--raw-counts additionally writes summed read counts with no length
correction or normalization.

Outputs (features as rows, samples as columns, tab-separated)
-------------------------------------------------------------
<PREFIX>.<FEATURE>.relabd.tsv
<PREFIX>.<FEATURE>.counts.tsv                   with --raw-counts
taxa only:
<PREFIX>.taxa.detected_genes.tsv                detected genes per species per sample
<PREFIX>.taxa.relabd_unfiltered.tsv             with --write-unfiltered (before redistribution)
<PREFIX>.taxa.redistribution_log.tsv            what was moved, per sample and genus
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .annotations import MULTI_MODES, build_feature_matrix, resolve_feature
from .redistribute import ORPHAN_MODES, REDISTRIBUTE_MODES, redistribute_within_genus
from .utils import AndromedaError, check_output_prefix, log


def add_arguments(p):
    p.add_argument("-i", "--input", required=True, metavar="FILE.h5ad",
                   help="Compiled counts from `ANDROMEDA compile`.")
    p.add_argument("-f", "--feature", required=True, metavar="NAME",
                   help="What to profile: 'taxa' or a functional annotation column, e.g. "
                        "KEGG_ko, COG_category, EC, CAZy, PFAMs, KEGG_Pathway, KEGG_Module, GOs. "
                        "Short aliases work (KEGG, COG, PFAM, GO, pathway, module).")
    p.add_argument("-o", "--output", required=True, metavar="PREFIX",
                   help="Output prefix, e.g. results/study1 -> results/study1.KEGG_ko.relabd.tsv")
    p.add_argument("--raw-counts", action="store_true",
                   help="Also write summed read counts per feature (no length correction, not normalized).")
    p.add_argument("--multi", choices=MULTI_MODES, default="first",
                   help="Genes with several values in the feature column: 'first' counts the gene "
                        "toward its first listed value only; 'split' divides its reads equally among "
                        "its values; 'full' gives its reads to every value (default: first).")
    p.add_argument("--include-unannotated", action="store_true",
                   help="Keep genes without an annotation as an UNANNOTATED (or UNDEF_TAXA) row, so "
                        "abundances are relative to all mapped reads. By default they are excluded and "
                        "abundances are relative to annotated reads only.")

    r = p.add_argument_group("genus-level redistribution (taxa only)")
    r.add_argument("--redistribute", choices=REDISTRIBUTE_MODES, default="even",
                   help="Species with fewer than --min-genes detected genes in a sample give their "
                        "abundance to the well-supported species of the same genus: split 'even'ly, "
                        "'proportional' to the recipients' abundance, or 'none' to switch this off "
                        "(default: even).")
    r.add_argument("--min-genes", type=int, default=10,
                   help="Minimum detected genes for a species to count as well supported (default: 10).")
    r.add_argument("--orphan", choices=ORPHAN_MODES, default="keep",
                   help="If no species in a genus is well supported: 'keep' leaves them unchanged; "
                        "'drop' removes them and renormalizes the sample (default: keep).")
    r.add_argument("--write-unfiltered", action="store_true",
                   help="Also write the taxa relative abundance before redistribution.")


def load_h5ad(path):
    import anndata as ad
    log.info("Loading %s", path)
    adata = ad.read_h5ad(path)
    if "length" not in adata.var.columns:
        raise AndromedaError(f"{path} has no gene 'length' column; was it made with `ANDROMEDA compile`?")
    X = sp.csr_matrix(adata.X)
    return adata, X


def length_corrected(X, lengths):
    """Divide each gene's reads by its length."""
    return sp.csr_matrix(X.multiply(1.0 / np.asarray(lengths, dtype=np.float64)[None, :]))


def _normalize_rows(A):
    tot = A.sum(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(tot > 0, A / tot, 0.0)
    return out


def _write(df, path, what):
    df.to_csv(path, sep="\t", float_format="%.10g")
    log.info("Wrote %s: %s", what, path)


def run(args):
    if args.min_genes < 0:
        raise AndromedaError("--min-genes must be >= 0")
    adata, X = load_h5ad(args.input)
    column = resolve_feature(args.feature, adata.var.columns)
    is_taxa = column == "taxa"
    prefix = str(check_output_prefix(args.output))
    samples = adata.obs_names.to_numpy()

    if not is_taxa and (args.redistribute != "even" or args.write_unfiltered or args.orphan != "keep"):
        log.warning("Redistribution options only apply to taxa and are ignored for %s.", column)

    log.info("Profiling %s (multi=%s, unannotated %s)", column, args.multi,
             "included" if args.include_unannotated else "excluded")
    M, features = build_feature_matrix(adata.var[column].astype(str).to_numpy(), column,
                                       multi=args.multi, include_unannotated=args.include_unannotated)
    log.info("%d %s features", len(features), column)

    lc = (length_corrected(X, adata.var["length"].to_numpy()) @ M).toarray()
    relabd = pd.DataFrame(_normalize_rows(lc).T, index=features, columns=samples)

    empty = lc.sum(axis=1) == 0
    if empty.any():
        log.warning("%d samples have no reads in annotated genes; their abundances are all 0: %s",
                    int(empty.sum()), ", ".join(samples[empty][:10]))

    if args.raw_counts:
        raw = pd.DataFrame((X @ M).toarray().T, index=features, columns=samples)
        raw = raw.loc[raw.sum(axis=1) > 0].sort_index()
        _write(raw, f"{prefix}.{column}.counts.tsv", "raw read counts")

    if is_taxa:
        detected = pd.DataFrame(((X > 0).astype(np.float64) @ M).toarray().T,
                                index=features, columns=samples).round().astype(np.int64)
        detected = detected.loc[detected.sum(axis=1) > 0].sort_index()
        _write(detected, f"{prefix}.taxa.detected_genes.tsv", "detected genes per species")

        if args.redistribute != "none":
            if args.write_unfiltered:
                unf = relabd.loc[relabd.sum(axis=1) > 0].sort_index()
                _write(unf, f"{prefix}.taxa.relabd_unfiltered.tsv", "relative abundance before redistribution")
            log.info("Redistributing species with < %d detected genes within their genus (%s, orphan=%s)",
                     args.min_genes, args.redistribute, args.orphan)
            new_cols, logs = {}, []
            for s in samples:
                new, lg = redistribute_within_genus(relabd[s], detected[s] if s in detected else pd.Series(dtype=float),
                                                    args.min_genes, mode=args.redistribute, orphan=args.orphan)
                new_cols[s] = new
                if not lg.empty:
                    lg.insert(0, "sample", s)
                    logs.append(lg)
            relabd = pd.DataFrame(new_cols).reindex(columns=samples).fillna(0.0)
            rlog = pd.concat(logs, ignore_index=True) if logs else \
                pd.DataFrame(columns=["sample", "genus", "removed", "recipients", "relabd_moved", "action"])
            rlog.to_csv(f"{prefix}.taxa.redistribution_log.tsv", sep="\t", index=False, float_format="%.10g")
            n_moved = int((rlog["action"] == "redistributed").sum()) if len(rlog) else 0
            log.info("Redistribution: %d genus events across %d samples", n_moved, len(samples))
        elif args.write_unfiltered:
            log.warning("--write-unfiltered has no effect with --redistribute none.")

    relabd = relabd.loc[relabd.sum(axis=1) > 0].sort_index()
    _write(relabd, f"{prefix}.{column}.relabd.tsv", "relative abundance")
    return 0
