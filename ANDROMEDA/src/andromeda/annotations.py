"""Parsing annotation columns and mapping genes to features.

Annotation columns are stored in the h5ad as the raw strings from the
annotation table and parsed here when a profile is computed.

Parsing rules
-------------
- '-', empty or missing             -> no annotation
- COG_category                      -> one category per letter ('KL' -> K, L)
- KEGG_ko                           -> 'ko:' prefix removed
- KEGG_Pathway                      -> 'koNNNNN' and 'mapNNNNN' are the same pathway;
                                       both become 'mapNNNNN' and are deduplicated
- every other column                -> split on ','
Duplicate values within a gene are removed, keeping first-listed order.

Multi-valued genes (--multi)
----------------------------
- first : the gene counts only toward its first listed value (default)
- split : the gene's count is divided equally among its values
- full  : the gene's full count goes to every value (totals exceed read counts)
"""

import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .utils import AndromedaError

UNDEF_TAXA = "UNDEF_TAXA"
UNANNOTATED = "UNANNOTATED"
MISSING_VALUES = {"", "-", "nan", "NaN", "None"}

# columns that are free text or bookkeeping, never features
NON_FEATURE_COLUMNS = {"gene", "description", "preferred_name", "length"}

ALIASES = {
    "taxa": "taxa", "taxon": "taxa", "taxonomy": "taxa", "species": "taxa",
    "kegg": "KEGG_ko", "ko": "KEGG_ko", "kegg_ko": "KEGG_ko",
    "pathway": "KEGG_Pathway", "kegg_pathway": "KEGG_Pathway",
    "module": "KEGG_Module", "kegg_module": "KEGG_Module",
    "reaction": "KEGG_Reaction", "kegg_reaction": "KEGG_Reaction",
    "cog": "COG_category", "cog_category": "COG_category",
    "go": "GOs", "gos": "GOs",
    "ec": "EC",
    "cazy": "CAZy",
    "pfam": "PFAMs", "pfams": "PFAMs",
    "brite": "BRITE",
    "tc": "KEGG_TC", "kegg_tc": "KEGG_TC",
    "bigg": "BiGG_Reaction", "bigg_reaction": "BiGG_Reaction",
}

MULTI_MODES = ("first", "split", "full")
_KO_PATHWAY = re.compile(r"^ko(\d{5})$")


def feature_columns(columns):
    return [c for c in columns if c.lower() not in NON_FEATURE_COLUMNS]


def resolve_feature(name, columns):
    """Match a user-supplied feature name (or alias) to a column, case-insensitively."""
    cols = list(columns)
    lower = {c.lower(): c for c in cols}
    key = name.lower()
    target = ALIASES.get(key, name)
    if target.lower() in lower:
        col = lower[target.lower()]
    elif key in lower:
        col = lower[key]
    else:
        raise AndromedaError(
            f"Unknown feature '{name}'. Available: {', '.join(feature_columns(cols))}"
        )
    if col.lower() in NON_FEATURE_COLUMNS:
        raise AndromedaError(
            f"'{col}' is free text, not a category, and cannot be used as a feature. "
            f"Available: {', '.join(feature_columns(cols))}"
        )
    return col


def parse_values(value, column):
    """Parse one annotation cell into an ordered, de-duplicated list of feature IDs."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    s = str(value).strip()
    if s in MISSING_VALUES:
        return []
    col = column.lower()
    if col == "taxa":
        return [] if s == UNDEF_TAXA else [s]
    if col == "cog_category":
        items = [ch for ch in s if ch.isalpha()]
    else:
        items = [x.strip() for x in s.split(",")]
        if col == "kegg_ko":
            items = [x[3:] if x.startswith("ko:") else x for x in items]
        elif col == "kegg_pathway":
            items = [("map" + m.group(1)) if (m := _KO_PATHWAY.match(x)) else x for x in items]
    out, seen = [], set()
    for x in items:
        if x and x not in MISSING_VALUES and x not in seen:
            seen.add(x)
            out.append(x)
    return out


def build_feature_matrix(values, column, multi="first", include_unannotated=False):
    """Gene x feature weight matrix.

    Parameters
    ----------
    values : sequence of annotation strings, one per gene (gene order is kept)
    column : column name (selects the parsing rule)
    multi : 'first' | 'split' | 'full' (see module docstring)
    include_unannotated : if True, genes without a value get the feature
        UNDEF_TAXA (taxa) or UNANNOTATED (functions) instead of being left out

    Returns
    -------
    M : scipy.sparse.csr_matrix, shape (n_genes, n_features), float64
    features : np.ndarray of feature names
    """
    if multi not in MULTI_MODES:
        raise AndromedaError(f"--multi must be one of {MULTI_MODES}")
    values = pd.Series(np.asarray(values, dtype=object))
    codes, uniques = pd.factorize(values, use_na_sentinel=False)
    parsed = [parse_values(u, column) for u in uniques]
    unannot = UNDEF_TAXA if column.lower() == "taxa" else UNANNOTATED

    feat_index = {}
    # per unique annotation string: (feature ids, weights)
    per_unique = []
    for items in parsed:
        if not items:
            items = [unannot] if include_unannotated else []
        elif multi == "first":
            items = items[:1]
        ids = [feat_index.setdefault(x, len(feat_index)) for x in items]
        if not ids:
            w = []
        elif multi == "split":
            w = [1.0 / len(ids)] * len(ids)
        else:
            w = [1.0] * len(ids)
        per_unique.append((ids, w))

    # one row per unique annotation string, then expand to genes by indexing
    indptr = np.zeros(len(per_unique) + 1, dtype=np.int64)
    indptr[1:] = np.cumsum([len(ids) for ids, _ in per_unique])
    indices = np.fromiter((i for ids, _ in per_unique for i in ids), dtype=np.int64, count=indptr[-1])
    data = np.fromiter((x for _, w in per_unique for x in w), dtype=np.float64, count=indptr[-1])
    U = sp.csr_matrix((data, indices, indptr), shape=(len(per_unique), len(feat_index)))
    M = U[codes] if len(values) else sp.csr_matrix((0, len(feat_index)))

    features = np.empty(len(feat_index), dtype=object)
    for k, i in feat_index.items():
        features[i] = k
    return sp.csr_matrix(M), features


def multi_value_fraction(values, column):
    """Fraction of annotated genes that carry more than one value."""
    codes, uniques = pd.factorize(pd.Series(np.asarray(values, dtype=object)), use_na_sentinel=False)
    n_vals = np.array([len(parse_values(u, column)) for u in uniques])
    per_gene = n_vals[codes]
    annotated = per_gene > 0
    if annotated.sum() == 0:
        return 0.0, 0
    return float((per_gene > 1).sum() / annotated.sum()), int(annotated.sum())


def get_genus(taxa_name):
    """Genus from a taxa label ('Genus species', 'Genus_species', 'Genus_species_strain')."""
    return str(taxa_name).replace("_", " ").split()[0]
