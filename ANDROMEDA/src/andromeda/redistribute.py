"""Genus-level redistribution of poorly supported species.

A species is "undersupported" in a sample when fewer than --min-genes of its
genes were detected (count > 0) in that sample. Its abundance is removed and
handed to the well-supported species of the same genus in that sample.

--redistribute
    even          each well-supported species in the genus gets an equal share
    proportional  shares are proportional to each recipient's current abundance
    none          no redistribution

--orphan (a genus in which NO species is well supported)
    keep  the undersupported species stay as they are
    drop  they are removed and the sample is renormalized to sum to 1

Genes without a taxonomic assignment (UNDEF_TAXA) never donate or receive.
"""

import pandas as pd

from .annotations import UNDEF_TAXA, UNANNOTATED, get_genus

REDISTRIBUTE_MODES = ("even", "proportional", "none")
ORPHAN_MODES = ("keep", "drop")
_SKIP = {UNDEF_TAXA, UNANNOTATED}


def redistribute_within_genus(relabd, n_genes, min_genes, mode="even", orphan="keep"):
    """Redistribute one sample's relative abundances.

    Parameters
    ----------
    relabd : pd.Series   taxa -> relative abundance (sums to 1)
    n_genes : pd.Series  taxa -> number of detected genes in this sample
    min_genes : int
    mode : 'even' | 'proportional'
    orphan : 'keep' | 'drop'

    Returns
    -------
    out : pd.Series   updated abundances (zeros removed, sums to 1)
    log : pd.DataFrame  genus, removed, recipients, relabd_moved, action
    """
    if mode not in ("even", "proportional"):
        raise ValueError(f"mode must be 'even' or 'proportional', got {mode!r}")
    if orphan not in ORPHAN_MODES:
        raise ValueError(f"orphan must be one of {ORPHAN_MODES}, got {orphan!r}")

    relabd = relabd[relabd > 0]
    df = pd.DataFrame({
        "relabd": relabd,
        "n_genes": n_genes.reindex(relabd.index).fillna(0),
    })
    eligible = ~df.index.isin(list(_SKIP))
    df = df[eligible]
    df["genus"] = [get_genus(t) for t in df.index]
    df["low"] = df["n_genes"] < min_genes

    out = relabd.astype(float).copy()
    log = []
    for genus, g in df.groupby("genus", sort=True):
        low_idx = g.index[g["low"]]
        keep_idx = g.index[~g["low"]]
        if len(low_idx) == 0:
            continue
        lost = g.loc[low_idx, "relabd"].sum()

        if len(keep_idx) == 0:
            if orphan == "drop":
                out[low_idx] = 0
                log.append({"genus": genus, "removed": ";".join(low_idx), "recipients": "",
                            "relabd_moved": lost, "action": "dropped"})
            else:
                log.append({"genus": genus, "removed": "", "recipients": "",
                            "relabd_moved": 0.0, "action": "kept (no well-supported species)"})
            continue

        out[low_idx] = 0
        recv = g.loc[keep_idx, "relabd"]
        if mode == "proportional" and recv.sum() > 0:
            out[keep_idx] += lost * (recv / recv.sum())
        else:
            out[keep_idx] += lost / len(keep_idx)
        log.append({"genus": genus, "removed": ";".join(low_idx), "recipients": ";".join(keep_idx),
                    "relabd_moved": lost, "action": "redistributed"})

    out = out[out > 0]
    if out.sum() > 0:
        out = out / out.sum()
    return out, pd.DataFrame(log, columns=["genus", "removed", "recipients", "relabd_moved", "action"])
