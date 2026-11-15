import numpy as np
import pandas as pd
import pytest

from andromeda.annotations import build_feature_matrix, parse_values, resolve_feature
from andromeda.function_by_taxa import redistribute_sample
from andromeda.mapping import assign_reads
from andromeda.redistribute import redistribute_within_genus
from andromeda.utils import AndromedaError


# ── parsing ────────────────────────────────────────────────────────────────
def test_parse_kegg_ko_strips_prefix():
    assert parse_values("ko:K00001,ko:K00002", "KEGG_ko") == ["K00001", "K00002"]


def test_parse_pathway_merges_ko_and_map():
    assert parse_values("ko02010,map02010,ko00230", "KEGG_Pathway") == ["map02010", "map00230"]


def test_parse_cog_letters():
    assert parse_values("KL", "COG_category") == ["K", "L"]


@pytest.mark.parametrize("v", ["-", "", None, float("nan")])
def test_parse_missing(v):
    assert parse_values(v, "KEGG_ko") == []


def test_parse_taxa_undef():
    assert parse_values("UNDEF_TAXA", "taxa") == []
    assert parse_values("Streptococcus mitis", "taxa") == ["Streptococcus mitis"]


def test_resolve_aliases_and_free_text():
    cols = ["length", "taxa", "KEGG_ko", "COG_category", "Description"]
    assert resolve_feature("KEGG", cols) == "KEGG_ko"
    assert resolve_feature("cog", cols) == "COG_category"
    with pytest.raises(AndromedaError):
        resolve_feature("Description", cols)
    with pytest.raises(AndromedaError):
        resolve_feature("nonsense", cols)


# ── multi-value handling ───────────────────────────────────────────────────
VALUES = ["ko:K1,ko:K2", "ko:K2", "-"]


def _dense(multi, unannot=False):
    M, f = build_feature_matrix(VALUES, "KEGG_ko", multi=multi, include_unannotated=unannot)
    return pd.DataFrame(M.toarray(), columns=f)


def test_multi_first():
    d = _dense("first")
    assert d.loc[0].to_dict() == {"K1": 1.0, "K2": 0.0}
    assert d.loc[2].sum() == 0


def test_multi_split_conserves():
    d = _dense("split", unannot=True)
    assert d.loc[0, "K1"] == 0.5 and d.loc[0, "K2"] == 0.5
    assert np.allclose(d.sum(axis=1), 1.0)
    assert d.loc[2, "UNANNOTATED"] == 1.0


def test_multi_full():
    d = _dense("full")
    assert d.loc[0].sum() == 2.0


# ── read assignment ────────────────────────────────────────────────────────
def test_assign_reads_best_coverage_and_ties(tmp_path):
    hits = tmp_path / "hits.tsv"
    hits.write_bytes(
        b"r1\tgB\nr1\tgA\n"        # gA higher coverage -> gA
        b"r2\tgC\nr2\tgD\n"        # tie 50/50 -> alphabetically first: gC
        b"r3\tgD\nr3\tgC\n"        # same tie, other order -> still gC
        b"r4\tgB\n"                # single hit
    )
    cov = {b"gA": 90.0, b"gB": 10.0, b"gC": 50.0, b"gD": 50.0}
    counts, stats = assign_reads(hits, cov)
    assert counts == {"gA": 1, "gC": 2, "gB": 1}
    assert stats["reads_assigned"] == 4
    assert stats["reads_multimapped"] == 3
    assert stats["reads_tied"] == 2


# ── genus redistribution (relabd) ──────────────────────────────────────────
REL = pd.Series({"Strep a": 0.4, "Strep b": 0.1, "Prev x": 0.3, "Prev y": 0.2})
NG = pd.Series({"Strep a": 50, "Strep b": 2, "Prev x": 3, "Prev y": 1})


def test_redistribute_even_keep():
    out, log = redistribute_within_genus(REL, NG, 10, "even", "keep")
    assert "Strep b" not in out
    assert out["Strep a"] == pytest.approx(0.5)
    assert out["Prev x"] == pytest.approx(0.3) and out["Prev y"] == pytest.approx(0.2)
    assert set(log["action"]) == {"redistributed", "kept (no well-supported species)"}


def test_redistribute_orphan_drop_renormalizes():
    out, log = redistribute_within_genus(REL, NG, 10, "even", "drop")
    assert list(out.index) == ["Strep a"]
    assert out.sum() == pytest.approx(1.0)
    assert "dropped" in set(log["action"])


def test_redistribute_rejects_bad_orphan():
    with pytest.raises(ValueError):
        redistribute_within_genus(REL, NG, 10, "even", "remove")


def test_undef_taxa_never_redistributed():
    rel = pd.Series({"UNDEF_TAXA": 0.5, "Strep a": 0.5})
    out, _ = redistribute_within_genus(rel, pd.Series({"UNDEF_TAXA": 1, "Strep a": 50}), 10, "even", "drop")
    assert out["UNDEF_TAXA"] == pytest.approx(0.5)


# ── function_by_taxa redistribution ────────────────────────────────────────
def test_fbt_redistribution_only_to_relatives_with_feature():
    # taxa codes: 0 Strep a (ok), 1 Strep b (low), 2 Strep c (ok), 3 UNDEF
    df = pd.DataFrame({
        "taxa":    [0, 1, 1, 2, 3],
        "feature": [0, 0, 1, 2, 0],
        "reads":   [10.0, 4.0, 6.0, 5.0, 3.0],
        "lc":      [1.0, 0.4, 0.6, 0.5, 0.3],
    })
    low = np.array([False, True, False, False])
    genus = np.array([0, 0, 0, -1])
    out, summ = redistribute_sample(df, low, genus, "even", "keep")
    got = {(int(r.taxa), int(r.feature)): r.reads for r in out.itertuples()}
    # feature 0: Strep b's 4 reads -> Strep a (the only well-supported relative with feature 0)
    assert got[(0, 0)] == pytest.approx(14.0)
    # feature 1: no relative carries it -> kept with Strep b
    assert got[(1, 1)] == pytest.approx(6.0)
    # UNDEF untouched, Strep c untouched (does not carry feature 0)
    assert got[(3, 0)] == 3.0 and got[(2, 2)] == 5.0
    assert out["reads"].sum() == pytest.approx(df["reads"].sum())
    assert summ["entries_redistributed"] == 1 and summ["entries_orphaned"] == 1

    out_drop, summ = redistribute_sample(df, low, genus, "even", "drop")
    assert (1, 1) not in {(int(r.taxa), int(r.feature)) for r in out_drop.itertuples()}
    assert summ["reads_dropped"] == pytest.approx(6.0)
