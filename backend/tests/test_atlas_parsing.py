"""Tests for Atlas response parsing.

These use lightweight stand-ins with the same surface as anndata.AnnData
(.X, .var, .layers), so the suite runs without the optional alphagenome
extra installed. The shapes mirror what
alphagenome.atlas.convert_variant_scores_to_anndata builds: raw scores in
.X, feature names on .var.index, calibrated scores in a 'quantiles' layer.
"""
from __future__ import annotations

import math

import pytest

from app.services.atlas_parsing import (
    AVI_FEATURE_SCORER,
    AVI_SCORER,
    extract_avi_score,
    extract_feature_importance,
    quantile_to_percentile,
    quantile_to_rank,
    summarize_atlas,
)


class FakeIndex(list):
    pass


class FakeVar:
    """Stand-in with no usable columns; names live on the index."""

    def __init__(self, names):
        self.index = FakeIndex(names)

    def __getitem__(self, key):
        raise KeyError(key)


class AtlasVar:
    """Mirrors what Atlas actually returns: a default integer index plus a
    'name' column carrying the real feature names."""

    def __init__(self, names):
        self.index = FakeIndex(range(len(names)))
        self._cols = {"name": list(names), "strand": ["."] * len(names)}

    @property
    def columns(self):
        return list(self._cols)

    def __getitem__(self, key):
        return self._cols[key]


class AtlasAnnData:
    def __init__(self, X, names, quantiles=None):
        self.X = X
        self.var = AtlasVar(names)
        self.layers = {"quantiles": quantiles} if quantiles is not None else {}


class FakeAnnData:
    """Minimal stand-in for anndata.AnnData."""

    def __init__(self, X, var_names=None, quantiles=None):
        self.X = X
        self.var = FakeVar(var_names or [])
        self.layers = {"quantiles": quantiles} if quantiles is not None else {}


MODALITIES = [
    "RNA_SEQ", "DNASE", "ATAC", "CAGE", "PROCAP", "SPLICE_SITES",
    "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS", "CHIP_HISTONE", "CHIP_TF",
    "CONTACT_MAPS", "POLYADENYLATION", "H3K27AC", "H3K4ME3", "CTCF",
    "H3K36ME3", "H3K9ME3", "TSS",
]


def full_response():
    return {
        AVI_SCORER: FakeAnnData([[2.37]], ["AVI_SCORE"], quantiles=[[0.9993]]),
        AVI_FEATURE_SCORER: FakeAnnData(
            [[round(-0.4 + i * 0.07, 4) for i in range(18)]], MODALITIES
        ),
    }


def test_populated_response_yields_scores():
    s = summarize_atlas(full_response())
    assert s["populated"] is True
    assert s["avi_raw"] == 2.37
    assert s["avi_quantile"] == 0.9993
    assert s["top_percentile"] == 0.07
    assert len(s["features"]) == 18
    assert s["top_modality"] == s["features"][0]["modality"]


def test_features_sorted_by_absolute_importance():
    resp = {AVI_FEATURE_SCORER: FakeAnnData([[0.1, -0.95, 0.5]], ["A", "B", "C"])}
    feats = extract_feature_importance(resp)
    assert [f["modality"] for f in feats] == ["B", "C", "A"]


def test_feature_limit_is_respected():
    resp = {AVI_FEATURE_SCORER: FakeAnnData([[float(i) for i in range(30)]],
                                            [f"M{i}" for i in range(30)])}
    assert len(extract_feature_importance(resp, limit=18)) == 18


def test_missing_quantiles_layer_is_not_fatal():
    resp = {AVI_SCORER: FakeAnnData([[1.5]], ["AVI_SCORE"])}
    s = summarize_atlas(resp)
    assert s["avi_raw"] == 1.5
    assert s["avi_quantile"] is None
    assert s["top_percentile"] is None
    assert s["populated"] is True


def test_empty_response_is_reported_not_silently_populated():
    """The regression this module exists for: an empty result must not
    masquerade as a populated one."""
    s = summarize_atlas({})
    assert s["populated"] is False
    assert s["avi_raw"] is None
    assert s["features"] == []
    assert "diagnostic" in s
    assert AVI_SCORER in s["diagnostic"]


def test_unexpected_scorer_names_surface_in_diagnostic():
    s = summarize_atlas({"SOME_OTHER_SCORER": FakeAnnData([[1.0]], ["x"])})
    assert s["populated"] is False
    assert s["scorers_returned"] == ["SOME_OTHER_SCORER"]
    assert "SOME_OTHER_SCORER" in s["diagnostic"]


def test_nan_and_inf_are_discarded():
    resp = {AVI_SCORER: FakeAnnData([[float("nan")]], ["AVI_SCORE"])}
    assert summarize_atlas(resp)["populated"] is False
    resp = {AVI_SCORER: FakeAnnData([[math.inf]], ["AVI_SCORE"])}
    assert summarize_atlas(resp)["avi_raw"] is None


def test_none_response_handled():
    assert summarize_atlas(None)["populated"] is False


def test_multi_row_picks_largest_magnitude():
    """Gene-level scoring returns one row per gene; take the strongest."""
    resp = {AVI_SCORER: FakeAnnData([[0.2], [-3.9], [1.1]], ["AVI_SCORE"])}
    assert extract_avi_score(resp)["raw"] == -3.9


def test_column_labels_fall_back_when_var_is_unusable():
    resp = {AVI_FEATURE_SCORER: FakeAnnData([[0.5, 0.2]], [])}
    feats = extract_feature_importance(resp)
    assert [f["modality"] for f in feats] == ["feature_0", "feature_1"]


@pytest.mark.parametrize(
    "quantile,expected",
    [(0.9993, 0.07), (0.5, 50.0), (1.0, 0.0), (0.0, 100.0), (None, None), (1.7, None)],
)
def test_quantile_to_percentile(quantile, expected):
    assert quantile_to_percentile(quantile) == expected


def test_old_attribute_access_pattern_would_have_failed():
    """Documents the original bug: the response is a mapping, so attribute
    access returns the default and the caller writes nulls without error."""
    resp = full_response()
    assert getattr(resp, "avi_score", None) is None
    assert (getattr(resp, "feature_importance", {}) or {}) == {}
    assert summarize_atlas(resp)["avi_raw"] is not None


ATLAS_FEATURE_NAMES = [
    "MERGED_SPLICING", "MAX_ABS_ATAC", "MAX_ABS_CONTACT_MAPS", "MAX_ABS_DNASE",
    "MAX_ABS_CHIP_TF", "MAX_ABS_CHIP_HISTONE", "MAX_ABS_CAGE", "MAX_ABS_PROCAP",
    "MAX_ABS_RNA_SEQ", "MAX_ABS_POLYADENYLATION", "ALPHAMISSENSE",
    "CACTUS_241_WAY", "PROTEIN_TERMINATION", "START_LOST", "STOP_LOST",
    "PHASTCONS_470_WAY", "IS_INSERTION", "IS_DELETION",
]


def test_feature_names_come_from_the_name_column_not_the_index():
    """Regression: Atlas ships a default integer index beside a 'name' column.
    Reading the index turned 'ALPHAMISSENSE' into '10'."""
    importances = [0.0] * 18
    importances[10] = 0.91  # ALPHAMISSENSE
    resp = {AVI_FEATURE_SCORER: AtlasAnnData([importances], ATLAS_FEATURE_NAMES)}
    feats = extract_feature_importance(resp)
    assert feats[0]["modality"] == "ALPHAMISSENSE"
    assert not feats[0]["modality"].isdigit()


def test_top_modality_is_a_name_for_a_full_atlas_response():
    importances = [0.0] * 18
    importances[11] = -1.4  # CACTUS_241_WAY
    resp = {
        AVI_SCORER: AtlasAnnData([[1.85]], ["AVI_SCORE"], quantiles=[[0.99956]]),
        AVI_FEATURE_SCORER: AtlasAnnData([importances], ATLAS_FEATURE_NAMES),
    }
    s = summarize_atlas(resp)
    assert s["top_modality"] == "CACTUS_241_WAY"
    assert s["percentile_rank"] == 99.956
    assert s["top_percentile"] == 0.044


def test_numeric_labels_are_rejected_as_names():
    """A var whose only candidate labels are digits must not be used."""
    resp = {AVI_FEATURE_SCORER: AtlasAnnData([[0.5, 0.2]], ["0", "1"])}
    feats = extract_feature_importance(resp)
    assert [f["modality"] for f in feats] == ["feature_0", "feature_1"]


@pytest.mark.parametrize(
    "quantile,rank",
    [(0.99956, 99.956), (0.01197, 1.197), (0.5, 50.0), (None, None), (-0.1, None)],
)
def test_quantile_to_rank(quantile, rank):
    assert quantile_to_rank(quantile) == rank


def test_low_scoring_variant_is_not_described_as_top_ranked():
    """PCSK9 variants came back at quantile ~0.012; rendering that as
    'top 98.8%' would read as strong while meaning the opposite."""
    resp = {AVI_SCORER: AtlasAnnData([[-0.19]], ["AVI_SCORE"], quantiles=[[0.01197]])}
    s = summarize_atlas(resp)
    assert s["percentile_rank"] == 1.197
    assert s["percentile_rank"] < 50
