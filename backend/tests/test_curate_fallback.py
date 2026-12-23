"""Tests for the curation script's condition handling.

The AlphaGenome 2 service rejects condition strings outside its supported set
(e.g. 'UBERON:0000178_CL:0000558' for K562). These cover the fallback to
unconditioned scoring, which keeps real numbers rather than discarding the
variant, and confirm unrelated errors still propagate.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import ClassVar

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]


def _load_curate():
    sys.path.insert(0, str(ROOT / "backend"))
    spec = importlib.util.spec_from_file_location(
        "curate", ROOT / "scripts" / "curate_alphagenome.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["curate"] = module
    spec.loader.exec_module(module)
    return module


curate = _load_curate()


class CondError(Exception):
    def __str__(self):
        return 'Unsupported condition: "UBERON:0000178_CL:0000558"'


class OtherError(Exception):
    def __str__(self):
        return "DEADLINE_EXCEEDED: upstream timeout"


class FakeDna:
    def __init__(self, fail_on_condition=True):
        self.calls = []
        self.fail_on_condition = fail_on_condition

    def score_variant(self, *, interval, variant, condition, variant_scorers):
        self.calls.append(condition)
        if condition is not None and self.fail_on_condition:
            raise CondError()
        return ["scores"]


class FakeInterval:
    def resize(self, n):
        return self


class FakeVariant:
    reference_interval = FakeInterval()


class FakeScorers:
    RECOMMENDED_VARIANT_SCORERS: ClassVar[dict[str, int]] = {
        "RNA_SEQ": 1, "DNASE": 2, "ATAC": 3,
    }

    @staticmethod
    def tidy_scores(scores, stringify_objects=False):
        return pd.DataFrame(
            [{"output_type": "RNA_SEQ", "raw_score": -1.25, "gene_name": "HBB",
              "track_name": "t", "imputation_mode": "m"}]
        )


class FakeDnaClient:
    SEQUENCE_LENGTH_1MB = 2**20


def test_unsupported_condition_falls_back_to_unconditioned():
    dna = FakeDna()
    out, used = curate.score_v2(
        dna, FakeScorers, None, FakeDnaClient, FakeVariant(),
        "UBERON:0000178_CL:0000558",
    )
    assert dna.calls == ["UBERON:0000178_CL:0000558", None]
    assert used is None
    assert len(out) == 1 and out[0]["raw_score"] == -1.25


def test_unrelated_errors_still_propagate():
    class FailOther(FakeDna):
        def score_variant(self, **kw):
            raise OtherError()

    with pytest.raises(OtherError):
        curate.score_v2(
            FailOther(), FakeScorers, None, FakeDnaClient, FakeVariant(),
            "UBERON:0001134",
        )


def test_supported_condition_is_not_retried():
    dna = FakeDna(fail_on_condition=False)
    _out, used = curate.score_v2(
        dna, FakeScorers, None, FakeDnaClient, FakeVariant(), "UBERON:0001134"
    )
    assert dna.calls == ["UBERON:0001134"]
    assert used == "UBERON:0001134"


def test_no_condition_does_not_retry():
    dna = FakeDna()
    _out, used = curate.score_v2(
        dna, FakeScorers, None, FakeDnaClient, FakeVariant(), None
    )
    assert dna.calls == [None]
    assert used is None
