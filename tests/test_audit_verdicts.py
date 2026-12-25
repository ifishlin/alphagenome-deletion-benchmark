"""Tests for the verdict rules, on synthetic comparisons.

The benchmark's conclusions rest on two arithmetic decisions: what counts as a strong
match, and what a strong match is evidence *for*. Both are cheap to get subtly wrong
and expensive to notice later, so both are pinned here. No test reads a result file.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

from audit_verdicts import (  # noqa: E402
    EFFECT_THRESHOLD,
    PRIMARY_ENDPOINTS,
    Comparison,
    Verdict,
    by_case,
    by_target,
    direction_stability,
    read_comparisons,
)


def comparison(target="GENE", output_type="RNA_SEQ", log2=0.0, matches=True, case="CASE"):
    return Comparison(
        case=case,
        target=target,
        output_type=output_type,
        track=f"{output_type}-track",
        log2_ratio=log2,
        matches_expected=matches,
    )


# ------------------------------------------------------------ what is strong


def test_strong_needs_both_direction_and_effect():
    assert comparison(log2=0.5, matches=True).is_strong
    assert not comparison(log2=0.5, matches=False).is_strong
    assert not comparison(log2=0.1, matches=True).is_strong


def test_threshold_is_inclusive_and_sign_blind():
    """A down-regulation of the expected size is as strong as an up-regulation."""
    assert comparison(log2=EFFECT_THRESHOLD, matches=True).is_strong
    assert comparison(log2=-EFFECT_THRESHOLD, matches=True).is_strong
    assert not comparison(log2=EFFECT_THRESHOLD - 1e-9, matches=True).is_strong


# ------------------------------------------------- what a strong match proves


def test_two_tracks_of_one_assay_do_not_make_two_independent_lines():
    """The behaviour the audit exists to expose."""
    verdict = Verdict("CASE", "TAL1", [
        comparison(output_type="RNA_SEQ", log2=2.6),
        comparison(output_type="RNA_SEQ", log2=2.4),
    ])
    assert verdict.detected_by_count
    assert not verdict.detected_by_independent_modality
    assert verdict.verdict == "detected on one assay only"


def test_two_assays_do_make_two_independent_lines():
    verdict = Verdict("CASE", "FGF9", [
        comparison(output_type="RNA_SEQ", log2=1.4),
        comparison(output_type="CAGE", log2=0.9),
    ])
    assert verdict.detected_by_independent_modality
    assert verdict.verdict == "detected"


def test_sign_agreement_below_threshold_is_not_detection():
    verdict = Verdict("CASE", "FOXL2", [
        comparison(output_type="RNA_SEQ", log2=-0.01),
        comparison(output_type="CAGE", log2=-0.003),
    ])
    assert verdict.verdict == "sign matches, effect below threshold"


def test_no_matching_direction_is_a_clean_no():
    verdict = Verdict("CASE", "PAX6", [
        comparison(log2=0.04, matches=False),
        comparison(output_type="CAGE", log2=0.09, matches=False),
    ])
    assert verdict.verdict == "no match"


def test_partial_agreement_is_reported_as_mixed():
    verdict = Verdict("CASE", "MYC", [
        comparison(log2=0.04, matches=True),
        comparison(output_type="CAGE", log2=0.09, matches=False),
    ])
    assert verdict.verdict == "mixed"


def test_a_target_with_no_comparisons_is_not_evaluable():
    assert Verdict("CASE", "X", []).verdict == "not evaluable"


# -------------------------------------------------------- what is grouped how


def test_two_targets_of_one_case_get_separate_verdicts():
    """One deletion, two target genes, two answers — the DLX5/DLX6 situation."""
    comparisons = [
        comparison(target="DLX5", output_type="RNA_SEQ", log2=-0.33),
        comparison(target="DLX5", output_type="CAGE", log2=-0.267),
        comparison(target="DLX6", output_type="RNA_SEQ", log2=-0.02),
        comparison(target="DLX6", output_type="CAGE", log2=-0.075),
    ]
    verdicts = {v.target: v for v in by_target(comparisons)}
    assert len(verdicts) == 2
    assert verdicts["DLX5"].verdict == "detected"
    assert verdicts["DLX6"].verdict == "sign matches, effect below threshold"


def test_grouping_by_case_alone_pools_the_two_targets():
    """Why the original aggregation reports one verdict where there are two."""
    comparisons = [
        comparison(target="DLX5", output_type="RNA_SEQ", log2=-0.33),
        comparison(target="DLX5", output_type="CAGE", log2=-0.267),
        comparison(target="DLX6", output_type="RNA_SEQ", log2=-0.02),
        comparison(target="DLX6", output_type="CAGE", log2=-0.075),
    ]
    pooled = by_case(comparisons)
    assert list(pooled) == ["CASE"]
    strong = [c for c in pooled["CASE"] if c.is_strong]
    assert len(strong) == 2
    assert {c.target for c in strong} == {"DLX5"}  # both come from one target


# --------------------------------------------- sensitivity to the coordinates


def test_direction_change_between_interval_sets_is_reported():
    trees = {
        "original intervals": [comparison(target="DLX5", log2=0.003)],
        "verified intervals": [comparison(target="DLX5", log2=-0.330)],
    }
    flagged = direction_stability(trees)
    assert len(flagged) == 1
    (case, target, assay), values = flagged[0]
    assert target == "DLX5"
    assert values["original intervals"] == pytest.approx(0.003)


def test_same_direction_is_not_reported():
    trees = {
        "original intervals": [comparison(target="TAL1", log2=3.0)],
        "verified intervals": [comparison(target="TAL1", log2=2.6)],
    }
    assert direction_stability(trees) == []


def test_a_target_measured_once_cannot_be_compared():
    trees = {
        "original intervals": [comparison(target="MYC", log2=0.1)],
        "verified intervals": [],
    }
    assert direction_stability(trees) == []


# ------------------------------------------------------------------- reading


def test_only_primary_endpoints_are_read(tmp_path):
    """Chromatin and contact tracks are supporting evidence, never the endpoint."""
    path = tmp_path / "comparison.tsv"
    header = ("case\ttarget\toutput_type\ttrack_name\tlog2_ratio_mean\t"
              "direction_matches_expected\n")
    path.write_text(
        header
        + "C\tG\tRNA_SEQ\tt1\t0.5\tTrue\n"
        + "C\tG\tATAC\tt2\t0.9\tTrue\n"
        + "C\tG\tCONTACT_MAPS\tt3\t0.9\tTrue\n"
    )
    rows = read_comparisons(path)
    assert len(rows) == 1
    assert rows[0].output_type == "RNA_SEQ"


def test_procap_is_a_primary_endpoint_in_the_rule():
    """It contributed nothing in practice, but the rule counts it — so the test says so."""
    assert "PROCAP" in PRIMARY_ENDPOINTS
