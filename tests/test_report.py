"""The report builders: the HTML page and the tabular views behind it.

These cover bugs found by review in vendored upstream code. hydra_amr.report
is excluded from the frozen Windows build, so none of this ships in the GUI -
it is the Linux CLI path, and it is where the merge is headed.
"""

from __future__ import annotations

import re

import pytest

pytest.importorskip("pandas")

import pandas as pd  # noqa: E402

from hydra_amr.report import html  # noqa: E402
from hydra_amr.report.tables import _coverage_glyph  # noqa: E402


class _Hit:
    def __init__(self, coverage):
        self.coverage = coverage


def test_the_coverage_map_measures_each_bin_rather_than_one_base():
    """It sampled the single base at each bin's left edge.

    A gene covered 2-1500 of 1500 rendered ".==============": one missing base
    at position 1 blanked the first hundred. An alignment shorter than a bin
    that fell between two sampled positions vanished from the map entirely.
    """
    assert _coverage_glyph(_Hit("1-1500/1500")) == "=" * 15
    assert _coverage_glyph(_Hit("2-1500/1500")) == "=" * 15, \
        "one missing base must not blank a hundred"
    assert _coverage_glyph(_Hit("710-740/1500")).count("=") == 1, \
        "an alignment shorter than a bin must still appear"
    assert _coverage_glyph(_Hit("1-750/1500")) == "=" * 8 + "." * 7
    assert _coverage_glyph(_Hit("1-300,1200-1500/1500")) == "===.........==="


def test_the_coverage_map_survives_a_hit_with_no_coverage_string():
    """hit.coverage is nullable; rpartition on None raised AttributeError."""
    assert _coverage_glyph(_Hit(None)) == ""
    assert _coverage_glyph(_Hit("")) == ""
    assert _coverage_glyph(_Hit("1-1500")) == ""


def test_table_sorting_treats_a_sample_id_as_text_not_a_number():
    """parseFloat stopped at the first non-digit.

    "24-001" and "24-002" both became 24 and compared equal, as did ISO dates,
    locus names like 23S_rRNA, and the "100/98" identity cells, so those
    columns did not sort at all.
    """
    match = re.search(r"NUM_RE=/(.*?)/;", html._JS)
    assert match, "the sort must test for a number before comparing as one"
    pattern = re.compile(match.group(1))

    for text in ("24-001", "2026-01-05", "23S_rRNA", "100/98", ""):
        assert not pattern.match(text), f"{text!r} must sort as text"
    for text in ("99.5", "1e3", "-4", "0", ".5"):
        assert pattern.match(text), f"{text!r} must sort as a number"

    # The word still appears in the comment explaining the fix; what must be
    # gone is the call.
    assert "parseFloat(" not in html._JS
    assert "textContent" in html._JS


def test_clustering_survives_a_cohort_with_two_empty_samples():
    """Jaccard between two all-zero rows is 0/0.

    pdist returned NaN, linkage raised, and the whole heatmap silently fell
    back to prevalence ordering for every sample in the run.
    """
    pd = pytest.importorskip("pandas")
    pytest.importorskip("scipy")

    frame = pd.DataFrame(
        [[1, 1, 0], [1, 0, 1], [0, 0, 0], [0, 0, 0]],
        index=["a", "b", "empty1", "empty2"],
        columns=["g1", "g2", "g3"],
    )

    ordered = html._order_axes(frame)

    assert sorted(ordered.index) == sorted(frame.index)
    # The two identically empty samples must end up adjacent: distance 0.
    positions = {name: i for i, name in enumerate(ordered.index)}
    assert abs(positions["empty1"] - positions["empty2"]) == 1


def test_the_heatmap_is_really_clustered(caplog):
    """The fallback hides any error, so assert the clustering itself.

    A missing numpy import once made every report fall back to ordering by
    prevalence, and the test above still passed.
    """
    pytest.importorskip("scipy")
    frame = pd.DataFrame([[1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 0, 1]],
                         index=list("abcd"), columns=list("wxyz"))
    with caplog.at_level("DEBUG", logger="hydra"):
        rows = "".join(html._order_axes(frame).index)
    assert "clustering unavailable" not in caplog.text
    assert rows in ("acbd", "bdac", "cabd", "dbac", "acdb", "bdca", "cadb", "dbca"), rows
