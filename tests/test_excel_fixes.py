"""The workbook bugs fixed in 1.5.1, on synthetic results (no BLAST, no databases)."""

from __future__ import annotations

import pytest
from openpyxl import load_workbook

from hydra_win import calls, core, excel
from test_excel import _hit, _result


def _genome(tmp_path, result, info=None):
    return load_workbook(excel.write_genome_workbook(
        result, tmp_path / f"{result.sample}.xlsx", info,
        databases=("ncbi", "protein", "card", "megares")))


def _cumulative(tmp_path, *results, info=None):
    return load_workbook(excel.write_cumulative_workbook(
        list(results), tmp_path / "Cumulative_results.xlsx", info))


def _summary(wb):
    return {r[0]: r[1] for r in wb["Summary"].iter_rows(values_only=True) if r[0]}


def _replicon(name="g", **kw):
    return _hit(name, "plasmidfinder", "IncX3_1", start=100, end=473, contig="plasmid_B",
                element_type="PLASMID", drug_class="", **kw)


def _virulence(name="g", **kw):
    return _hit(name, "vfdb", "iucA", start=50000, end=51700, element_type="VIRULENCE",
                drug_class="", **kw)


# ---- B112, B114, B32: the user's cut-offs for plasmids and virulence genes ----
def _counted(cat, settings, hit):
    result = _result("g")
    result.hits = [hit]
    result.hydra_win_bar = settings.bar()
    return bool(excel.primary_genes(result, cat))


@pytest.mark.parametrize("settings", [
    dict(min_identity=80.0, min_coverage=80.0),                    # the abricate preset
    dict(per_database={"plasmidfinder": (80.0, 60.0)})])
def test_a_replicon_found_at_the_users_cutoff_is_counted(settings):
    found = _replicon(identity=88.0)
    assert _counted(excel.PLASMID, core.Settings(**settings), found)
    assert not _counted(excel.PLASMID, core.Settings(), found)     # Automatic is as it was


def test_a_virulence_gene_found_at_the_users_coverage_is_counted():
    found = _virulence(coverage=70.0, resolution="PARTIAL")
    staramr = core.Settings(min_identity=98.0, min_coverage=60.0)
    assert _counted(excel.VIRULENCE, staramr, found)
    assert not _counted(excel.VIRULENCE, core.Settings(), found)


def test_another_databases_cutoff_leaves_plasmids_alone():
    settings = core.Settings(per_database={"card": (70.0, None)})
    assert not _counted(excel.PLASMID, settings, _replicon(identity=88.0))


@pytest.mark.parametrize("coverage, counted", [
    (None, True), (75.0, True), (89.0, True), (90.0, False), (91.0, False)])
def test_a_lower_counted_coverage_never_loses_a_replicon(coverage, counted):
    found = _replicon(coverage=70.0, resolution="PARTIAL")
    assert _counted(excel.PLASMID, core.Settings(gene_coverage=coverage), found) is counted


def test_a_lower_counted_coverage_also_counts_more_virulence_genes():
    found = _virulence(coverage=70.0, resolution="PARTIAL")
    assert _counted(excel.VIRULENCE, core.Settings(gene_coverage=65.0), found)
    assert not _counted(excel.VIRULENCE, core.Settings(gene_coverage=90.0),
                        _virulence(coverage=85.0, resolution="PARTIAL"))


def test_the_rule_text_knows_a_typed_90_from_automatic():
    assert calls.rule_text(core.Settings().bar()) == calls.RULE_TEXT
    assert ">= 90% of the reference gene (set by user)" in calls.rule_text(
        core.Settings(gene_coverage=90.0).bar())
    # The search cut-offs do not change what a resistance gene needs.
    assert calls.rule_text(core.Settings(min_identity=85.0).bar()) == calls.RULE_TEXT
