"""The open items of 1.5.1: a zero that stood for "nothing was searched".

The workbook learned to say "not screened" where no search stands behind a zero.
Two places were left out: the window's own table, and a species that no
AMRFinderPlus point-mutation catalogue covers.
"""

from __future__ import annotations

import pytest
from openpyxl import load_workbook

from hydra_amr.records import SpeciesCall
from hydra_win import excel
from test_excel import _result

MUTATIONS = "Point mutations / disruptions (distinct, n)"
NO_GENES = {"ncbi": "NCBI genes not screened", "protein": "no translated search"}


def _pairs(ws):
    return {r[0]: r[1] for r in ws.iter_rows(values_only=True) if r[0]}


def _summary(tmp_path, result, missing=()):
    info = excel.RunInfo(missing_analyses=dict(missing))
    book = load_workbook(excel.write_genome_workbook(result, tmp_path / "g.xlsx", info))
    return _pairs(book["Summary"])


def _without(name, *types):
    """A result whose hits of *types* were never found, so the count is 0."""
    result = _result(name)
    result.hits = [h for h in result.hits if h.element_type not in types]
    return result


def _without_mutations(name="g1", organism="Escherichia"):
    """A result whose point-mutation search found nothing."""
    result = _result(name)
    result.hits = [h for h in result.hits if h.gene != "gyrA"]
    result.species = SpeciesCall(name="Escherichia coli", genus="Escherichia",
                                 species="coli", confidence="strong", organism=organism)
    return result


# --------------------------------------------- the window table, not only the book
def test_the_window_row_says_not_screened_where_the_workbook_does():
    """The table is the first thing a user reads; a 0 there still said "none found"."""
    head = excel.headline(_without("g1", "PLASMID"),
                          {"plasmidfinder": "no plasmid replicon typing"})
    assert head["plasmids"] == "not screened"


def test_the_window_row_keeps_a_count_the_search_stands_behind():
    head = excel.headline(_without("g1", "PLASMID"), {})
    assert head["plasmids"] == 0 and head["amr"] == 2


def test_the_window_row_says_not_screened_for_the_genes_themselves():
    assert excel.headline(_without("g1", "AMR"), NO_GENES)["amr"] == "not screened"


# ------------------------------- a species no point-mutation catalogue covers
def test_mutations_are_not_screened_when_no_catalogue_covers_the_species(tmp_path):
    """Point mutations are catalogued per organism. With no AMRFinderPlus organism
    for the species, none could be looked for, however complete the database is."""
    summary = _summary(tmp_path, _without_mutations(organism=None))
    assert summary[MUTATIONS] == "not screened"


def test_mutations_stay_zero_when_the_species_has_a_catalogue(tmp_path):
    summary = _summary(tmp_path, _without_mutations(organism="Escherichia"))
    assert summary[MUTATIONS] == 0


def test_the_window_row_agrees_with_the_workbook_about_mutations():
    assert excel.headline(_without_mutations(organism=None), {})["mutations"] == "not screened"


@pytest.mark.parametrize("organism", (None, "Escherichia"))
def test_a_mutation_that_was_found_is_always_counted(tmp_path, organism):
    """Whatever the catalogue says, a call in hand is evidence the search ran."""
    result = _result("g1")
    result.species = SpeciesCall(name="Escherichia coli", organism=organism)
    assert _summary(tmp_path, result)[MUTATIONS] == 1
