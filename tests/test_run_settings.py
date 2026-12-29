"""What the settings accept, and what a workbook says was used."""

from __future__ import annotations

import pytest

from hydra_amr.config import Config
from hydra_amr.db.manager import DatabaseStore
from hydra_win import core, databases


def _info(tmp_path, settings):
    store = DatabaseStore(tmp_path / "db")
    return core._run_info(store, databases.SCREEN, [],
                          Config(db_dir=store.root, thresholds=settings.thresholds()), settings)


# ---- the recorded search cut-offs are the ones used -------------------------
def test_the_thresholds_row_follows_the_counted_gene_rule(tmp_path):
    info = _info(tmp_path, core.Settings(gene_identity=70))
    assert info.thresholds.startswith(
        "nucleotide >= 80% identity / 60% coverage (per-database defaults apply), except "
        "NCBI identity 70%, CARD identity 70%, ResFinder identity 70%, ARG-ANNOT identity 70%, "
        "MEGARes identity 70%; protein: ")
    assert info.settings["Minimum identity (%)"] == (
        "Automatic: 80% (PlasmidFinder 95%, EcOH 90%), except NCBI 70%, CARD 70%, "
        "ResFinder 70%, ARG-ANNOT 70%, MEGARes 70%")
    assert info.settings["Minimum coverage (%)"] == "Automatic: 60% (EcOH 80%)"


def test_the_thresholds_row_names_a_databases_own_cutoff(tmp_path):
    info = _info(tmp_path, core.Settings(min_identity=85, per_database={"card": (70.0, None)}))
    assert info.thresholds.startswith("nucleotide >= 85% (set by user) identity / 60% (EcOH 80%) "
                                      "coverage, except CARD identity 70%; protein: ")
    assert info.settings["Minimum identity (%)"] == (
        "85% (set by user; applies to every nucleotide database except CARD 70%, replacing the "
        "database defaults)")
    assert info.settings["Cut-offs of single databases"] == "CARD identity 70% (set by user)"


def test_a_database_default_that_was_replaced_is_not_stated(tmp_path):
    info = _info(tmp_path, core.Settings(min_coverage=70,
                                         per_database={"plasmidfinder": (98.0, None)}))
    assert info.thresholds.startswith("nucleotide >= 80% (EcOH 90%) identity / 70% (set by user) "
                                      "coverage, except PlasmidFinder identity 98%; protein: ")
    assert info.settings["Minimum identity (%)"] == \
        "Automatic: 80% (EcOH 90%), except PlasmidFinder 98%"


def test_the_row_is_as_before_where_no_database_stands_apart(tmp_path):
    assert _info(tmp_path, core.Settings()).thresholds.startswith(
        "nucleotide >= 80% identity / 60% coverage (per-database defaults apply); protein: ")
    info = _info(tmp_path, core.Settings(min_identity=85))
    assert "; a value set by the user applies to every nucleotide database; protein: " \
        in info.thresholds
    assert info.settings["Minimum identity (%)"] == (
        "85% (set by user; applies to every nucleotide database, replacing the database defaults)")
