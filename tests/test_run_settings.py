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


# ---- a fraction is not taken for a percentage --------------------------------
@pytest.mark.parametrize("value", ["1", "1.0", "1,0", "1%", 1, 1.0])
def test_one_is_the_fraction_for_100_percent(value):
    with pytest.raises(core.SettingsError, match="1 would mean 1%. For 100%, enter 100$"):
        core.parse_percent(value, "Minimum identity")


@pytest.mark.parametrize("value, hint", [("0.98", "98"), ("0.29", "29"), ("0.015", "1.5")])
def test_the_suggested_percentage_is_accepted(value, hint):
    with pytest.raises(core.SettingsError, match=f"For {hint}%, enter {hint}$"):
        core.parse_percent(value, "Minimum identity")
    assert core.parse_percent(hint, "Minimum identity") == float(hint)


@pytest.mark.parametrize("value", ["0.01", "0.005", "0.01000001"])
def test_nothing_is_suggested_that_would_be_refused(value):
    with pytest.raises(core.SettingsError, match="Enter 0, or a number above 1 and up to 100$"):
        core.parse_percent(value, "Minimum identity")


# ---- a cut-off of 0% is a set value ------------------------------------------
@pytest.mark.parametrize("name, text", [
    ("gene_identity", "counted-gene identity"), ("gene_coverage", "counted-gene coverage"),
    ("partial_coverage", "partial-gene coverage"), ("mutation_identity", "mutation identity"),
    ("mutation_coverage", "mutation coverage")])
def test_a_cutoff_of_zero_is_recorded(name, text):
    flags = core.Settings.parse(**{name: "0"}).describe()["Equivalent upstream flags"]
    assert flags.endswith(f"(upstream has no flag for: {text})")


def test_automatic_settings_need_no_upstream_flag():
    assert core.Settings().describe()["Equivalent upstream flags"] == "none (upstream defaults)"


# ---- the longest "shortest contig" -------------------------------------------
def test_a_contig_length_is_written_as_a_whole_number():
    settings = core.Settings.parse(min_contig="1000000")
    assert settings.cli_flags() == ["--min-contig-length", "1000000"]
    assert settings.changed() == ["contigs ≥ 1000000 bp"]


def test_the_hydra_command_accepts_the_recorded_flags():
    pytest.importorskip("pandas")  # upstream's CLI module imports its report writers
    from hydra_amr import cli as upstream

    settings = core.Settings.parse(identity="92.5", coverage="70", min_contig="1000000")
    args = upstream.build_parser().parse_args(["run", "-a", "x.fasta", *settings.cli_flags()])
    assert (args.min_identity, args.min_coverage, args.min_contig_length) == (92.5, 70, 1000000)
