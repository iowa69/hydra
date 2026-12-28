"""The settings: Automatic is the standard tools' rules, and follows what is set."""

from __future__ import annotations

import pytest
from openpyxl import load_workbook

from hydra_amr.config import Thresholds
from hydra_win import calls, cli, core, excel
from test_excel import _hit, _result, _table


def test_automatic_changes_nothing():
    settings = core.Settings.parse()
    assert settings == core.Settings() and settings.automatic
    assert vars(settings.thresholds()) == vars(Thresholds())
    assert settings.bar() == calls.AUTOMATIC
    assert settings.changed() == [] and settings.cli_flags() == []


def test_threads_alone_leave_the_results_automatic():
    assert core.Settings(threads=2).automatic
    assert not core.Settings(count_other=True).automatic
    assert not core.Settings(per_database={"card": (95.0, None)}).automatic


@pytest.mark.parametrize("settings, database, expected", [
    (core.Settings(), "card", (80, "automatic")),
    (core.Settings(), "plasmidfinder", (95, "automatic")),
    (core.Settings(min_identity=85), "plasmidfinder", (85, "all")),
    (core.Settings(min_identity=85, per_database={"card": (70.0, None)}), "card", (70, "own")),
    # Counting genes from 70% is pointless if the search stops at 80%.
    (core.Settings(gene_identity=70), "card", (70, "counted")),
    (core.Settings(gene_identity=98), "card", (80, "automatic")),
    (core.Settings(gene_identity=70), "vfdb", (80, "automatic")),
    (core.Settings(gene_identity=70, min_identity=85), "card", (85, "all"))])
def test_where_a_database_gets_its_cutoff(settings, database, expected):
    assert settings.cutoff(database, "identity") == expected


def test_the_partial_limit_follows_the_counted_coverage():
    assert core.Settings().resolved("partial_coverage") == 50
    low = core.Settings(gene_coverage=40)
    assert low.resolved("partial_coverage") == 40
    t = low.thresholds()
    assert (t.protein_min_coverage, t.partial_coverage, t.protein_partial_coverage) == (40, 40, 40)
    assert t.per_database["card"] == (None, 40)


def test_contradicting_values_are_refused():
    with pytest.raises(core.SettingsError, match="cannot be above"):
        core.Settings.parse(partial_coverage="95")
    assert core.Settings.parse(partial_coverage="95", gene_coverage="98").partial_coverage == 95


@pytest.mark.parametrize("field, value", [
    ("gene_identity", "101"), ("mutation_coverage", "x"), ("min_contig", "-5"),
    ("min_contig", "1.5"), ("per_database", {"nosuch": ("90", "")}),
    ("per_database", {"card": ("900", "")})])
def test_bad_values_are_refused(field, value):
    with pytest.raises(core.SettingsError):
        core.Settings.parse(**{field: value})


def test_the_engine_uses_a_databases_own_cutoff(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from hydra_amr.engines import nucl

    asked = {}

    def blast(_program, _query, db, _out, **kw):
        asked[db] = kw["perc_identity"]
        return []

    monkeypatch.setattr(nucl, "blast", blast)
    monkeypatch.setattr(nucl, "check_db_exists", lambda *_: None)
    store = SimpleNamespace(handle=lambda name: SimpleNamespace(
        kind="nucl", fasta=name, n_sequences=1))
    batch = SimpleNamespace(path=tmp_path / "q", n_contigs=1, n_samples=1, id_map={})
    screener = nucl.NucleotideScreener.__new__(nucl.NucleotideScreener)
    screener.store = store
    screener.config = SimpleNamespace(
        thresholds=core.Settings(per_database={"card": (70.0, None)}).thresholds())
    for name in ("card", "resfinder", "plasmidfinder"):
        screener._screen_one(batch, name, tmp_path, 1)
    assert asked == {"card": 65.0, "resfinder": 75.0, "plasmidfinder": 90.0}   # less 5, as ever


def _with_bar(result, settings):
    result.hydra_win_bar = settings.bar()
    return result


def test_a_lower_bar_counts_a_partial_gene_on_every_sheet(tmp_path):
    def noisy(name):
        result = _result(name)
        result.hits.append(_hit(name, "protein", "blaTEM-1", start=40000, end=40620,
                                coverage=72.0, method="BLASTX"))
        return result
    assert "blaTEM-1" not in excel.primary_genes(noisy("a"), excel.AMR)
    lower = _with_bar(noisy("b"), core.Settings(gene_coverage=70))
    assert "blaTEM-1" in excel.primary_genes(lower, excel.AMR)
    wb = load_workbook(excel.write_cumulative_workbook([noisy("a"), lower], tmp_path / "C.xlsx"))
    rows = {r["Assembly"]: r for r in _table(wb["AMR_matrix"], header_row=2)}
    assert rows["a"]["blaTEM-1"] is None and rows["b"]["blaTEM-1"] == 100.0


def test_the_users_identity_replaces_the_curated_cutoff():
    hit = _hit("g", "protein", "cfr", start=1, end=1050, identity=87.0, method="BLASTX")
    hit.rule_identity = 85.0
    assert calls.judge([hit]).confident
    strict = calls.judge([hit], core.Settings(gene_identity=95).bar())
    assert not strict.confident and strict.reason == "87% identity, below the 95% set by user"


def test_other_catalogues_can_be_counted():
    result = _result("g")
    result.hits.append(_hit("g", "megares", "ACRA", start=60000, end=61194))
    assert "ACRA" not in excel.primary_genes(result, excel.AMR)
    _with_bar(result, core.Settings(count_other=True))
    assert "ACRA" in excel.primary_genes(result, excel.AMR)
    assert excel.other_catalogue_genes(result) == []


def test_the_workbook_says_when_the_rule_is_not_automatic(tmp_path):
    def summary(result, settings):
        info = excel.RunInfo(settings=settings.describe())
        wb = load_workbook(excel.write_genome_workbook(result, tmp_path / "g.xlsx", info))
        return {r[0]: r[1] for r in wb["Summary"].iter_rows(values_only=True) if r[0]}
    auto = summary(_result("g"), core.Settings())
    assert auto["Confident call"] == calls.RULE_TEXT
    assert auto["Counted gene: identity"].startswith("Automatic: NCBI's curated")
    custom = core.Settings(gene_identity=70, per_database={"vfdb": (95.0, None)})
    said = summary(_with_bar(_result("g"), custom), custom)
    assert said["Confident call"].startswith("NOT the Automatic rule")
    assert said["Counted gene: identity"] == "70% (set by user)"
    assert "every family" not in said["Counted gene: identity"]
    assert "VFDB identity 95% (set by user)" in said["Cut-offs of single databases"]
    assert "CARD identity 70% (follows the counted-gene rule)" in \
        said["Cut-offs of single databases"]
    assert "no flag for: counted-gene identity, cut-offs of single databases" in \
        said["Equivalent upstream flags"]


# ---- a stricter counting rule lists genes, it does not lose them -------------
def _rules(cap):
    from hydra_amr.engines.families import Family, FamilyRules

    def family(node, complete):
        return Family(node, "", node, node, complete, complete, 2)
    return FamilyRules({"dfrA12": family("dfrA12", 98.0), "cfr": family("cfr", 85.0),
                        "sul1": family("sul1", 0.0)}, identity_cap=cap)


@pytest.mark.parametrize("cap, gene, identity, found", [
    (None, "dfrA12", 97.0, False), (95.0, "dfrA12", 97.0, True),   # loosened to the rule
    (99.0, "dfrA12", 98.5, True), (99.0, "cfr", 87.0, True),       # stricter: still found ...
    (99.0, "cfr", 84.0, False), (99.0, "sul1", 89.0, False),       # ... as NCBI would find it
    (70.0, "sul1", 75.0, True)])
def test_the_search_finds_what_either_rule_would(cap, gene, identity, found):
    assert (_rules(cap).assign(gene, gene, identity, 100.0, exact=False) is not None) is found


def test_a_stricter_rule_never_tightens_the_search():
    t = core.Settings(gene_identity=99, gene_coverage=98).thresholds()
    assert not t.was_set("protein_min_identity") and t.protein_identity_cap == 99
    assert (t.protein_min_coverage, t.partial_coverage, t.protein_partial_coverage) == (90, 90, 50)
    assert t.per_database == {}


def test_a_gene_below_a_stricter_rule_is_listed_with_the_true_reason():
    result = _result("g", kpc=False)
    hit = _hit("g", "protein", "dfrA50", start=40000, end=40500, identity=98.1, method="BLASTX")
    hit.rule_identity = 98.0
    result.hits.append(hit)
    assert "dfrA50" in excel.primary_genes(result, excel.AMR)
    _with_bar(result, core.Settings(gene_identity=99))
    assert "dfrA50" not in excel.primary_genes(result, excel.AMR)
    assert "dfrA50 (98.1% identity, below the 99% set by user)" in excel.amr_to_check(result)


def test_a_fraction_is_not_taken_for_a_percentage():
    with pytest.raises(core.SettingsError, match="enter 90"):
        core.Settings.parse(gene_identity="0.9")
    assert core.Settings.parse(gene_identity="0").gene_identity == 0
