"""One verdict and one name per gene, on every sheet.

The Summary counted only confident AMRFinderPlus genes, but the matrix, the
AMR_genes sheet, the pivot and the resistance score each read the raw primary
hits: a partial or uncounted gene looked like a detection there, under whatever
name its own catalogue gives it.
"""

from __future__ import annotations

from openpyxl import load_workbook

from hydra_win import excel
from test_excel import _hit, _result, _table


def _noisy(name="g2"):
    """_result() plus a partial gene, a megares-only gene and a CARD-named one."""
    result = _result(name, kpc=False)
    result.hits += [
        _hit(name, "ncbi", "blaTEM-1", start=40000, end=40620, coverage=72.4,
             resolution="PARTIAL"),
        _hit(name, "protein", "blaTEM-1", start=40000, end=40620, coverage=72.0,
             resolution="PARTIAL", method="PARTIALX", primary=False),
        _hit(name, "megares", "ACRA", start=60000, end=61194, drug_class="EFFLUX"),
        _hit(name, "card", "KPC-3", start=70000, end=70881),
        _hit(name, "protein", "blaKPC-3", start=70000, end=70881, method="EXACTX",
             primary=False),
        _hit(name, "protein", "merA", start=80000, end=81600, element_type="STRESS",
             drug_class="MERCURY", method="EXACTX"),
    ]
    return result


def _genome(tmp_path, result):
    return load_workbook(excel.write_genome_workbook(
        result, tmp_path / f"{result.sample}.xlsx", excel.RunInfo(app_version="test"),
        databases=("ncbi", "protein", "card", "megares")))


def _cumulative(tmp_path, *results):
    return load_workbook(excel.write_cumulative_workbook(
        list(results), tmp_path / "Cumulative_results.xlsx", excel.RunInfo(app_version="test")))


def test_the_matrix_shows_only_the_genes_the_summary_counts(tmp_path):
    wb = _cumulative(tmp_path, _result("g1"), _noisy())
    row = {r["Assembly"]: r for r in _table(wb["AMR_matrix"], header_row=2)}["g2"]
    assert "blaTEM-1" not in row and "ACRA" not in row
    assert row["merA"] == 100.0                       # stress genes keep their columns
    summary = {r["Assembly"]: r for r in _table(wb["Summary"])}["g2"]
    assert row["AMR genes (distinct, n)"] == summary["AMR genes (distinct, n)"] == 2


def test_a_gene_carries_amrfinderplus_name_whichever_database_was_primary(tmp_path):
    result = _noisy()
    assert excel.primary_genes(result, excel.AMR) == ["blaSHV-11", "blaKPC-3"]
    wb = _cumulative(tmp_path, _result("g1"), result)
    header = [c.value for c in wb["AMR_matrix"][2]]
    assert "blaKPC-3" in header and "KPC-3" not in header


def test_the_gene_sheet_has_one_row_per_counted_gene(tmp_path):
    rows = _table(_genome(tmp_path, _noisy())["AMR_genes"])
    assert [r["Gene"] for r in rows] == ["blaSHV-11", "blaKPC-3", "merA"]


def test_everything_not_counted_is_on_its_own_sheet_with_the_reason(tmp_path):
    wb = _genome(tmp_path, _noisy())
    rows = {r["Gene"]: r for r in _table(wb["AMR_to_check"])}
    assert set(rows) == {"blaTEM-1", "ACRA"}
    assert rows["blaTEM-1"]["Confident call"].startswith("check: partial")
    assert rows["ACRA"]["Confident call"].startswith("not counted")
    # Nothing is lost: every raw hit is still on All_hits.
    assert len(_table(wb["All_hits"])) == len(_noisy().hits)


def test_the_cumulative_book_lists_what_was_left_out_of_the_matrix(tmp_path):
    rows = _table(_cumulative(tmp_path, _result("g1"), _noisy())["AMR_to_check"])
    assert {(r["Assembly"], r["Gene"]) for r in rows} == {("g2", "blaTEM-1"), ("g2", "ACRA")}


def test_the_pivot_says_which_rows_are_counted(tmp_path):
    rows = {r["Gene"]: r for r in _table(_genome(tmp_path, _noisy())["Pivot"], header_row=5)}
    assert rows["blaKPC-3"]["Confident call"] == "confident"
    assert rows["blaTEM-1"]["Confident call"].startswith("check:")
    assert rows["ACRA"]["Confident call"].startswith("not counted")
    assert rows["blaKPC-3"]["card"] == 100.0


def test_a_stop_codon_seen_by_the_protein_search_decides_whichever_call_is_primary():
    result = _result("g", kpc=False)
    result.hits += [
        _hit("g", "ncbi", "blaTEM-1", start=40000, end=40860, identity=99.7),
        _hit("g", "protein", "blaTEM", start=40000, end=40860, identity=99.3, primary=False,
             method="INTERNAL_STOP", resolution="INTERNAL_STOP")]
    assert excel.primary_genes(result, excel.AMR) == ["blaSHV-11"]
    assert excel.amr_to_check(result) == ["blaTEM (internal stop codon: may not be functional)"]


def test_two_alleles_of_one_family_share_a_column_but_are_both_counted(tmp_path):
    result = _result("g", kpc=False)
    for start, closest in ((40000, "blaCTX-M-15"), (50000, "blaCTX-M-27")):
        hit = _hit("g", "protein", "blaCTX-M", start=start, end=start + 875, identity=99.7,
                   method="BLASTX")
        hit.closest = closest
        result.hits.append(hit)
    row = _table(_cumulative(tmp_path, result, _result("h"))["AMR_matrix"], header_row=2)[0]
    assert row["blaCTX-M"] == 99.7
    assert row["AMR genes (distinct, n)"] == excel.category_counts(result)[excel.AMR] == 3


def test_the_scores_rest_on_counted_genes_only():
    partial = _result("g", kpc=False)
    partial.hits.append(_hit("g", "protein", "blaKPC-2", start=40000, end=40500, coverage=57.0,
                             resolution="PARTIAL", method="PARTIALX"))
    partial.scores.update(has_carbapenemase=True, resistance_score=2)      # as upstream scores it
    excel.score_counted_genes(partial)
    assert partial.scores["has_carbapenemase"] is False
    assert partial.scores["resistance_score"] == 0
    whole = _result("g")
    excel.score_counted_genes(whole)
    assert whole.scores["has_carbapenemase"] is True and whole.scores["resistance_score"] == 2


def test_one_gene_gets_one_verdict_whatever_order_the_hits_arrive_in(tmp_path):
    """A redundant call joins the locus it overlaps most, not the first one.

    All_hits was judged from a sorted copy of the hits while every other sheet
    used the engine's own order, so one workbook could call the same gene
    partial on one sheet and confident on another.
    """
    def built(order):
        result = _result("g3", kpc=False)
        partial = _hit("g3", "protein", "blaFOO", start=1, end=500,
                       coverage=80.0, resolution="PARTIAL", method="PARTIALX")
        whole = _hit("g3", "protein", "blaBAR", start=600, end=1100, method="EXACTX")
        wide = _hit("g3", "megares", "BLAFOO-OPERON", start=1, end=1100, primary=False)
        result.hits = result.hits + ([whole, partial, wide] if order
                                     else [partial, whole, wide])
        return result

    verdicts = []
    for order in (0, 1):
        wb = _genome(tmp_path, built(order))
        listed = {r["Gene"]: r["Confident call"]
                  for r in _table(wb["AMR_genes"]) + _table(wb["AMR_to_check"])}
        everywhere = {r["Gene"]: r["Confident call"] for r in _table(wb["All_hits"])
                      if r["Gene"] == "blaFOO"}
        assert listed["blaFOO"] == everywhere["blaFOO"], (order, listed, everywhere)
        verdicts.append(listed["blaFOO"])
    assert verdicts[0] == verdicts[1]
    assert verdicts[0].startswith("check: partial")


def test_a_call_with_no_primary_at_its_locus_is_still_listed(tmp_path):
    """An orphan was stamped '-' on All_hits and left off both AMR sheets."""
    result = _result("g4", kpc=False)
    result.hits += [_hit("g4", "megares", "AAC6-PRIME", start=200000, end=200600,
                         primary=False)]
    wb = _genome(tmp_path, result)
    listed = {r["Gene"]: r["Confident call"]
              for r in _table(wb["AMR_genes"]) + _table(wb["AMR_to_check"])}
    assert "AAC6-PRIME" in listed and listed["AAC6-PRIME"] != "-"


def test_a_locus_with_no_primary_call_keeps_its_verdict_on_all_hits():
    """The orphan speaks for itself, so nothing may blank it.

    confident_labels writes the verdict under id(locus.primary), and for a
    locus with no primary call that hit is itself non-primary - so the
    following loop, which blanks redundant calls, overwrote the verdict it had
    just written and the gene showed "-" with its verdict nowhere.
    """
    orphan = _hit("s", "megares", "MDTK", start=200000, end=200600,
                  coverage=100.0, identity=99.0, primary=False)
    labels = excel.confident_labels([orphan])
    assert labels.get(id(orphan)) not in (None, "-")


def test_a_stress_gene_other_catalogues_alone_report_is_not_counted(tmp_path):
    """Its own cell says "not counted", so the count must agree with it.

    verdict_text asks AMRFinderPlus's opinion of a stress gene, and a stress
    gene only CARD or MEGARes reports gets "not counted: AMRFinderPlus does not
    report this gene" - while category_rows still put it among the counted.
    """
    result = _result("s")
    result.hits = [_hit("s", "megares", "QACL", start=1, end=500,
                        coverage=100.0, identity=99.0, element_type="STRESS")]
    counted, check, labels = excel.category_rows(result, excel.STRESS)
    assert counted == []
    assert len(check) == 1
    assert "AMRFinderPlus does not report" in labels[id(check[0])]
