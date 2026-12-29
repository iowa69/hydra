"""Report workbook fixes for 1.5.1: "not screened", distinct counts, the colistin row."""

from __future__ import annotations

from openpyxl import load_workbook

from hydra_amr.records import MutationDetail
from hydra_win import excel
from test_excel import _hit, _result

MISSING = {"plasmidfinder": "no plasmid replicon typing (PlasmidFinder not installed)",
           "vfdb": "VFDB virulence genes not screened"}
PLASMIDS = "Plasmid replicons (distinct, n)"
VIRULENCE = "Virulence genes (distinct, n)"


def _without(name, *types):
    result = _result(name)
    result.hits = [h for h in result.hits if h.element_type not in types]
    return result


def _pairs(ws):
    return {r[0]: r[1] for r in ws.iter_rows(values_only=True) if r[0]}


def _genome_book(tmp_path, result, missing):
    info = excel.RunInfo(missing_analyses=dict(missing))
    return load_workbook(excel.write_genome_workbook(result, tmp_path / "g.xlsx", info))


def _cumulative_book(tmp_path, results, missing):
    info = excel.RunInfo(missing_analyses=dict(missing))
    return load_workbook(excel.write_cumulative_workbook(results, tmp_path / "c.xlsx", info))


def _rows(ws, header_row=1):
    rows = list(ws.iter_rows(min_row=header_row, values_only=True))
    return {r[0]: dict(zip(rows[0], r)) for r in rows[1:] if r[0]}


# ------------------------------------------------------- 1: not screened, not 0
def test_genome_summary_says_not_screened_for_a_missing_database(tmp_path):
    book = _genome_book(tmp_path, _without("g1", "PLASMID", "VIRULENCE"), MISSING)
    summary = _pairs(book["Summary"])
    assert summary[PLASMIDS] == summary["Plasmid replicons (names)"] == "not screened"
    assert summary[VIRULENCE] == summary["Virulence genes (names)"] == "not screened"


def test_genome_summary_keeps_zero_where_the_search_ran(tmp_path):
    book = _genome_book(tmp_path, _without("g1", "PLASMID"), {})
    summary = _pairs(book["Summary"])
    assert summary[PLASMIDS] == 0
    assert summary["Plasmid replicons (names)"] == "none"


def test_a_hit_from_another_database_is_still_counted(tmp_path):
    summary = _pairs(_genome_book(tmp_path, _result("g1"), MISSING)["Summary"])
    assert summary[VIRULENCE] == 1


def test_mutations_without_the_protein_database_are_not_screened(tmp_path):
    result = _result("g1")
    result.hits = [h for h in result.hits if h.gene != "gyrA"]
    summary = _pairs(_genome_book(tmp_path, result, {"protein": "x"})["Summary"])
    assert summary["Point mutations / disruptions (distinct, n)"] == "not screened"
    assert summary["Point mutations / disruptions"] == "not screened"


def test_cumulative_counts_say_not_screened(tmp_path):
    results = [_without(n, "PLASMID", "VIRULENCE") for n in ("g1", "g2")]
    book = _cumulative_book(tmp_path, results, MISSING)
    row = _rows(book["Summary"])["g1"]
    assert row[PLASMIDS] == row[VIRULENCE] == "not screened"
    for sheet in ("Plasmids_matrix", "Virulence_matrix"):
        assert _rows(book[sheet], 2)["g2"]["Genes (distinct, n)"] == "not screened"


# ------------------------------------------------------------ 2: what is counted
def test_count_labels_say_distinct(tmp_path):
    result = _result("g1")
    result.hits.append(_hit("g1", "ncbi", "blaSHV-11", start=40000, end=40861))
    result.hits.append(_hit("g1", "protein", "blaSHV-11", start=40000, end=40861,
                            method="EXACTX", primary=False))
    book = _genome_book(tmp_path, result, {})
    assert _pairs(book["Summary"])["AMR genes (distinct, n)"] == 2   # two genes, three loci
    book = _cumulative_book(tmp_path, [result, _result("g2")], {})
    assert _rows(book["Summary"])["g1"]["AMR genes (distinct, n)"] == 2
    assert _rows(book["AMR_matrix"], 2)["g1"]["AMR genes (distinct, n)"] == 2


# --------------------------------------------------------------- 3: colistin row
def _colistin(name, *, gene=False):
    result = _result(name)
    result.hits.append(_hit(
        name, "protein", "pmrB", start=50000, end=51000, method="POINTX", resolution="POINT",
        drug_class="COLISTIN", subclass="COLISTIN",
        mutation=MutationDetail(symbol="pmrB_A21DfsTer16", call_type="frameshift")))
    if gene:
        for db, method, primary in (("ncbi", "BLASTN", True), ("protein", "EXACTX", False)):
            result.hits.append(_hit(name, db, "mcr-1.1", start=60000, end=61600, method=method,
                                    primary=primary, drug_class="COLISTIN", subclass="COLISTIN"))
    result.scores["has_colistin_resistance"] = True
    return result


def test_colistin_row_says_when_only_a_mutation_is_behind_it(tmp_path):
    label = "Colistin marker (gene or mutation)"
    one = _colistin("g1")
    assert _pairs(_genome_book(tmp_path, one, {})["Summary"])[label] == \
        "yes (mutation, to confirm)"
    book = _cumulative_book(tmp_path, [one, _colistin("g2", gene=True)], {})
    rows = _rows(book["Summary"])
    assert rows["g1"][label] == "yes (mutation, to confirm)"
    assert rows["g2"][label] == "yes"


# --------------------------------------------------------- 5: the Plasmids sheet
def test_plasmids_sheet_says_not_screened(tmp_path):
    book = _genome_book(tmp_path, _without("g1", "PLASMID"), MISSING)
    assert book["Plasmids"]["A2"].value.startswith("not screened")
    assert _genome_book(tmp_path, _without("g1", "PLASMID"), {})["Plasmids"]["A2"].value is None
