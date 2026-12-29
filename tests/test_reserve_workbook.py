"""The Reserve flags where a reader meets them: the two workbooks."""

from __future__ import annotations

from openpyxl import load_workbook

from hydra_amr.records import MutationDetail, SampleResult, SpeciesCall
from hydra_win import excel, reserve
from test_excel import _hit


def _called(sample, gene, *, start=1000, identity=100.0, coverage=100.0, **kw):
    """An AMR call as a real run makes it: the nucleotide hit and the AMRFinderPlus
    protein call on the same locus, which is what lets it be counted."""
    return [_hit(sample, "ncbi", gene, start=start, end=start + 881, identity=identity,
                 coverage=coverage, **kw),
            _hit(sample, "protein", gene, start=start, end=start + 881, method="EXACTX",
                 identity=identity, coverage=coverage, primary=False, **kw)]


def _genome(sample, species, *genes, organism=None, hits=()):
    out = SampleResult(sample=sample, inputs=[f"{sample}.fasta"])
    out.species = SpeciesCall(name=species, genus=species.split()[0], confidence="strong",
                              organism=organism)
    for index, gene in enumerate(genes):
        out.hits += _called(sample, gene, start=1000 + 3000 * index)
    out.hits += list(hits)
    return out


def _rows(ws):
    return {r[0]: r[1] for r in ws.iter_rows(max_col=2, values_only=True) if r[0]}


def _write(tmp_path, result):
    path = excel.write_genome_workbook(result, tmp_path / f"{result.sample}.xlsx",
                                       excel.RunInfo(), databases=("ncbi", "protein"))
    return load_workbook(path)


def test_the_genome_summary_names_the_agent_a_marker_threatens(tmp_path):
    book = _write(tmp_path, _genome("g", "Enterococcus faecium", "cfr"))
    assert _rows(book["Summary"])["Alert: Linezolid (tedizolid)"].startswith("marker found: cfr")


def test_an_escalation_marker_is_shown_too(tmp_path):
    book = _write(tmp_path, _genome("g", "Staphylococcus aureus", "mecA"))
    assert _rows(book["Summary"])["Alert: MRSA"].startswith("marker found: mecA")


def test_a_genome_with_nothing_to_flag_says_what_it_did_not_assess(tmp_path):
    """Silence reads as all clear. A drug that was not fully assessed for this
    species must be named, so the absence of an alert is never read as 'none'."""
    book = _write(tmp_path, _genome("g", "Escherichia coli", "blaTEM-1"))
    rows = _rows(book["Summary"])
    assert not [key for key in rows if key.startswith("Alert: ")]
    assert "Meropenem-vaborbactam" in rows["Not fully assessed"]
    assert "not a susceptibility result" in rows["Not fully assessed"]


def test_the_block_never_claims_resistance(tmp_path):
    book = _write(tmp_path, _genome("g", "Enterococcus faecium", "cfr", "vanA"))
    text = " ".join(str(v) for v in _rows(book["Summary"]).values())
    assert "resistant" not in text.lower()


def test_a_gene_below_the_confident_call_bar_raises_nothing(tmp_path):
    """The flags rest on the counted calls, so a fragment cannot raise one."""
    result = _genome("g", "Enterococcus faecium")
    result.hits += _called("g", "cfr", coverage=30.0, resolution="PARTIAL")
    assert reserve.fired(result, excel.counted_hits(result)) == []


def test_counted_hits_holds_the_calls_the_summary_counts():
    result = _genome("g", "Enterococcus faecium", "cfr", "vanA")
    assert {h.gene for h in excel.counted_hits(result) if h.primary} == {"cfr", "vanA"}


def test_a_mutation_reaches_the_block_as_a_check(tmp_path):
    mutation = _hit("g", "protein", "mprF", start=9000, end=11600, method="POINTX",
                    resolution="POINT", drug_class="LIPOPEPTIDE",
                    mutation=MutationDetail(symbol="mprF_L431F", call_type="substitution",
                                            protein_change="L431F"))
    mutation.subclass = "DAPTOMYCIN"
    result = _genome("g", "Staphylococcus aureus", organism="Staphylococcus_aureus",
                     hits=[mutation])
    assert _rows(_write(tmp_path, result)["Summary"])["Alert: Daptomycin"].startswith(
        "marker found, to confirm: mprF_L431F")


# ---------------------------------------------------------------- the cumulative sheet
import test_excel_matrix as matrix  # noqa: E402  (the genome fixtures live there)

KLEB = {"gapA": "2", "infB": "1", "mdh": "1", "pgi": "1",
        "phoE": "9", "rpoB": "4", "tonB": "12"}


def _hs11286(**kw):
    return matrix._genome("HS11286", "Klebsiella pneumoniae", "klebsiella", KLEB, "11",
                          organism="Klebsiella_pneumoniae", **kw)


def _proteus():
    return matrix._genome("PM", "Proteus mirabilis", "-", {}, "-")


def test_every_agent_has_a_column_and_fires_only_where_it_should():
    titles, rows = excel.cumulative_summary_rows(
        [matrix._usa300(genes=("mecA", "fosB")), _hs11286(genes=("blaKPC-2", "fosA"))])
    assert rows[0][titles.index("Alert: MRSA")] == "mecA"
    assert rows[0][titles.index("Alert: Fosfomycin (IV)")] == ""      # fosB is chromosomal
    assert rows[1][titles.index("Alert: Fosfomycin (IV)")] == ""      # and so is bare fosA
    assert rows[1][titles.index("Alert: Carbapenemase")] == "blaKPC-2"
    assert rows[1][titles.index("Alert: MRSA")] == ""


def test_a_not_assessed_cell_says_so_rather_than_being_blank():
    titles, rows = excel.cumulative_summary_rows([_proteus()])
    assert rows[0][titles.index("Alert: Cefiderocol")] == "not assessed"
    # Daptomycin is not used against a Proteus, so its column says nothing at all.
    assert rows[0][titles.index("Alert: Daptomycin")] == ""
    assert rows[0][titles.index("Alert: MRSA")] == ""


def test_the_flag_columns_sit_left_of_the_genes():
    titles, _ = excel.cumulative_summary_rows([_hs11286(genes=("blaKPC-2",))])
    assert titles.index("Alert: Carbapenemase") < titles.index("blaKPC-2")


def test_a_flag_cell_is_coloured_and_carries_its_reason(tmp_path):
    path = excel.write_cumulative_workbook([matrix._usa300(genes=("mecA",))],
                                           tmp_path / "c.xlsx")
    sheet = load_workbook(path)["Summary"]
    cell = sheet.cell(row=2, column=[c.value for c in sheet[1]].index("Alert: MRSA") + 1)
    assert cell.fill.fgColor.rgb.endswith(excel.MISSING_FILL)
    assert "methicillin" in cell.comment.text


def test_a_not_assessed_cell_is_greyed_and_explains_itself(tmp_path):
    path = excel.write_cumulative_workbook([_proteus()], tmp_path / "c.xlsx")
    sheet = load_workbook(path)["Summary"]
    cell = sheet.cell(row=2, column=[c.value for c in sheet[1]].index("Alert: Cefiderocol") + 1)
    assert cell.font.color.rgb.endswith("808080")
    assert "would not mean" in cell.comment.text


# ---------------------------------------------------------------- the run log
def test_the_log_names_the_agent_and_its_determinant(caplog):
    from hydra_win import core
    with caplog.at_level("INFO", logger="hydra"):
        text = core.log_reserve_alerts(matrix._usa300(genes=("mecA",)))
    assert text == "MRSA (mecA)"
    assert "USA300: Reserve alerts: MRSA (mecA)" in caplog.text


def test_a_genome_with_nothing_to_flag_logs_nothing(caplog):
    from hydra_win import core
    with caplog.at_level("INFO", logger="hydra"):
        assert core.log_reserve_alerts(matrix._ec958(genes=("blaTEM-1",))) == ""
    assert "Reserve alerts" not in caplog.text


def test_an_alert_does_not_collide_with_the_score_of_the_same_name(tmp_path):
    """The 0-3 score has a row called Carbapenemase and so would the alert. A
    dict of the Summary keeps the last row, so the alert vanished -- which is
    how tools/ci.py came to assert something it could never see."""
    result = _genome("g", "Klebsiella pneumoniae", organism="Klebsiella_pneumoniae")
    result.hits += _called("g", "blaKPC-2", start=1000, drug_class="BETA-LACTAM",
                           subclass="CARBAPENEM")
    result.scores["has_carbapenemase"] = "yes"
    rows = _rows(_write(tmp_path, result)["Summary"])
    assert rows["Alert: Carbapenemase"].startswith("marker found: blaKPC-2")
    assert rows["Carbapenemase"] == "yes"
