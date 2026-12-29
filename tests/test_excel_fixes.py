"""The workbook bugs fixed in 1.5.1, on synthetic results (no BLAST, no databases)."""

from __future__ import annotations

import zipfile
from xml.etree import ElementTree

import pytest
from openpyxl import load_workbook

from hydra_amr.records import (CONTIG_END_RESOLUTION, MutationDetail, SampleResult, SpeciesCall,
                               TypingResult)
from hydra_amr.typing.organisms import registry as organisms
from hydra_win import calls, core, excel
from test_excel import _hit, _result, _table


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
    assert calls.rule_text(core.Settings(min_identity=85.0).bar()).startswith(
        calls.AMR_RULE_TEXT)


# ---- B121, B95: one typing column per organism --------------------------------
def _typed(name, species, key, **typed):
    """A genome with these calls (scheme=call) from the organism module *key*."""
    genus, _, rest = species.partition(" ")
    result = SampleResult(sample=name, inputs=[f"{name}.fasta"])
    result.species = SpeciesCall(name=species, genus=genus, species=rest)
    result.typing = organisms.relabel([TypingResult(scheme=s, call=c) for s, c in typed.items()],
                                      organism=species, key=key)
    return result


def _mixed():
    return [_typed("GBS1", "Streptococcus agalactiae", "sagalactiae", cps="III"),
            _typed("HI1", "Haemophilus influenzae", "hinfluenzae", mlst="103"),
            _typed("NM1", "Neisseria meningitidis", "nmeningitidis", cps="B", mlst="11")]


def test_no_organisms_call_is_under_another_organisms_heading(tmp_path):
    wb = _cumulative(tmp_path, *_mixed())
    rows = {r["Assembly"]: r for r in _table(wb["Summary"])}
    # "organism: scheme" columns only -- the Reserve alert block shares the shape.
    typed = {name: {title: value for title, value in row.items()
                    if ": " in title and value and not title.startswith("Alert: ")}
             for name, row in rows.items()}
    assert {name: sorted(v.values()) for name, v in typed.items()} == {
        "GBS1": ["III"], "HI1": ["103"], "NM1": ["11", "B"]}
    for name, organism in (("GBS1", "Streptococcus agalactiae"),
                           ("HI1", "Haemophilus influenzae"), ("NM1", "Neisseria meningitidis")):
        assert all(title.startswith(organism + ": ") for title in typed[name]), typed[name]


def test_the_typing_matrix_keeps_the_organisms_apart(tmp_path):
    ws = _cumulative(tmp_path, *_mixed())["Typing_matrix"]
    bands = [c.value for c in ws[1]][4:]
    assert bands == ["Haemophilus influenzae", "Neisseria meningitidis",
                     "Neisseria meningitidis", "Streptococcus agalactiae"]
    cells = {ws.cell(row=r, column=1).value: [ws.cell(row=r, column=c).value or ""
                                              for c in range(5, 9)] for r in range(3, 6)}
    assert cells == {"GBS1": ["", "", "", "III"], "HI1": ["103", "", "", ""],
                     "NM1": ["", "B", "11", ""]}


def test_a_group_c_or_g_emm_type_does_not_name_the_column_of_the_others():
    pyogenes = "Streptococcus pyogenes"
    results = [_typed("A", pyogenes, "spyogenes", emm="stG485.0"),
               _typed("B", pyogenes, "spyogenes", emm="emm1.0")]
    assert "group C/G" in results[0].typing[0].heading
    titles, _ = excel.cumulative_summary_rows(results)
    [title] = [t for t in titles if t.startswith(pyogenes)]
    assert "group C/G" not in title and "emm" in title


# ---- B97, B123, B130: why a genome has no organism typing ----------------------
def _untyped(name, warning, species="Staphylococcus aureus"):
    result = _typed(name, species, "")
    result.warnings = [warning] if warning else []
    return result


SKIPPED = "Staphylococcus aureus typing skipped: its database is not installed."
FAILED = "Staphylococcus aureus typing failed: blastn exited with status 3"


@pytest.mark.parametrize("warning, species, reason", [
    (SKIPPED, "Staphylococcus aureus", "data not installed"),
    (FAILED, "Staphylococcus aureus", "typing failed (see Warnings)"),
    ("", "Klebsiella pneumoniae", "no module for this species")])
def test_every_sheet_gives_the_same_reason_for_missing_typing(tmp_path, warning, species, reason):
    typed = _typed("SA1", "Staphylococcus aureus", "saureus", spa="t008")
    untyped = _untyped("X2", warning, species)
    assert excel.headline(untyped)["typing"] == reason
    summary = _summary(_genome(tmp_path, untyped))
    assert summary["Organism typing"] == reason
    assert summary["Lineage / serotype typing"] == (reason if warning else
                                                    "no scheme applies to this species")
    wb = _cumulative(tmp_path, typed, untyped)
    assert _table(wb["Summary"])[1]["Organism typing (headline)"] == reason
    ws = wb["Typing_matrix"]
    assert ws["D4"].value == reason
    spa = ws["E4"]
    if warning:                             # a module applies: its cells are not left blank
        assert spa.value == "not determined"
        assert spa.fill.fgColor.rgb.endswith(excel.MISSING_FILL)
    else:
        assert not spa.value and spa.fill.fill_type is None


# ---- B94: the note of an empty Typing_matrix ------------------------------------
def test_the_note_of_an_empty_typing_matrix_overwrites_no_genome(tmp_path):
    results = [_untyped(name, "", "Pseudomonas aeruginosa") for name in ("PA1", "PA2", "PA3")]
    ws = _cumulative(tmp_path, *results)["Typing_matrix"]
    column = [c.value for c in ws["A"]]
    assert column[2:5] == ["PA1", "PA2", "PA3"]
    assert "No typing scheme applied to any assembly in this run." in column[5:]


# ---- B89: evidence longer than Excel's tallest row -------------------------------
def test_long_evidence_fits_in_a_row_excel_can_show(tmp_path):
    result = _typed("SE1", "Salmonella enterica", "salmonella", serovar="Enteritidis",
                    spi="SPI-1, SPI-2")
    serovar, spi = result.typing
    serovar.alleles = {"O": "9", "H1": "g,m"}
    typing = _genome(tmp_path, result)["Typing"]
    assert typing.column_dimensions["G"].width == 60
    spi.alleles = {f"SPI-{n}": "complete: 100% of SPI-1_1_Salmonella-Typhimurium-LT2_NC_003197 at "
                               "99.2% identity, NODE_1_length_478543_cov_38:102345-141234"
                   for n in range(1, 16)}
    spi.alleles.update({f"SGI{n}": "absent: no hit above 85% identity" for n in range(1, 6)})
    spi.alleles["interpretation"] = "word " * 60
    typing = _genome(tmp_path, result)["Typing"]
    [row] = [r for r in typing.iter_rows(min_row=5) if r[3].value == "SPI-1, SPI-2"]
    assert excel._lines(row[6].value, 60) > 40
    assert excel._lines(row[6].value, int(typing.column_dimensions["G"].width)) <= 27
    assert {cell.alignment.vertical for cell in row} == {"top"}      # beside its first line
    assert row[6].alignment.wrap_text and not row[3].alignment.wrap_text


# ---- B87: one call's identity and coverage, side by side --------------------------
def test_the_pivots_identity_and_coverage_come_from_the_same_call(tmp_path):
    result = _result("g", kpc=False)
    place = dict(contig="contig_9", start=1, end=611, drug_class="AMINOGLYCOSIDE")
    result.hits += [
        _hit("g", "protein", "aadA1", coverage=76.89, method="PARTIALX", resolution="PARTIAL",
             **place),
        _hit("g", "ncbi", "aadA1", coverage=77.0, resolution="PARTIAL", primary=False, **place),
        _hit("g", "megares", "AADA1", identity=99.35, coverage=90.5, primary=False, **place)]
    ws = _genome(tmp_path, result)["Pivot"]
    row = {r["Gene"]: r for r in _table(ws, header_row=5)}["aadA1"]
    assert "99.3% identity, 90.5% coverage" in row["Confident call"]
    assert (row["Best identity (%)"], row["Coverage (%)"]) == (99.35, 90.5)
    for cell in ws[5]:
        assert bool(cell.comment) == (cell.value in ("Best identity (%)", "Coverage (%)"))


# ---- B96: the resistance above a gene in Mutations_matrix --------------------------
def _mutation(name, gene, change, resistance, *, call_type="substitution", start=9000):
    cut = call_type == "contig_end"
    return _hit(name, "protein", gene, start=start, end=start + 140, method="POINTX",
                resolution=CONTIG_END_RESOLUTION if cut else "POINT", drug_class="",
                mutation=MutationDetail(
                    symbol=f"{gene} (contig end)" if cut else f"{gene}_{change}",
                    call_type=call_type, type_label=call_type, protein_change=change,
                    resistance=resistance))


NOT_ESTABLISHED = "loss of function not established: the gene is cut by a contig end"


def _mutated(name, *hits):
    result = _result(name)
    result.hits = list(hits)
    return result


def test_the_header_of_a_gene_covers_every_genomes_calls(tmp_path):
    wb = _cumulative(
        tmp_path,
        _mutated("A", _mutation("A", "mgrB", "", NOT_ESTABLISHED, call_type="contig_end"),
                 _mutation("A", "nfxB", "A38G", "quinolone resistance"),
                 _mutation("A", "ompK35", "", NOT_ESTABLISHED, call_type="contig_end")),
        _mutated("B", _mutation("B", "mgrB", "Q30*", "colistin resistance; loss of function",
                                call_type="disruption_stop"),
                 _mutation("B", "nfxB", "R42H", "colistin resistance")))
    ws = wb["Mutations_matrix"]
    above = {ws.cell(row=3, column=c).value: ws.cell(row=2, column=c).value for c in (5, 6, 7)}
    assert above == {"mgrB": "colistin resistance; loss of function",
                     "nfxB": "colistin resistance\nquinolone resistance",
                     "ompK35": NOT_ESTABLISHED}
    assert ws.row_dimensions[2].height >= 15 * excel._lines(NOT_ESTABLISHED, 17)


# ---- B98, B113, B124: genes the matrices leave out are listed with the reason ------
def test_every_gene_left_out_of_a_matrix_is_on_the_to_check_sheet(tmp_path):
    first, second = _result("g1"), _result("g2")
    first.hits += [
        _hit("g1", "protein", "merA", start=80000, end=81100, coverage=70.0, drug_class="MERCURY",
             element_type="STRESS", method="PARTIALX", resolution="PARTIAL"),
        _virulence("g1", coverage=65.0, resolution="PARTIAL"), _replicon("g1", identity=93.0)]
    wb = _cumulative(tmp_path, first, second)
    listed = {(r["Assembly"], r["Category"], r["Gene"]): r["Confident call"]
              for r in _table(wb["AMR_to_check"])}
    assert listed == {
        ("g1", "Stress", "merA"): "check: partial: 70% of the reference gene",
        ("g1", "Virulence", "iucA"): "check: partial: 65% of the reference gene",
        ("g1", "Plasmid", "IncX3_1"): "check: 93% identity, below the 95% PlasmidFinder applies"}
    for sheet, gene in (("AMR_matrix", "merA"), ("Virulence_matrix", "iucA"),
                        ("Plasmids_matrix", "IncX3_1")):
        assert gene not in [c.value for c in wb[sheet][2]]           # still not counted


# ---- B90: a name that starts with '=' is text ---------------------------------------
def test_a_name_that_starts_with_an_equals_sign_is_no_formula(tmp_path):
    result = _result("=1+2")
    for hit in result.hits:
        hit.sequence = "=contig_1"
    for wb in (_genome(tmp_path, result), _cumulative(tmp_path, result, _result("g2"))):
        assert not [(ws.title, cell.coordinate) for ws in wb for row in ws.iter_rows()
                    for cell in row if cell.data_type == "f"]
        assert _table(wb["All_hits"])[0]["Contig"] == "=contig_1"
        assert "=1+2" in [c.value for row in wb["Summary"].iter_rows() for c in row]


# ---- B88: the caveat in a Pivot cell can be read --------------------------------------
def test_a_pivot_caveat_is_not_shrunk(tmp_path):
    hits = [_mutation("g", "gyrA", "S83I", "quinolone resistance")]
    ws = _genome(tmp_path, _mutated("g", *hits))["Pivot"]
    assert ws["E6"].value == "S83I" and ws["E6"].alignment.shrink_to_fit
    assert ws.column_dimensions["E"].width == 7
    hits.append(_mutation("g", "mgrB", "", NOT_ESTABLISHED, call_type="contig_end", start=100))
    ws = _genome(tmp_path, _mutated("g", *hits))["Pivot"]
    [cell] = [c for c in ws["E"] if c.value == "cut by contig end - not assessed"]
    assert cell.alignment.wrap_text and not cell.alignment.shrink_to_fit
    assert ws.column_dimensions["E"].width >= 17


# ---- B92: a note's box holds its text ----------------------------------------------------
def test_the_box_of_a_note_is_as_large_as_its_text(tmp_path):
    result = _mutated("g", _mutation("g", "mgrB", "", NOT_ESTABLISHED, call_type="contig_end"))
    path = excel.write_genome_workbook(result, tmp_path / "g.xlsx", databases=("protein",))
    with zipfile.ZipFile(path) as book:
        boxes = "".join(book.read(name).decode() for name in book.namelist() if "vml" in name)
    assert "width:320px" in boxes and "height:79px" not in boxes
    short, long = excel._note("ncbi: blaKPC-2"), excel._note("word " * 60 + "\nend")
    assert short.height < 79 < 16 * 7 < long.height


# ---- B91: the verdicts and the legend of the Pivot fit their cells ------------------------
def test_the_pivots_verdicts_and_legend_fit(tmp_path):
    ws = _genome(tmp_path, _result("g"))["Pivot"]
    assert ws.column_dimensions["D"].width >= len(calls.NOT_COUNTED) + 2
    assert all(ws.cell(row=r, column=4).alignment.wrap_text for r in range(6, ws.max_row + 1))
    legend = {c.value: c for c in ws[3][3:] if c.value and "=" not in c.value}
    assert set(legend) == {band for _, _, band in excel.IDENTITY_BANDS} | {"mutation"}
    assert all(c.alignment.shrink_to_fit for c in legend.values())


# ---- B101, B129: stress genes have a column of their own -----------------------------------
def test_stress_genes_are_not_among_the_amr_genes(tmp_path):
    result = _result("g1")
    result.hits.append(_hit("g1", "protein", "merA", start=80000, end=81600, method="EXACTX",
                            element_type="STRESS", drug_class="MERCURY"))
    sheet = _cumulative(tmp_path, result, _result("g2"))["Summary"]
    row = _table(sheet)[0]
    assert row["AMR genes (distinct, n)"] == 2 and row["Stress genes (biocide/metal/heat) (distinct, n)"] == 1
    assert row["merA"] == 100.0 and row["blaKPC-2"] == 100.0
    # Each gene column says which category it belongs to, so merA cannot be read
    # as one of the two AMR genes.
    header = {cell.value: cell for cell in sheet[1]}
    assert header["merA"].comment.text.startswith("Stress")
    assert header["blaKPC-2"].comment.text.startswith("AMR")
    assert row["gyrA"].startswith("S83I")


# ---- B100: the colour of a cell with several kinds of call ------------------------------------
def test_a_real_change_decides_the_colour_of_a_matrix_cell(tmp_path):
    kinds = [("contig_end", excel.CONTIG_END_COLOUR), ("divergent", excel.DIVERGENT_COLOUR),
             ("substitution", excel.MUTATION_COLOUR), ("disruption_stop", excel.DISRUPTION_COLOUR)]
    # Every pair: a set of colours has no fixed order, so one pair could be right by chance.
    for i, (weaker, _) in enumerate(kinds):
        for stronger, colour in kinds[i + 1:]:
            result = _mutated("g", _mutation("g", "ompK36", "D135DGD", "x", call_type=weaker),
                              _mutation("g", "ompK36", "D135DGD", "x", call_type=stronger))
            cell = _cumulative(tmp_path, result)["Mutations_matrix"]["E4"]
            assert cell.fill.fgColor.rgb.endswith(colour), (weaker, stronger)


# ---- B99: struck through, as the legend of the sheet says ----------------------------------------
def test_a_contig_end_cell_of_the_mutation_matrix_is_struck_through(tmp_path):
    result = _mutated("g", _mutation("g", "mgrB", "", NOT_ESTABLISHED, call_type="contig_end"),
                      _mutation("g", "gyrA", "S83I", "quinolone resistance"))
    ws = _cumulative(tmp_path, result)["Mutations_matrix"]
    cells = {ws.cell(row=3, column=c).value: ws.cell(row=4, column=c) for c in (5, 6)}
    assert "grey and struck through" in ws["A2"].value
    assert cells["mgrB"].font.strike and not cells["gyrA"].font.strike


# ---- B163: where a weak hit of another catalogue is, and why it is weak ----------------------------
def test_the_rule_says_where_a_weak_hit_of_another_catalogue_is(tmp_path):
    result = _result("g")
    result.hits.append(_hit("g", "ncbi", "blaNDM-1", start=70000, end=70813, identity=82.0))
    wb = _genome(tmp_path, result)
    summary = _summary(wb)
    lists = [excel.TO_CHECK_TITLE, excel.OTHER_TITLE]
    assert not any("blaNDM-1" in summary[f"{title} (names)"] for title in lists)
    for settings in (core.Settings(), core.Settings(gene_identity=95.0)):
        assert "AMR_to_check sheet" in calls.rule_text(settings.bar())
    assert "sheet alone" not in calls.rule_text(core.Settings(count_other=True).bar())
    row = {r["Gene"]: r for r in _table(wb["AMR_to_check"])}["blaNDM-1"]
    assert row["Confident call"] == (f"{calls.NOT_COUNTED}; 82% identity: a related gene, "
                                     "not necessarily this one")


# ---- B164: the remedy for missing typing data is one HYDRA-Win has -----------------------------------
ADVICE = "open Databases… and use Retry download or Import from folder"


@pytest.mark.parametrize("engine, shown", [
    ("cap reference data missing; run 'hydra db download hinfluenzae'",
     f"cap reference data missing; {ADVICE}"),
    ("MLST data missing; run 'hydra db download typing-hinfluenzae', or install Hydra's pubmlst "
     "database so the loci are typed once",
     f"MLST data missing; {ADVICE}, or install Hydra's pubmlst database so the loci are typed once"),
    ("the Ridom spa repeat and type files are not installed; run the saureus fetch step",
     f"the Ridom spa repeat and type files are not installed; {ADVICE}"),
    (r"the S. aureus marker panel is not installed at C:\Users\Jo (lab)\db\markers.fna; run the "
     "saureus fetch step", f"the S. aureus marker panel is not installed; {ADVICE}"),
    ("ecoli typing: the ShigEiFinder set is not installed (/home/x/db/ecoli/genes.fasta); run the "
     "module's fetch() or 'hydra db download typing-ecoli'",
     f"ecoli typing: the ShigEiFinder set is not installed; {ADVICE}"),
    ("the CDC target set is not installed under D:/db/sagalactiae, so the islands are detected but "
     "not named; run the module's fetch() first",
     f"the CDC target set is not installed, so the islands are detected but not named; {ADVICE}"),
    ("Install the pubmlst database (hydra db download pubmlst) so the seven loci are typed once",
     f"Install the pubmlst database ({ADVICE}) so the seven loci are typed once"),
    ("Staphylococcus aureus typing skipped: its database is not installed. Install it with:  "
     "hydra db download typing-saureus", "Staphylococcus aureus typing skipped: its database is "
     f"not installed. To install it, {ADVICE}"),
    ("spa types are read at contig_1/2; run lengths are kept",
     "spa types are read at contig_1/2; run lengths are kept"), ("", "")])
def test_the_advice_of_the_engine_becomes_the_apps(engine, shown):
    assert excel.app_advice(engine) == shown


def test_no_sheet_names_a_command_hydra_win_has_not_got(tmp_path):
    result = _typed("SA1", "Staphylococcus aureus", "saureus", spa="not determined")
    result.typing[0].note = "the spa files are not installed; run the saureus fetch step"
    result.warnings = ["Staphylococcus aureus typing skipped: its database is not installed. "
                       "Install it with:  hydra db download typing-saureus"]
    genome, cumulative = _genome(tmp_path, result), _cumulative(tmp_path, result, _result("g2"))
    assert ADVICE in _summary(genome)["Warnings"]
    assert ADVICE in _table(cumulative["Summary"])[0]["Warnings"]
    typing = _table(genome["Typing"], header_row=excel.TYPING_HEADER_ROW)[-1]
    assert typing["Caveats, limits and what could not be determined"].endswith(ADVICE)
    [note] = [c.comment.text for row in cumulative["Typing_matrix"].iter_rows() for c in row
              if c.comment]
    assert note.endswith(ADVICE)


# ---- B170: long drug classes and replicon names above the matrices --------------------------------------
def test_a_long_drug_class_is_shown_in_full(tmp_path):
    result, plain = _result("g1"), _result("g2")
    ws = _cumulative(tmp_path, plain)["AMR_matrix"]
    assert ws.row_dimensions[1].height == ws.row_dimensions[2].height == 110       # as before
    classes = {"erm(B)": "LINCOSAMIDE/MACROLIDE/STREPTOGRAMIN",
               "cfr": "LINCOSAMIDE/OXAZOLIDINONE/PHENICOL/PLEUROMUTILIN/STREPTOGRAMIN"}
    for start, (gene, drug_class) in enumerate(classes.items(), start=60):
        result.hits.append(_hit("g1", "protein", gene, start=start * 1000, end=start * 1000 + 700,
                                method="EXACTX", drug_class=drug_class))
    ws = _cumulative(tmp_path, result, plain)["AMR_matrix"]
    header = {c.value: c.column_letter for c in ws[2]}
    height = ws.row_dimensions[1].height
    assert 110 < height <= 200                       # a frozen row must leave room for the data
    for gene, drug_class in classes.items():
        cell = ws[f"{header[gene]}1"]
        assert cell.value == drug_class and cell.alignment.text_rotation == 90
        lines = -(-6.5 * len(drug_class) // height)
        assert cell.alignment.wrap_text
        assert ws.column_dimensions[header[gene]].width >= 2.7 * lines
    assert ws.column_dimensions[header["blaSHV-11"]].width == 5.5


# ---- B168: which folder an assembly came from ----------------------------------------------------------------
def test_both_workbooks_give_the_full_path_of_each_assembly(tmp_path):
    results = []
    for name in ("S1", "S10"):
        result = _result(name)
        result.inputs = [str(tmp_path / name / "contigs.fasta")]
        results.append(result)
        assert _summary(_genome(tmp_path, result))["Input file"] == result.inputs[0]
    rows = _table(_cumulative(tmp_path, *results)["Summary"])
    assert {r["Assembly"]: r["Input file"] for r in rows} == {r.sample: r.inputs[0]
                                                              for r in results}


# ---- each virulence call is judged by the cut-off of its own database ------------------------------------
def _hits_at(database, element_type, places, **kw):
    """One hit of *database* at every (identity, coverage), each on a locus of its own."""
    return [_hit("g", database, f"{database}-{identity:g}-{coverage:g}", start=2000 * i + 1,
                 end=2000 * i + 900, contig=database, identity=identity, coverage=coverage,
                 element_type=element_type, drug_class="",
                 method="BLASTX" if database == "protein" else "BLASTN",
                 resolution="COMPLETE" if coverage >= 90 else "PARTIAL")
            for i, (identity, coverage) in enumerate(places)]


@pytest.mark.parametrize("settings, counted", [
    (dict(per_database={"vfdb": (98.0, None)}), {"protein", "ecoli_vf", "ncbi"}),
    (dict(per_database={"vfdb": (None, 98.0)}), {"protein", "ecoli_vf", "ncbi"}),
    (dict(per_database={"ecoli_vf": (98.0, None)}), {"protein", "vfdb", "ncbi"}),
    # A cut-off for every nucleotide database is not one for the protein search.
    (dict(min_identity=98.0), {"protein"}), (dict(min_coverage=98.0), {"protein"}),
    (dict(gene_identity=98.0), set())])
def test_a_cutoff_applies_to_the_calls_of_its_own_database_only(settings, counted):
    result = _result("g")
    result.hits = [hit for database in ("protein", "vfdb", "ecoli_vf", "ncbi")
                   for hit in _hits_at(database, "VIRULENCE", [(96.0, 96.0)])]
    result.hydra_win_bar = core.Settings(**settings).bar()
    ok, check, labels = excel.category_rows(result, excel.VIRULENCE)
    assert {hit.database for hit in ok} == counted
    assert {hit.database for hit in check} == {"protein", "vfdb", "ecoli_vf", "ncbi"} - counted


def test_a_cutoff_for_ecoli_vf_alone_counts():
    settings = core.Settings(per_database={"ecoli_vf": (70.0, 50.0)})
    [found] = _hits_at("ecoli_vf", "VIRULENCE", [(75.0, 55.0)])
    assert _counted(excel.VIRULENCE, settings, found)
    [other] = _hits_at("vfdb", "VIRULENCE", [(75.0, 55.0)])
    assert not _counted(excel.VIRULENCE, settings, other)


def test_the_reason_names_the_cutoff_the_call_was_held_to():
    result = _result("g")
    shared = dict(start=1, end=900, element_type="VIRULENCE", drug_class="")
    result.hits = [_hit("g", "vfdb", "fepD", identity=79.0, **shared),
                   _hit("g", "ecoli_vf", "fepD", identity=97.0, primary=False, **shared)]
    result.hydra_win_bar = core.Settings(per_database={"ecoli_vf": (98.0, None)}).bar()
    _, [row], labels = excel.category_rows(result, excel.VIRULENCE)
    assert labels[id(row)] == "check: 79% identity, below the 80% abricate applies"
    result.hydra_win_bar = core.Settings(per_database={"vfdb": (98.0, None)}).bar()
    [row], _, labels = excel.category_rows(result, excel.VIRULENCE)
    assert labels[id(row)] == "confident (ecoli_vf: 97% identity, 100% coverage)"


def test_the_pivots_best_call_is_one_its_category_would_count(tmp_path):
    result = _result("g")
    shared = dict(contig="c1", start=1, end=900, element_type="VIRULENCE", drug_class="")
    result.hits = [_hit("g", "vfdb", "iucA", identity=99.0, coverage=85.0, resolution="PARTIAL",
                        **shared),                          # enough for a virulence gene (80%)
                   _hit("g", "ecoli_vf", "iucA", identity=88.0, coverage=95.0, primary=False,
                        **shared)]

    def best():
        [row] = _table(_genome(tmp_path, result)["Pivot"], header_row=5)
        return row["Best identity (%)"], row["Coverage (%)"]
    assert best() == (99, 85)
    result.hydra_win_bar = core.Settings(per_database={"vfdb": (None, 90.0)}).bar()
    assert best() == (88, 95)


# ---- what counts, over many combinations of database, identity, coverage and setting -----------------------
#: (database, element type, the family's own cut-off) -> (identity, coverage) from which
#: Automatic counts a call that no other database makes. Written out, not read from the code.
AUTOMATIC = {
    ("protein", "AMR", None): (90, 90), ("protein", "AMR", 85.0): (85, 90),
    ("protein", "AMR", 98.0): (98, 90), ("ncbi", "AMR", None): (101, 101),
    ("protein", "STRESS", None): (90, 90), ("megares", "STRESS", None): (101, 101),
    # The protein search itself reports nothing below 90%, or the family's own cut-off.
    ("protein", "VIRULENCE", None): (90, 80), ("protein", "VIRULENCE", 85.0): (85, 80),
    ("vfdb", "VIRULENCE", None): (80, 80),
    ("ecoli_vf", "VIRULENCE", None): (80, 80), ("ncbi", "VIRULENCE", None): (80, 80),
    ("plasmidfinder", "PLASMID", None): (95, 60)}
GRID = [(identity, coverage) for identity in (75.0, 82.0, 88.0, 92.0, 96.0, 99.0)
        for coverage in (55.0, 65.0, 75.0, 85.0, 95.0)]


def _counted_places(settings, groups):
    """{group: the places counted}, for hits of each group at every place of the grid.

    A group is one (database, element type, own cut-off), or two that call the same
    loci, the second always at 92% identity over 85%. As in a run, a hit below the
    search cut-off is not there at all."""
    thresholds = settings.thresholds()
    out = {}
    for group in groups:
        calls_ = group if isinstance(group[0], tuple) else (group,)
        hits = []
        for i, place in enumerate(GRID):
            locus = []
            for (database, element_type, own), (identity, coverage) in zip(calls_,
                                                                          (place, (92.0, 85.0))):
                needed = ((min(own or 90.0, settings.gene_identity or 100.0),
                           settings.resolved("partial_coverage")) if database == "protein" else
                          (settings.cutoff(database, "identity")[0],
                           settings.cutoff(database, "coverage")[0]))
                if identity < needed[0] or coverage < needed[1]:
                    continue
                hit = _hit("g", database, "gene", start=1, end=900, contig=str(i),
                           identity=identity, coverage=coverage, element_type=element_type,
                           method="BLASTX" if database == "protein" else "BLASTN",
                           primary=not locus, resolution="COMPLETE" if
                           coverage >= thresholds.partial_coverage else "PARTIAL")
                hit.rule_identity = own
                locus.append(hit)
            hits += locus
        result = SampleResult(sample="g", hits=hits)
        result.hydra_win_bar = settings.bar()
        cat = {"AMR": excel.AMR, "STRESS": excel.STRESS, "VIRULENCE": excel.VIRULENCE,
               "PLASMID": excel.PLASMID}[calls_[0][1]]
        rows = excel.amr_rows(result) if cat == excel.AMR else excel.category_rows(result, cat)
        out[group] = {GRID[int(hit.sequence)] for hit in rows[0]}
    return out


def test_automatic_counts_what_the_table_says():
    assert _counted_places(core.Settings(), AUTOMATIC) == {
        group: {place for place in GRID if place[0] >= identity and place[1] >= coverage}
        for group, (identity, coverage) in AUTOMATIC.items()}


FIELDS = ("min_identity", "min_coverage", "gene_identity", "gene_coverage",
          *((name, kind) for name in ("vfdb", "ecoli_vf", "plasmidfinder") for kind in (0, 1)))
VALUES = (58.0, 72.0, 84.0, 90.0, 97.0)
GROUPS = [group for group in AUTOMATIC if group[2] is None] + [
    (("vfdb", "VIRULENCE", None), ("ecoli_vf", "VIRULENCE", None)),
    (("ecoli_vf", "VIRULENCE", None), ("protein", "VIRULENCE", None))]


def _settings(chosen):
    plain, own = {}, {}
    for name, value in chosen.items():
        if isinstance(name, tuple):
            own.setdefault(name[0], [None, None])[name[1]] = value
        else:
            plain[name] = value
    return core.Settings(per_database={db: tuple(pair) for db, pair in own.items()}, **plain)


@pytest.fixture(scope="module")
def counted_for():
    known = {}

    def counted(chosen):
        key = frozenset(chosen.items())
        if key not in known:
            known[key] = _counted_places(_settings(chosen), GROUPS)
        return known[key]
    return counted


#: Nothing else set, or one other setting.
OTHERS = [{}, *({name: value} for name in FIELDS for value in (72.0, 90.0, 97.0))]


@pytest.mark.parametrize("name", FIELDS, ids=str)
def test_lowering_a_setting_never_removes_a_call(counted_for, name):
    for other in OTHERS:
        if name in other:
            continue
        steps = [counted_for({**other, name: value}) for value in VALUES]
        for value, lower, higher in zip(VALUES, steps, steps[1:]):
            for group in GROUPS:
                assert higher[group] <= lower[group], (other, name, value, group)
        # Automatic is at least 60% coverage and 80% identity in every search, and 90% in the
        # counting rule: a value below that counts whatever Automatic counts.
        loosest = steps[0 if name == "min_coverage" or name[1] == 1 else 1]
        for group in GROUPS:
            assert counted_for(other)[group] <= loosest[group], (other, name, group)
            if str(name).startswith("gene_"):
                assert counted_for(other)[group] <= steps[2][group], (other, name, group)


@pytest.mark.parametrize("name", [name for name in FIELDS if isinstance(name, tuple)], ids=str)
def test_a_cutoff_for_one_database_changes_no_other_databases_calls(counted_for, name):
    for other in OTHERS:
        for value in VALUES:
            changed, before = counted_for({**other, name: value}), counted_for(other)
            for group in GROUPS:
                if name[0] not in str(group):
                    assert changed[group] == before[group], (other, name, value, group)


# ---- the counting rule states the figures of virulence genes and plasmids ------------------------------------
@pytest.mark.parametrize("settings, virulence, plasmids", [
    ({}, ">= 80% identity over >= 80% of the reference,", ">= 95% identity over >= 60%"),
    (dict(per_database={"vfdb": (98.0, None)}),
     ">= 80% identity over >= 80% of the reference (vfdb: >= 98% identity over >= 80% of the "
     "reference),", ">= 95% identity over >= 60%"),
    (dict(per_database={"plasmidfinder": (80.0, 70.0)}),
     ">= 80% identity over >= 80% of the reference,", ">= 80% identity over >= 70%"),
    (dict(min_identity=85.0), ">= 80% identity over >= 80% of the reference (ncbi, card, "
     "resfinder, argannot, megares, vfdb, ecoli_vf: >= 85% identity over >= 80% of the "
     "reference),", ">= 85% identity over >= 60%"),
    (dict(gene_identity=97.0, gene_coverage=75.0),
     ">= 97% identity over >= 75% of the reference,", ">= 97% identity over >= 60%")])
def test_the_rule_states_what_virulence_genes_and_plasmids_need(tmp_path, settings, virulence,
                                                                plasmids):
    settings = core.Settings(**settings)
    result = _result("g")
    result.hydra_win_bar = settings.bar()
    said = _summary(_genome(tmp_path, result))["Confident call"]
    assert said == calls.rule_text(settings.bar())
    assert f"Virulence genes need {virulence} plasmid replicons {plasmids} of the reference," \
        in said
    assert "an AMR gene counts" in said or "An AMR gene counts" in said


def test_the_figures_of_the_rule_come_from_the_table(monkeypatch):
    monkeypatch.setitem(calls.TOOL_BARS, excel.PLASMID, (71.0, 62.0, "x"))
    assert "plasmid replicons >= 71% identity over >= 62%" in calls.rule_text()


# ---- text that a workbook cannot hold -----------------------------------------------------------------------------
@pytest.mark.parametrize("odd, shown", [
    ("caf\udce9", "caf\ufffd"), ("a\ufffeb", "a\ufffdb"), ("a\x01\x0b\x1fb", "ab")],
    ids=["undecodable", "noncharacter", "control"])
def test_odd_text_anywhere_makes_a_sound_workbook(tmp_path, odd, shown):
    result = _typed(odd, "Staphylococcus aureus", "saureus", spa=odd)
    result.inputs = [str(tmp_path / odd / "contigs.fasta")]
    result.species.evidence = result.mlst.note = result.typing[0].note = odd
    result.mlst.scheme, result.mlst.sequence_type = odd, odd
    result.warnings = [odd]
    result.hits = [
        _hit(odd, "protein", odd, start=1, end=900, contig=odd, method="EXACTX", drug_class=odd),
        _hit(odd, "card", odd + "2", start=1, end=900, contig=odd, primary=False),
        _hit(odd, "vfdb", odd, start=2000, end=2900, contig=odd, element_type="VIRULENCE"),
        _mutation(odd, odd, odd, odd)]
    info = excel.RunInfo(app_version=odd, date=odd, databases=odd, notes=odd,
                         settings={odd: odd}, missing_analyses={odd: odd})
    genome = tmp_path / "genome.xlsx"
    excel.write_genome_workbook(result, genome, info, databases=("protein", "card"))
    cumulative = tmp_path / "cumulative.xlsx"
    excel.write_cumulative_workbook([result, _result("g2")], cumulative, info)
    for path in (genome, cumulative):
        with zipfile.ZipFile(path) as book:
            for name in book.namelist():
                ElementTree.fromstring(book.read(name))             # every part can be read
    assert _summary(load_workbook(genome))["Input file"] == str(tmp_path / shown / "contigs.fasta")
    assert _table(load_workbook(cumulative)["Summary"])[0]["Assembly"] == shown


# ---- the cumulative Summary and Typing_matrix agree on what was not determined --------------------------------------
def test_the_cumulative_summary_leaves_no_failed_typing_blank(tmp_path):
    column = "Staphylococcus aureus: spa type (Ridom)"
    typed = _typed("SA1", "Staphylococcus aureus", "saureus", spa="t008")
    others = [_untyped("SA2", FAILED), _untyped("SA3", SKIPPED),
              _untyped("KP1", "", "Klebsiella pneumoniae")]
    wb = _cumulative(tmp_path, typed, *others)
    shown = {r["Assembly"]: r[column] for r in _table(wb["Summary"])}
    assert shown == {"SA1": "t008", "SA2": "not determined", "SA3": "not determined",
                     "KP1": None}
    ws = wb["Typing_matrix"]
    assert shown == {ws.cell(row=r, column=1).value: ws.cell(row=r, column=5).value or None
                     for r in range(3, 7)}
