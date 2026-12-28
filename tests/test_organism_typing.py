"""Organism typing in the Windows app: licence routes, the workbooks, the table.

No network and no databases: the routes are checked against what each upstream
module declares, and the sheets against synthetic results.
"""

from __future__ import annotations

import pytest
from openpyxl import load_workbook

from hydra_amr.db.manager import DatabaseStore
from hydra_amr.records import MlstCall, SampleResult, SpeciesCall, TypingResult
from hydra_amr.typing.organisms import registry as organisms
from hydra_win import databases, excel, gui


# ------------------------------------------------------------ licence routes
def test_every_upstream_module_has_a_route():
    assert {r.key for r in databases.ORGANISM_ROUTES} == set(organisms.modules())


def test_every_declared_database_is_either_bundled_or_downloaded():
    for route in databases.ORGANISM_ROUTES:
        entry = organisms.get(route.key)
        declared = {db.name for db in entry.databases}
        assert set(route.bundled) | set(route.download) == declared, route.key
        assert not set(route.bundled) & set(route.download), route.key


def test_the_route_follows_what_the_source_states():
    """The owner's policy, applied to each module author's recorded status.

    No licence or terms stated -> shipped in the zip. Expressly restricted ->
    downloaded on the user's own PC.
    """
    exceptions = {("hinfluenzae", "cap"), ("ecoli", "shigeifinder")}
    for route in databases.ORGANISM_ROUTES:
        entry = organisms.get(route.key)
        for db in entry.databases:
            where = "bundled" if db.name in route.bundled else "download"
            if db.redistribution == "restricted":
                assert where == "download", f"{route.key}/{db.name} is restricted"
            elif (route.key, db.name) in exceptions:
                assert where == "download", f"{route.key}/{db.name} is GPL-3.0"
            elif route.bundled:
                assert where == "bundled", f"{route.key}/{db.name} may be shipped"


def test_the_gpl_data_is_never_put_in_an_mit_zip():
    """hicap and ShigEiFinder are GPL-3.0: redistributable, but only as GPL."""
    for key, name in (("hinfluenzae", "cap"), ("ecoli", "shigeifinder")):
        route = databases.ORGANISM_BY_KEY[key]
        assert name in route.download
        assert "GPL" in route.why
        db = next(d for d in organisms.get(key).databases if d.name == name)
        assert "GPL" in db.licence


def test_the_ridom_spa_database_is_downloaded_not_shipped():
    route = databases.ORGANISM_BY_KEY["saureus"]
    assert route.download == ("spa",)
    assert "SpaServer" in route.why
    assert "markers" in route.bundled and "mlst" in route.bundled


def test_the_meningococcus_now_ships_because_its_pubmlst_data_is_pre_2025():
    """The owner's decision: bundle the snapshot so the typing works offline.

    Every meningococcal database is PubMLST nomenclature data, and PubMLST's
    terms let the pre-2025 data an anonymous download returns be redistributed.
    So all of it ships, and nothing is left for a first-launch download.
    """
    route = databases.ORGANISM_BY_KEY["nmeningitidis"]
    entry = organisms.get("nmeningitidis")
    assert route.download == ()
    assert set(route.bundled) == {db.name for db in entry.databases}
    for db in entry.databases:
        assert db.redistribution == "permitted", db.name
        if "pubmlst" in db.source:
            # The claim has to carry its own basis, in the module's own words.
            assert "31 December 2024" in db.licence, db.name
            assert "anonymous" in db.notes.lower(), db.name


def test_the_haemophilus_mlst_ships_and_only_the_gpl_cap_set_is_downloaded():
    route = databases.ORGANISM_BY_KEY["hinfluenzae"]
    assert route.download == ("cap",)
    assert "mlst" in route.bundled
    mlst = next(d for d in organisms.get("hinfluenzae").databases if d.name == "mlst")
    assert mlst.redistribution == "permitted"
    assert "31 December 2024" in mlst.licence


def test_a_capsule_call_that_names_a_type_it_could_not_confirm_is_marked():
    """Decision 1's third wording, carried into the sheet.

    `B` is a clean call; `B (capsule gene disrupted)` is a determined call with
    a lesion, and must read as determined; `B (capsule gene at a contig end,
    expression not assessed)` names a serogroup nothing established, so it is
    neither undetermined nor clean and the cell says so.
    """
    from hydra_amr.typing.organisms import nmeningitidis as nm

    clean = "B"
    disrupted = nm.qualified_call("B", nm.DISRUPTED)
    at_edge = nm.qualified_call("B", nm.AT_CONTIG_END)

    for call in (clean, disrupted, at_edge):
        assert not excel.is_undetermined(call), call
    assert not excel.is_not_assessed(clean)
    # A lesion is a finding, not an absence of one: it must not be struck out.
    assert not excel.is_not_assessed(disrupted)
    assert excel.is_not_assessed(at_edge)
    # And the phrases come from upstream, so the two cannot drift apart.
    assert nm.AT_CONTIG_END in excel.NOT_ASSESSED_CALLS


def test_the_pubmlst_schemes_are_bundled_so_mlst_works_offline():
    assert "pubmlst" in databases.BUNDLED
    assert "pubmlst" not in databases.FIRST_LAUNCH
    route = next(r for r in databases.ROUTES if r.name == "pubmlst")
    assert route.route == "bundled"
    # The reason has to be in the zip's own notice, not only in a commit message.
    assert "31 December 2024" in route.why
    assert "anonymous" in route.why.lower()
    assert "Jolley" in route.why


def test_the_allele_sets_are_shipped_once_not_once_per_module(tmp_path):
    """Three modules would otherwise ship a second copy of a bundled scheme."""
    root = databases.organism_root(DatabaseStore(tmp_path))
    for key, (_scheme, pattern) in (
            (k, organisms.shared_with_pubmlst(k)[0])
            for k in ("nmeningitidis", "hinfluenzae", "salmonella")):
        target = organisms.get(key).root(root) / pattern.replace("*", "")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(">locus_1\nACGT\n")
        (target.parent / "profiles.txt").write_text("ST\tlocus\n1\t1\n")
        shared = databases.shared_pubmlst_copies(key, root)
        assert target in shared, key
        # The profile table is not shared: it carries the clonal complex or the
        # eBurst group, which Hydra's scheme-agnostic MLST call does not.
        assert (target.parent / "profiles.txt") not in shared, key
        route = databases.ORGANISM_BY_KEY[key]
        assert target not in set(databases.organism_bundled_files(route, root)), key

    # S. aureus already shipped no second copy, so it has nothing to drop.
    assert organisms.shared_with_pubmlst("saureus") == ()


def test_no_fetcher_is_ever_given_a_pubmlst_api_key():
    """Anonymous access is the whole basis for redistributing the snapshot.

    Authenticating would return post-2024 data, which the terms forbid us to
    redistribute, so the zip would stop being redistributable the moment a
    credential appeared in any fetcher - not only in an organism module, which
    is why the whole vendored package is read and not just that directory.
    """
    import pathlib

    import hydra_amr

    root = pathlib.Path(hydra_amr.__file__).parent
    checked = 0
    for path in sorted(root.rglob("*.py")):
        text = path.read_text(encoding="utf-8", errors="replace")
        checked += 1
        for forbidden in ("api_key", "apikey", "oauth", "Authorization",
                          "client_secret", "token="):
            assert forbidden not in text, f"{path.relative_to(root)} mentions {forbidden}"
    assert checked > 20, "the vendored package was not actually walked"


def test_every_route_says_what_works_offline():
    for route in databases.ORGANISM_ROUTES:
        assert route.offline
        if route.download:
            assert route.why, f"{route.key} downloads something but gives no reason"


def test_organism_status_names_what_is_missing(tmp_path):
    store = DatabaseStore(tmp_path)
    rows = {row["name"]: row for row in databases.organism_status(store)}
    assert set(rows) == {f"typing-{r.key}" for r in databases.ORGANISM_ROUTES}
    saureus = rows["typing-saureus"]
    assert not saureus["installed"]
    assert "not a negative result" in saureus["impact"]
    assert saureus["route"] == "bundled + first launch"
    # Now give it the part the zip carries.
    root = tmp_path / "organisms" / "saureus"
    (root / "markers").mkdir(parents=True)
    (root / "markers" / "markers.fna").write_text(">x\nACGT\n")
    rows = {row["name"]: row for row in databases.organism_status(store)}
    assert rows["typing-saureus"]["installed"]
    assert rows["typing-saureus"]["missing"] == ["spa", "mlst"]


def test_organism_missing_lists_what_first_launch_must_fetch(tmp_path):
    store = DatabaseStore(tmp_path)
    assert set(databases.organism_missing(store)) == set(organisms.modules())
    root = tmp_path / "organisms"
    for key in ("spyogenes", "sagalactiae", "spneumoniae", "salmonella"):
        entry = organisms.get(key)
        for db in entry.databases:
            for pattern in organisms.DB_LAYOUT[key][db.name]:
                target = root / key / pattern.rstrip("/*")
                if pattern.endswith("/"):
                    target.mkdir(parents=True, exist_ok=True)
                    (target / "data.fna").write_text("x")
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_text("x")
    # Those four carry nothing a licence withholds, so nothing is left to fetch.
    assert set(databases.organism_missing(store)) == {
        "saureus", "hinfluenzae", "nmeningitidis", "ecoli"}


def test_the_zip_only_carries_the_files_its_route_allows(tmp_path):
    root = tmp_path / "organisms"
    entry = organisms.get("saureus")
    for name, files in (("spa", ("sparepeats.fasta", "spatypes.txt")),
                        ("markers", ("markers.fna",)),
                        ("mlst", ("profiles.tsv",))):
        (root / "saureus" / name).mkdir(parents=True)
        for filename in files:
            (root / "saureus" / name / filename).write_text("x")
    (root / "saureus" / "manifest.json").write_text("{}")
    route = databases.ORGANISM_BY_KEY["saureus"]
    keep = {p.name for p in databases.organism_bundled_files(route, root)}
    assert keep == {"markers.fna", "profiles.tsv", "manifest.json"}
    assert "sparepeats.fasta" not in keep, "the Ridom data must not be in the zip"
    assert entry.files_for("spa", root), "but it is still found once downloaded"


def test_a_partly_bundled_module_ships_no_completion_stamp(tmp_path):
    """Its fetch() returns at once on a stamp, so the rest would never arrive."""
    root = tmp_path / "organisms"
    base = root / "hinfluenzae"
    for name in ("ftsI", "bla", "cap", "mlst"):
        (base / name).mkdir(parents=True)
        (base / name / f"{name}.fna").write_text(">x\nACGT\n")
    (base / "version.json").write_text('{"version": "1"}')
    route = databases.ORGANISM_BY_KEY["hinfluenzae"]
    keep = {p.name for p in databases.organism_bundled_files(route, root)}
    assert keep == {"ftsI.fna", "bla.fna"}
    assert "version.json" not in keep
    assert "cap.fna" not in keep and "mlst.fna" not in keep


def test_a_fully_bundled_module_keeps_its_provenance_file(tmp_path):
    root = tmp_path / "organisms"
    base = root / "salmonella"
    for name in ("antigens", "markers", "spi", "mlst"):
        (base / name).mkdir(parents=True)
    (base / "antigens" / "antigens.fna").write_text(">x\nACGT\n")
    (base / "antigens" / "serovars.csv").write_text("x\n")
    (base / "markers" / "markers.fna").write_text(">x\nACGT\n")
    (base / "spi" / "spi.fna").write_text(">x\nACGT\n")
    (base / "mlst" / "profiles.tsv").write_text("ST\n")
    (base / "provenance.json").write_text("{}")
    route = databases.ORGANISM_BY_KEY["salmonella"]
    keep = {p.name for p in databases.organism_bundled_files(route, root)}
    assert "provenance.json" in keep
    assert "serovars.csv" in keep


# ---------------------------------------------------------------- the sheets
def _typed() -> SampleResult:
    result = SampleResult(sample="USA300")
    result.species = SpeciesCall(name="Staphylococcus aureus", genus="Staphylococcus",
                                 species="aureus", confidence="strong", evidence="Mash")
    result.mlst = MlstCall(scheme="saureus", sequence_type="8",
                           alleles={"arcC": "3"}, loci_found=7, loci_total=7)
    result.typing = organisms.relabel([
        TypingResult(scheme="spa", call="t008",
                     lineage="11-19-12-21-17-34-24-34-22-25",
                     alleles={"repeat_succession": "11-19-12-21-17-34-24-34-22-25",
                              "region": "NC_007793.1:128391-128785 (395 bp)"},
                     loci_found=1, loci_total=1,
                     note="spa types are tandem arrays and short-read assemblies "
                          "lose repeats in about 1-15% of isolates"),
        TypingResult(scheme="clonal_complex", call="CC8", lineage="ST8",
                     alleles={"ST": "8", "profile": "3-3-1-1-4-4-3"},
                     loci_found=7, loci_total=7, note="ST8 is the founder of CC8"),
        TypingResult(scheme="agr", call="I", lineage="agr group I",
                     alleles={"agr-I": "100.0% identity"}, loci_found=1, loci_total=1,
                     note="agr group I from the agrB-agrD-agrC' window"),
        TypingResult(scheme="capsule", call="not determined",
                     note="the capsule marker set is not installed"),
    ], organism="Staphylococcus aureus", key="saureus")
    return result


def _table(ws, header_row=1):
    rows = list(ws.iter_rows(min_row=header_row, values_only=True))
    header = rows[0]
    out = []
    for r in rows[1:]:
        if all(v is None for v in r):
            break
        out.append(dict(zip(header, r)))
    return out


def test_the_typing_sheet_carries_the_evidence_and_the_caveats(tmp_path):
    path = excel.write_genome_workbook(_typed(), tmp_path / "USA300.xlsx")
    ws = load_workbook(path)["Typing"]
    assert "spa t008 · CC8 · agr I" in ws.cell(row=1, column=1).value
    assert "never a negative result" in ws.cell(row=2, column=1).value
    rows = _table(ws, header_row=excel.TYPING_HEADER_ROW)
    by_scheme = {r["Scheme / database"]: r for r in rows}
    spa = by_scheme["spa type (Ridom)"]
    assert spa["Type"] == "Organism typing"
    assert spa["Organism"] == "Staphylococcus aureus"
    assert spa["Call"] == "t008"
    assert "repeat_succession = 11-19-12" in spa["Evidence: what the call rests on"]
    assert "NC_007793.1:128391-128785" in spa["Evidence: what the call rests on"]
    assert "tandem arrays" in spa["Caveats, limits and what could not be determined"]
    by_type = {r["Type"]: r for r in rows}
    assert by_type["Species"]["Call"] == "Staphylococcus aureus"
    assert by_type["MLST"]["Call"] == "8"
    assert by_type["MLST"]["Evidence: what the call rests on"] == "profile = arcC(3)"


def test_an_undetermined_call_is_coloured_and_explained(tmp_path):
    path = excel.write_genome_workbook(_typed(), tmp_path / "USA300.xlsx")
    ws = load_workbook(path)["Typing"]
    for row in range(excel.TYPING_HEADER_ROW + 1, ws.max_row + 1):
        if ws.cell(row=row, column=3).value == "Capsule serotype (cap locus)":
            cell = ws.cell(row=row, column=4)
            assert cell.value == "not determined"
            assert cell.fill.start_color.rgb.endswith(excel.MISSING_FILL)
            assert ws.cell(row=row, column=8).value == (
                "the capsule marker set is not installed")
            break
    else:
        pytest.fail("the undetermined call is not in the sheet at all")


def test_the_genome_summary_leads_with_the_headline(tmp_path):
    path = excel.write_genome_workbook(_typed(), tmp_path / "USA300.xlsx")
    ws = load_workbook(path)["Summary"]
    summary = {r[0]: r[1] for r in ws.iter_rows(values_only=True) if r[0]}
    assert summary["Organism typing"] == "spa t008 · CC8 · agr I"
    assert summary["spa type (Ridom)"].startswith("t008")
    assert summary["Capsule serotype (cap locus)"] == "not determined"


def test_the_cumulative_typing_matrix_compares_the_batch(tmp_path):
    other = _typed()
    other.sample = "OTHER"
    other.typing = organisms.relabel(
        [TypingResult(scheme="spa", call="t032", lineage="-")],
        organism="Staphylococcus aureus", key="saureus")
    path = excel.write_cumulative_workbook([_typed(), other],
                                           tmp_path / "Cumulative_results.xlsx")
    wb = load_workbook(path)
    assert "Typing_matrix" in wb.sheetnames
    ws = wb["Typing_matrix"]
    header = [ws.cell(row=2, column=c).value for c in range(1, ws.max_column + 1)]
    assert header[:4] == ["Assembly", "Species", "ST", "Organism typing (headline)"]
    assert "spa type (Ridom)" in header
    column = header.index("spa type (Ridom)") + 1
    calls = {ws.cell(row=r, column=1).value: ws.cell(row=r, column=column).value
             for r in range(3, ws.max_row + 1)}
    assert calls == {"USA300": "t008", "OTHER": "t032"}
    # The organism band above the scheme columns.
    assert ws.cell(row=1, column=column).value == "Staphylococcus aureus"


def test_the_cumulative_summary_carries_the_headline(tmp_path):
    path = excel.write_cumulative_workbook([_typed()],
                                           tmp_path / "Cumulative_results.xlsx")
    rows = _table(load_workbook(path)["Summary"])
    assert rows[0]["Organism typing (headline)"] == "spa t008 · CC8 · agr I"


def test_a_species_no_module_covers_says_so_rather_than_nothing(tmp_path):
    plain = SampleResult(sample="KP")
    plain.species = SpeciesCall(name="Klebsiella pneumoniae", genus="Klebsiella",
                                species="pneumoniae")
    assert excel.typing_headline(plain) == ""
    assert excel.organism_typing_absence(plain) == "no module for this species"
    head = excel.headline(plain)
    assert head["typing"] == "no module for this species"
    path = excel.write_genome_workbook(plain, tmp_path / "KP.xlsx")
    summary = {r[0]: r[1] for r in load_workbook(path)["Summary"].iter_rows(values_only=True)
               if r[0]}
    assert summary["Organism typing"] == "no module for this species"


def test_a_module_that_could_not_run_is_not_read_as_a_negative():
    result = SampleResult(sample="SA")
    result.species = SpeciesCall(name="Staphylococcus aureus")
    result.warnings = ["Staphylococcus aureus typing skipped: its database is not "
                       "installed. Install it with:  hydra db download typing-saureus"]
    assert excel.organism_typing_absence(result) == "data not installed"
    assert excel.headline(result)["typing"] == "data not installed"


# --------------------------------------------------------------- the window
def test_the_window_table_has_a_column_for_the_organism_call():
    ids = [c[0] for c in gui.COLUMNS]
    assert "typing" in ids
    assert ids.index("typing") == ids.index("mlst") + 1
    width = next(c[2] for c in gui.COLUMNS if c[0] == "typing")
    # The table has to fit a 1366-wide laptop screen with every column visible.
    assert sum(c[2] for c in gui.COLUMNS) <= 155, "the table is too wide for a laptop"
    assert width >= len("spa t008 · CC8 · agr I")


# ---- calling logic ------------------------------------------------------------
# These are the first tests to exercise an organism module's decisions rather
# than its packaging. Every module was reviewed and every one asserted at least
# one negative it had not tested; each test below pins one of those down. They
# need no database and no BLAST: the pure call functions take the evidence.
from hydra_amr.typing.organisms import _hinf_nmen_common as common  # noqa: E402


def _salmonella_marker(name, coverage=100.0):
    from hydra_amr.typing.organisms import salmonella

    return salmonella.Evidence(
        name=name, label=name, reference=f"{name}_ref", identity=99.9,
        coverage=coverage, covered_bases=900, contig="c1", start=5000, end=5900,
        strand="+", reference_span="1-900", contig_length=300000, n_hsps=1)


def test_h2_is_not_called_negative_without_its_flanking_control():
    """An empty marker set is not a deletion.

    _marker_state returns "absent" both for a gene searched for and not found
    and for one never searched, so with no markers at all every one of fljB,
    fljA and hin read as absent and the module reported "H2 is genuinely
    negative" - turning ordinary Typhimurium into monophasic 4,[5],12:i:- with
    full confidence. iroB flanks the region and the spec tags it
    h2_locus_flank for exactly this purpose, but nothing consulted it.
    """
    from hydra_amr.typing.organisms import salmonella

    antigens = salmonella.AntigenCalls()

    nothing = salmonella._call_h2_locus(antigens, {})
    assert nothing.call == "not determined"
    assert "neither was invA" in nothing.note

    # The control is invA, the genus marker, and NOT the flanking iroB: in the
    # Spanish monophasic clone the IS26 deletion runs from STM2758 through iroB
    # itself, so requiring iroB reported a genuine monophasic isolate as
    # undetermined. invA sits outside the deletion hot-spot.
    spanish = salmonella._call_h2_locus(
        antigens, {"invA": _salmonella_marker("invA")})
    assert spanish.call == "fljBA-hin absent", "the Spanish clone deletes iroB too"

    st34 = salmonella._call_h2_locus(
        antigens, {"invA": _salmonella_marker("invA"),
                   "iroB": _salmonella_marker("iroB")})
    assert st34.call == "fljBA-hin absent"
    assert "invA, the genus marker, is present" in st34.note

    intact = salmonella._call_h2_locus(
        antigens, {g: _salmonella_marker(g)
                   for g in ("fljB", "fljA", "hin", "iroB", "invA")})
    assert intact.call == "intact"


def test_pbp3_is_not_called_wild_type_over_positions_it_never_read(tmp_path,
                                                                   monkeypatch):
    """"Wild type over every position the scheme uses" must mean it read them.

    screen_proteins keeps one anchor per contig/protein pair, so when the
    recovered ORF differs in length from the reference only that HSP's
    alignment is walked. Nothing checked which reference positions it reached,
    so a genuine stage 3 PBP3 whose alignment stopped before the 512-KTG region
    came out "stage 0, wild type", which _call_beta_lactam turns into BLNAS.
    """
    import types

    from hydra_amr.typing.organisms import hinfluenzae

    residues = ["A"] * 610
    for position, residue in hinfluenzae.PBP3_POSITIONS:
        residues[position - 1] = residue
    reference = "".join(residues)
    (tmp_path / "ftsI").mkdir()
    (tmp_path / "ftsI" / "ftsI.faa").write_text(f">ref\n{reference}\n",
                                                encoding="utf-8")

    def call(protein, query_start, query_end, aligned):
        hit = common.GeneHit(
            gene="ftsI", identity_pct=99.0, coverage_pct=95.0, contig="c1",
            start=1, end=1830, strand="+", query_start=query_start,
            query_end=query_end,
            aligned_query=reference[query_start - 1:query_end] if aligned else "",
            aligned_subject=protein[query_start - 1:query_end] if aligned else "")
        monkeypatch.setattr(hinfluenzae.common, "screen_proteins",
                            lambda *a, **k: [hit])
        monkeypatch.setattr(hinfluenzae.common, "extract_cds", lambda *a, **k:
                            types.SimpleNamespace(protein=protein,
                                                  internal_stops=0,
                                                  truncated_at_contig_end=False))
        return hinfluenzae._call_pbp3(tmp_path / "x.fa", {"c1": "A" * 2000},
                                      tmp_path, tmp_path, 1)

    # Read end to end and identical: a wild-type call is earned.
    whole = call(reference, 1, 610, False)
    assert whole.call == "stage 0, wild type"

    # The alignment stops at residue 300, before every position that matters.
    partial = call(reference[:300], 6, 300, True)
    assert partial.call == "not determined"
    assert "517" in partial.alleles["pbp3_positions_not_examined"]
    assert partial.alleles["essential_substitution"].startswith("not established")

    # And the therapy category must not become BLNAS off the back of it.
    category = hinfluenzae._call_beta_lactam(tmp_path / "x.fa", tmp_path,
                                             tmp_path, 1, partial)
    assert category.call == "not determined"


def test_epec_is_not_called_when_the_shiga_toxin_result_was_not_read():
    """An absent StxTyper database is not an absent toxin.

    A missing database gives the stx scheme call="not determined", which left
    stx_positive False and sent an EHEC down the "eae present, bfpA absent,
    stx absent -> atypical EPEC" branch - the one pathotype defined by not
    producing Shiga toxin.
    """
    from hydra_amr.records import TypingResult
    from hydra_amr.typing.organisms import ecoli

    class _Eae:
        gene, coverage_pct, identity_pct = "eae", 100.0, 99.0

    genes = {"eae": _Eae()}
    shigella = TypingResult(scheme="shigella", call="-")

    def pathotype(stx_call):
        return ecoli._pathotype(genes, TypingResult(scheme="stx", call=stx_call),
                                shigella)

    unread = pathotype("not determined")
    assert unread.call == "not determined"
    assert "could not be read" in unread.lineage

    # A toxin looked for and not found still gives the EPEC call.
    assert pathotype("none detected").call == "atypical EPEC"
    assert pathotype("stx2a").call == "EHEC"


def _sag_marker(name):
    """One intact, full-length hit for a S. agalactiae panel gene."""
    from hydra_amr.typing.organisms import sagalactiae
    from hydra_amr.typing.organisms.strep_common import GeneHit

    spec = {s.name: s for s in sagalactiae.MARKERS}[name]
    return GeneHit(spec=spec, accession="WP_1", contig="c1", start=1, end=1566,
                   identity_pct=100.0, coverage_pct=100.0,
                   ref_len=spec.expect_aa, state="intact", n_hsps=1)


def _sag_cps():
    from hydra_amr.records import TypingResult
    return TypingResult(scheme="c", call="III", lineage="-", alleles={},
                        loci_found=1, loci_total=1, note="")


def test_hvgA_is_not_denied_in_the_report_that_calls_it_intact():
    """The CC17 fields used to contradict the allele row beside them.

    hvgA is this panel's direct CC17 marker, screened against COH1 behind a
    measured identity gap. The CC17 call was made from srr2 alone, and both the
    CC17_marker field and a note stated flatly that hvgA "is not called by this
    module" - text written before the hvgA spec existed. So a report could
    grade hvgA intact at 100% identity over all 522 residues and deny having
    called it, twice, in the same output.
    """
    from hydra_amr.typing.organisms import sagalactiae

    hits = {"hvgA": _sag_marker("hvgA"), "srr2": _sag_marker("srr2")}
    result = sagalactiae._call_markers(hits, {}, _sag_cps())

    assert "intact" in result.alleles["hvgA"]
    assert "hvgA" in result.call
    assert "not called by this module" not in result.alleles["CC17_marker"]
    assert not any("hvgA is not called" in n for n in result.note.split("; ")), \
        "the report must not deny a gene it graded intact"
    assert "hvgA and srr2 are both present" in result.alleles["CC17_marker"]


def test_hvgA_alone_supports_cc17_rather_than_arguing_against_it():
    """hvgA intact with srr2 absent used to read "argues against CC17".

    That is inverted on the one marker that identifies the hypervirulent
    neonatal-meningitis clone: srr2 is the companion adhesin, hvgA is the
    hypervirulence and meningeal-tropism marker itself.
    """
    from hydra_amr.typing.organisms import sagalactiae

    result = sagalactiae._call_markers(
        {"hvgA": _sag_marker("hvgA")}, {}, _sag_cps())

    marker = result.alleles["CC17_marker"]
    assert "argues against CC17" not in marker
    assert "hvgA is the direct CC17 marker" in marker


def test_hvgA_is_still_declared_uncallable_when_it_really_is():
    """The honesty note must survive for the case it was written for."""
    from hydra_amr.typing.organisms import sagalactiae

    result = sagalactiae._call_markers(
        {"srr2": _sag_marker("srr2")}, {"unresolved": ["hvgA"]}, _sag_cps())

    assert any("hvgA is not called" in n for n in result.note.split("; "))
    assert "could not be called" in result.alleles["CC17_marker"]


def _blaZ_fixture():
    """A healthy 281-residue blaZ: ATG, 280 sense codons, TAA. 846 bp."""
    import random

    from hydra_amr.typing.organisms import saureus

    random.seed(7)
    codons = ["GCT", "TTA", "AAA", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT",
              "AAT", "CCA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT", "CAA",
              "ATG", "TGT"]
    gene = "ATG" + "".join(random.choice(codons) for _ in range(280)) + "TAA"
    assert len(gene) == 846
    assert saureus.translate(gene).rstrip("*").find("*") == -1
    return gene, "CCCGGGAAATTT" + gene + "TTTAAACCCGGG"


def _blaZ_hit(reference_blocks, contig_blocks, contig_length):
    from hydra_amr.typing.organisms.saureus import MarkerHit

    return MarkerHit(name="blaZ", reference="ref:1-846", reference_length=846,
                     contig="c1", contig_length=contig_length, strand="+",
                     identity_pct=100.0, coverage_pct=99.9,
                     reference_blocks=reference_blocks,
                     contig_blocks=contig_blocks, n_alignments=1)


def test_a_healthy_gene_clipped_by_the_aligner_is_not_called_frameshifted():
    """_describe_lesion translated the alignment span, not the gene.

    An alignment routinely stops a base or two short of either end of a
    perfectly healthy gene. Translating that span starts off the start codon
    and makes len(gene) % 3 meaningless, so a blaZ identical to the reference
    over all 281 residues was reported "an indel has shifted the frame" - which
    reads as a dead penicillinase, and so as a penicillin-susceptible isolate.
    """
    from hydra_amr.typing.organisms import saureus

    _gene, contig = _blaZ_fixture()
    seqs = {"c1": contig}

    for blocks, span in (((2, 846), (14, 858)),      # one base clipped at 5'
                         ((1, 845), (13, 857)),      # one base clipped at 3'
                         ((1, 846), (13, 858))):     # the whole gene
        hit = _blaZ_hit([blocks], [span], len(contig))
        lesion = saureus._describe_lesion(hit, "blaZ", seqs, 281)
        assert lesion.state == "intact", f"{blocks} was called {lesion.state}"


def test_a_real_frameshift_is_still_called():
    """The fix must not cost the signal it was protecting."""
    from hydra_amr.typing.organisms import saureus

    gene, _contig = _blaZ_fixture()
    deleted = "CCCGGGAAATTT" + gene[:400] + gene[401:] + "TTTAAACCCGGG"
    hit = _blaZ_hit([(1, 846)], [(13, 857)], len(deleted))

    lesion = saureus._describe_lesion(hit, "blaZ", {"c1": deleted}, 281)

    assert lesion.state == "frameshifted"
    assert "ends of the gene rather than of the alignment" in lesion.detail
