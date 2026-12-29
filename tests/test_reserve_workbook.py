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
    assert _rows(book["Summary"])["Linezolid (tedizolid)"].startswith("marker found: cfr")


def test_an_escalation_marker_is_shown_too(tmp_path):
    book = _write(tmp_path, _genome("g", "Staphylococcus aureus", "mecA"))
    assert _rows(book["Summary"])["MRSA"].startswith("marker found: mecA")


def test_a_genome_with_nothing_to_flag_has_no_block(tmp_path):
    book = _write(tmp_path, _genome("g", "Escherichia coli", "blaTEM-1"))
    assert "Reserve alerts" not in _rows(book["Summary"])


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
    assert _rows(_write(tmp_path, result)["Summary"])["Daptomycin"].startswith(
        "marker found, to confirm: mprF_L431F")
