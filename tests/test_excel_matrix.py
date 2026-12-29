"""The cumulative Summary as a matrix: one column per MLST locus and per gene,
instead of cells holding comma-separated lists nobody can compare across rows.
"""

from __future__ import annotations

from openpyxl import load_workbook

from hydra_amr.records import MlstCall, SampleResult, SpeciesCall
from hydra_win import excel
from test_excel import _hit

SAUREUS = {"arcC": "3", "aroE": "3", "glpF": "1", "gmk": "1",
           "pta": "4", "tpi": "4", "yqiL": "3"}
ECOLI = {"dinB": "9", "icdA": "1", "pabB": "15", "polB": "7",
         "putP": "4", "trpA": "9", "trpB": "6", "uidA": "9"}


#: The subclass the installed catalogue gives these genes, verified against a real
#: run's hydra.tsv. The Reserve escalation column reads the subclass rather than a
#: list of family names, so a fixture without one is not a faithful call.
SUBCLASSES = {"blaKPC-2": "CARBAPENEM", "blaNDM-1": "CARBAPENEM",
              "blaOXA-48": "CARBAPENEM", "blaOXA-1": "CEPHALOSPORIN",
              "mecA": "METHICILLIN", "vanA": "VANCOMYCIN", "fosA": "FOSFOMYCIN",
              "fosB": "FOSFOMYCIN", "fosA3": "FOSFOMYCIN", "merA": "MERCURY"}


def _called(sample, gene, *, start, database="ncbi", element_type="AMR", **kw):
    """A call as a real run makes it: the nucleotide hit plus the AMRFinderPlus
    protein call on the same locus, which is what lets an AMR gene be counted."""
    kw.setdefault("subclass", SUBCLASSES.get(gene, ""))
    first = _hit(sample, database, gene, start=start, end=start + 881,
                 element_type=element_type, **kw)
    if element_type != "AMR":
        return [first]
    return [first, _hit(sample, "protein", gene, start=start, end=start + 881,
                        method="EXACTX", element_type=element_type, primary=False, **kw)]


def _genome(sample, species, scheme, alleles, st, *, genes=(), virulence=(), organism=None):
    out = SampleResult(sample=sample, inputs=[f"{sample}.fasta"])
    out.species = SpeciesCall(name=species, genus=species.split()[0], confidence="strong",
                              organism=organism)
    out.mlst = MlstCall(scheme=scheme, sequence_type=st, alleles=dict(alleles),
                        loci_found=len(alleles), loci_total=len(alleles))
    start = 1000
    for gene in genes:
        out.hits += _called(sample, gene, start=start)
        start += 3000
    for gene in virulence:
        out.hits += _called(sample, gene, start=start, database="vfdb",
                            element_type="VIRULENCE", drug_class="")
        start += 3000
    return out


def _usa300(**kw):
    return _genome("USA300", "Staphylococcus aureus", "saureus", SAUREUS, "8",
                   organism="Staphylococcus_aureus", **kw)


def _ec958(**kw):
    return _genome("EC958", "Escherichia coli", "ecoli", ECOLI, "43",
                   organism="Escherichia", **kw)


# ---------------------------------------------------------------- MLST loci
def test_each_mlst_locus_gets_its_own_column():
    titles, rows = excel.cumulative_summary_rows([_usa300()])
    assert "MLST profile" not in titles
    assert "arcC" in titles and "yqiL" in titles
    assert rows[0][titles.index("arcC")] == "3"


def test_the_allele_is_written_as_the_call_made_it():
    """`~5` means the nearest allele, `5?` an uncertain one. Neither is the number 5."""
    genome = _usa300()
    genome.mlst.alleles["arcC"] = "~3"
    titles, rows = excel.cumulative_summary_rows([genome])
    assert rows[0][titles.index("arcC")] == "~3"


def test_two_schemes_namespace_their_loci():
    """mdh is a locus of both the klebsiella and the E. coli Achtman schemes, with
    unrelated numbering, so a shared column would be nonsense."""
    titles, rows = excel.cumulative_summary_rows([_usa300(), _ec958()])
    assert "saureus: arcC" in titles and "ecoli: dinB" in titles
    assert rows[0][titles.index("ecoli: dinB")] == ""
    assert rows[1][titles.index("ecoli: dinB")] == "9"


def test_a_genome_with_no_mlst_call_leaves_its_loci_blank():
    untyped = _genome("X", "Proteus mirabilis", "-", {}, "-")
    titles, rows = excel.cumulative_summary_rows([_usa300(), untyped])
    assert rows[1][titles.index("arcC")] == ""


def test_the_loci_of_one_scheme_keep_their_order():
    titles, _ = excel.cumulative_summary_rows([_usa300()])
    places = [titles.index(locus) for locus in SAUREUS]
    assert places == sorted(places)


# ---------------------------------------------------------------- the gene matrix
def _ec958_full():
    return _ec958(genes=("blaCTX-M-15", "blaTEM-1"), virulence=("fimH", "acrB"))


def _usa300_full():
    return _usa300(genes=("mecA", "blaZ"), virulence=("lukS-PV",))


def test_each_counted_gene_gets_a_column_holding_its_identity():
    titles, rows = excel.cumulative_summary_rows([_ec958_full()])
    assert rows[0][titles.index("blaCTX-M-15")] == 100.0


def test_the_comma_separated_gene_cells_are_gone():
    titles, _ = excel.cumulative_summary_rows([_ec958_full()])
    for gone in ("AMR genes", "Virulence genes", "Plasmid replicons",
                 "Point mutations / disruptions", "Stress genes (biocide/metal/heat)"):
        assert gone not in titles


def test_the_counts_stay():
    titles, rows = excel.cumulative_summary_rows([_ec958_full()])
    assert rows[0][titles.index("AMR genes (distinct, n)")] == 2
    assert rows[0][titles.index("Virulence genes (distinct, n)")] == 2


def test_virulence_genes_are_in_the_summary_too():
    titles, rows = excel.cumulative_summary_rows([_ec958_full()])
    assert rows[0][titles.index("fimH")] == 100.0


def test_a_gene_absent_from_a_genome_is_blank():
    titles, rows = excel.cumulative_summary_rows([_ec958_full(), _usa300_full()])
    assert rows[1][titles.index("blaCTX-M-15")] == ""


def test_one_gene_in_two_categories_gets_a_column_in_each():
    """acrB is an AMR call in CARD and a virulence call in VFDB, in one genome."""
    columns = excel.summary_gene_columns([_ec958_full()])
    assert [(cat, gene) for cat, _cls, gene in columns if gene == "acrB"] \
        == [("Virulence", "acrB")]
    both = _ec958(genes=("acrB",), virulence=("acrB",))
    columns = excel.summary_gene_columns([both])
    assert [cat for cat, _cls, gene in columns if gene == "acrB"] == ["AMR", "Virulence"]


def test_a_single_genome_run_still_writes_the_matrix(tmp_path):
    path = excel.write_cumulative_workbook([_ec958_full()], tmp_path / "c.xlsx")
    sheet = load_workbook(path)["Summary"]
    assert sheet.max_row >= 2
    assert "blaCTX-M-15" in [c.value for c in sheet[1]]


def test_too_many_genes_drops_the_block_and_says_so(monkeypatch, tmp_path):
    monkeypatch.setattr(excel, "SUMMARY_COLUMN_LIMIT", 10)
    path = excel.write_cumulative_workbook([_ec958_full()], tmp_path / "c.xlsx")
    book = load_workbook(path)
    assert "blaCTX-M-15" not in [c.value for c in book["Summary"][1]]
    text = " ".join(str(c.value) for row in book["Summary"].iter_rows() for c in row
                    if c.value)
    assert "too many genes" in text.lower()
    # the matrix sheets still carry every gene
    assert "blaCTX-M-15" in [c.value for c in book["AMR_matrix"][2]]


def test_the_gene_headers_carry_their_category(tmp_path):
    path = excel.write_cumulative_workbook([_ec958_full()], tmp_path / "c.xlsx")
    sheet = load_workbook(path)["Summary"]
    header = next(c for c in sheet[1] if c.value == "fimH")
    assert "Virulence" in header.comment.text


def test_a_run_with_no_counted_gene_does_not_claim_there_were_too_many(tmp_path):
    """The note said 'too many genes in this run' for a workbook with none: the
    code could not tell 'dropped for width' from 'no category produced one'."""
    bare = _genome("X", "Escherichia coli", "ecoli", ECOLI, "43")
    bare.hits += _called("X", "blaTEM-1", start=1000, coverage=30.0, resolution="PARTIAL")
    path = excel.write_cumulative_workbook([bare], tmp_path / "c.xlsx")
    text = " ".join(str(c.value) for row in load_workbook(path)["Summary"].iter_rows()
                    for c in row if c.value)
    assert "too many genes" not in text.lower()


def test_no_two_columns_of_the_cumulative_summary_share_a_header():
    """A gene named like an MLST locus, or one gene in two categories, used to
    give two columns the same header. A reader keying the sheet by header then
    loses one of the two values. The category now tells them apart."""
    genome = _genome("X", "Staphylococcus aureus", "saureus", SAUREUS, "8",
                     organism="Staphylococcus_aureus", genes=("tpi", "acrB"),
                     virulence=("acrB",))
    titles, _rows = excel.cumulative_summary_rows([genome])
    assert len(titles) == len(set(titles)), [t for t in titles if titles.count(t) > 1]
