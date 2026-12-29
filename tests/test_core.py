"""Unit tests for the parts of Hydra that do not need a database or BLAST."""

from __future__ import annotations

import importlib
import math
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from hydra_amr.cli import collect_inputs
from hydra_amr.db.manager import _infer_class, _normalise_gene, parse_amrprot_header
from hydra_amr.db.fetch import (can_fetch, card_header, cge_header, ncbi_header,
                                pubmlst_organism, pubmlst_scheme_name, vfdb_header)
from hydra_amr.db.registry import DB_GROUPS, resolve_names
from hydra_amr.engines.blast import (Hsp, deduplicate, interval_length, merge_hsps,
                                     merge_intervals)
from hydra_amr.engines.mutations import (AlignedObservation, MutationEntry, _parse_symbol,
                                         evaluate, reference_index, walk_alignment)
from hydra_amr.engines.nucl import build_query_batch
from hydra_amr.engines.protein import (ProteinScreener, frameshifted,
                                       loss_of_function_call, premature_stop,
                                       query_frame)
from hydra_amr.engines.reads import (LocusConsensus, ReadMapper, ReadSet, Variant, _annotate_codons,
                                     is_multicopy_rrna,
                                     _base_counts, _count_alt, _indel_count, _looks_like_cds,
                                     binomial_upper_tail, pair_reads)
from hydra_amr.pipeline import Pipeline
from hydra_amr.records import Hit, MlstCall, SampleResult, SpeciesCall, TypingResult
from hydra_amr.typing.lineage import _marker_group, resistance_score, virulence_score
from hydra_amr.typing.species import (SchemeOrganism, SpeciesIdentifier,
                                      _inherit_organism_by_species)
from hydra_amr.typing.cassette import CassetteTyper
from hydra_amr.typing.mlst import LocusHit, MlstTyper, SchemeProfiles
from hydra_amr.report.html import _format_cell
from hydra_amr.report.tables import (GENE_COLUMNS, _coverage_glyph, class_summary,
                                     gene_table, long_table, matrix, summary_table)
from hydra_amr.report.writer import write_outputs
from hydra_amr.utils import HydraError, natural_key, revcomp, sample_name_from_path, translate


# --------------------------------------------------------------------- utils
def test_revcomp_handles_ambiguity():
    assert revcomp("ACGT") == "ACGT"
    assert revcomp("AACCGGTT") == "AACCGGTT"
    assert revcomp("ATGCN") == "NGCAT"


def test_translate_uses_bacterial_start():
    # GTG is a valid bacterial start codon and is rendered as methionine.
    assert translate("GTGAAATAA").startswith("M")
    assert translate("ATGAAATAA") == "MK*"


@pytest.mark.parametrize("suffix, module", [(".GZ", "gzip"), (".Bz2", "bz2"), (".XZ", "lzma")])
def test_a_compressed_assembly_is_read_whatever_the_case_of_its_suffix(tmp_path, suffix, module):
    from hydra_amr.seqio import read_fasta, validate_fasta

    path = tmp_path / f"S1.FASTA{suffix}"
    with importlib.import_module(module).open(path, "wt") as handle:
        handle.write(">contig1\nACGT\nAC\n")
    validate_fasta(path)
    assert list(read_fasta(path)) == [("contig1", "ACGTAC")]


@pytest.mark.parametrize("path,expected", [
    ("sample.fasta", "sample"),
    ("sample.fna.gz", "sample"),
    ("/tmp/dir/isolate.contigs.fasta", "isolate.contigs"),
    ("reads_R1_001.fastq.gz", "reads_R1_001"),
])
def test_sample_name_from_path(path, expected):
    assert sample_name_from_path(path) == expected


def test_sample_name_strips_read_suffix():
    assert sample_name_from_path("x_R1_001.fastq.gz", strip_read_suffix=True) == "x"
    assert sample_name_from_path("x_1.fq.gz", strip_read_suffix=True) == "x"


# ------------------------------------------------------------------ database
def test_parse_amrprot_header_current_format():
    header = ("WP_004199234.1|1|1|blaKPC-2|blaKPC|hydrolase|2|CARBAPENEM|BETA-LACTAM|"
              "carbapenem-hydrolyzing_class_A_beta-lactamase_KPC-2")
    info = parse_amrprot_header(header)
    assert info["accession"] == "WP_004199234.1"
    assert info["gene"] == "blaKPC-2"
    assert info["class"] == "BETA-LACTAM"
    assert info["subclass"] == "CARBAPENEM"
    assert info["part_of_gene"] == "hydrolase"


def test_parse_amrprot_header_legacy_gi_prefix():
    """Databases before 2026 prefixed the header with a numeric GI."""
    header = ("0|WP_004199234.1|1|1|blaKPC-2|blaKPC|hydrolase|2|CARBAPENEM|BETA-LACTAM|"
              "carbapenem-hydrolyzing_class_A_beta-lactamase_KPC-2")
    info = parse_amrprot_header(header)
    assert info["accession"] == "WP_004199234.1"
    assert info["class"] == "BETA-LACTAM"
    assert info["subclass"] == "CARBAPENEM"


def test_parse_amrprot_header_marks_mutation_references():
    header = "WP_000116450.1|1|1|gyrA|gyrA|mutation|2|||DNA_gyrase_subunit_A_GyrA"
    assert parse_amrprot_header(header)["part_of_gene"] == "mutation"


def test_normalise_gene_strips_resfinder_suffixes():
    assert _normalise_gene("blaKPC-2_1_AY034847") == _normalise_gene("blaKPC-2")


def test_infer_class_from_product_text():
    assert _infer_class("carbapenem-hydrolyzing beta-lactamase") == "BETA-LACTAM"
    assert _infer_class("linezolid resistance protein") == "OXAZOLIDINONE"
    assert _infer_class("hypothetical protein") == ""


def test_resolve_names_expands_groups_and_aliases():
    assert resolve_names(["ncbi"]) == ["ncbi"]
    assert set(resolve_names(["amr"])) == set(DB_GROUPS["amr"])
    assert resolve_names(["kleborate"]) == ["lineage"]
    assert resolve_names(["ncbi,vfdb"]) == ["ncbi", "vfdb"]


def test_resolve_names_rejects_unknown():
    with pytest.raises(HydraError, match="unknown database"):
        resolve_names(["not-a-database"])


# --------------------------------------------------------------------- blast
def _hsp(**kwargs) -> Hsp:
    defaults = dict(qseqid="q", sseqid="s", pident=100.0, length=100, mismatch=0, gapopen=0,
                    qstart=1, qend=100, sstart=1, send=100, evalue=0.0, bitscore=200.0,
                    slen=100, qlen=1000, gaps=0, nident=100, strand="+")
    defaults.update(kwargs)
    return Hsp(**defaults)


def test_merge_intervals():
    assert merge_intervals([(1, 10), (5, 20), (30, 40)]) == [(1, 20), (30, 40)]
    assert merge_intervals([(10, 20), (21, 30)]) == [(10, 30)]
    assert interval_length([(1, 10), (20, 29)]) == 20


def test_merge_hsps_combines_split_gene():
    """A gene split across an assembly gap still reaches full reference coverage."""
    a = _hsp(qstart=1, qend=50, sstart=1, send=50, length=50, nident=50, slen=100, bitscore=100)
    b = _hsp(qstart=60, qend=109, sstart=51, send=100, length=50, nident=50, slen=100, bitscore=100)
    merged = merge_hsps([a, b])
    assert len(merged) == 1
    assert merged[0].coverage_pct == 100.0
    assert merged[0].identity_pct == 100.0
    assert merged[0].n_hsps == 2


def test_merge_hsps_keeps_strands_apart():
    plus = _hsp(sstart=1, send=100, strand="+", bitscore=200)
    minus = _hsp(sstart=100, send=1, strand="-", bitscore=50)
    merged = merge_hsps([plus, minus])
    assert len(merged) == 1
    assert merged[0].strand == "+"


def test_merge_hsps_refuses_to_join_distant_query_fragments():
    """Two truncated copies far apart on a contig are not one complete gene."""
    left = _hsp(qstart=10_000, qend=10_450, sstart=1, send=450, length=450, nident=450,
                slen=900, bitscore=800)
    right = _hsp(qstart=250_000, qend=250_450, sstart=451, send=900, length=450, nident=450,
                 slen=900, bitscore=790)
    merged = merge_hsps([left, right])
    # Two separate partial hits, each half the reference - not one full-length gene.
    assert len(merged) == 2
    assert all(m.n_hsps == 1 for m in merged)
    assert all(m.coverage_pct == pytest.approx(50.0) for m in merged)


def test_merge_hsps_still_joins_a_gene_split_by_an_assembly_gap():
    left = _hsp(qstart=1000, qend=1450, sstart=1, send=450, length=450, nident=450,
                slen=900, bitscore=800)
    right = _hsp(qstart=1500, qend=1950, sstart=451, send=900, length=450, nident=450,
                 slen=900, bitscore=790)
    merged = merge_hsps([left, right])
    assert merged[0].n_hsps == 2
    assert merged[0].coverage_pct == pytest.approx(100.0)


def test_merge_hsps_reports_a_tandem_duplication_as_two_copies():
    """Two full-length copies of one gene a few kilobases apart are two hits.

    Taken from a real class 1 integron carrying sul1 at 16356-17195 and again at
    23578-24417. The gap is under the span slack allowed for assembly gaps, so
    proximity alone puts both copies in one cluster; only noticing that they
    cover the same reference bases keeps the second copy from being discarded.
    """
    first = _hsp(qstart=16_356, qend=17_195, sstart=1, send=840, length=840,
                 nident=840, slen=840, bitscore=1516)
    second = _hsp(qstart=23_578, qend=24_417, sstart=1, send=840, length=840,
                  nident=840, slen=840, bitscore=1516)
    merged = sorted(merge_hsps([first, second]), key=lambda m: m.query_start)
    assert len(merged) == 2
    assert [m.query_start for m in merged] == [16_356, 23_578]
    assert all(m.coverage_pct == pytest.approx(100.0) for m in merged)


def test_merge_hsps_separates_copies_sharing_a_coordinate_bucket():
    """Copies eight kilobases apart are distinct, not one rounded-off locus."""
    first = _hsp(qstart=21_000, qend=21_840, sstart=1, send=840, length=840,
                 nident=840, slen=840, bitscore=1516)
    second = _hsp(qstart=29_000, qend=29_840, sstart=1, send=840, length=840,
                  nident=840, slen=840, bitscore=1500)
    assert len(merge_hsps([first, second])) == 2


def test_merge_hsps_does_not_double_count_overlapping_identity():
    a = _hsp(sstart=1, send=100, length=100, nident=100, slen=200, bitscore=200)
    b = _hsp(sstart=80, send=200, length=121, nident=60, slen=200, bitscore=100)
    merged = merge_hsps([a, b])[0]
    assert merged.coverage_pct == pytest.approx(100.0)
    # The shared 21 bases must not be counted once as identical and once as not.
    assert 45.0 < merged.identity_pct < 100.0


def test_merge_hsps_identity_is_length_weighted():
    a = _hsp(sstart=1, send=50, length=50, nident=50, slen=100, bitscore=100)
    b = _hsp(sstart=51, send=100, length=50, nident=40, slen=100, bitscore=90)
    merged = merge_hsps([a, b])[0]
    assert merged.identity_pct == pytest.approx(90.0)


def test_match_score_is_not_length_biased():
    """A shorter, better-matching allele must beat a longer, worse one."""
    short = merge_hsps([_hsp(sseqid="dfrA1", sstart=1, send=474, length=474, nident=473,
                             slen=474, bitscore=800)])[0]
    long = merge_hsps([_hsp(sseqid="dfr1_rpt", sstart=1, send=600, length=600, nident=593,
                            slen=600, bitscore=1000)])[0]
    assert long.bitscore > short.bitscore          # bit score prefers the longer one
    assert short.match_score > long.match_score    # match score prefers the better one


def test_natural_key_orders_allele_numbers():
    names = ["blaSHV-11", "blaSHV-2", "blaSHV-67"]
    assert sorted(names, key=natural_key) == ["blaSHV-2", "blaSHV-11", "blaSHV-67"]


def test_deduplicate_tiebreak_is_deterministic():
    """Equal-scoring alleles must resolve the same way regardless of input order."""
    forward = [("blaSHV-67", 1, 100, 10.0), ("blaSHV-11", 1, 100, 10.0)]
    reverse = list(reversed(forward))
    picks = []
    for items in (forward, reverse):
        kept = deduplicate(items, key_span=lambda x: (x[1], x[2]),
                           key_seq=lambda _x: "c", key_score=lambda x: x[3],
                           key_tiebreak=lambda x: natural_key(x[0]),
                           overlap_fraction=0.5)
        picks.append(kept[0][0])
    assert picks == ["blaSHV-11", "blaSHV-11"]


def test_deduplicate_keeps_best_of_overlapping():
    items = [("a", 1, 100, 10.0), ("b", 5, 95, 20.0), ("c", 500, 600, 5.0)]
    kept = deduplicate(items, key_span=lambda x: (x[1], x[2]), key_seq=lambda _x: "contig",
                       key_score=lambda x: x[3], overlap_fraction=0.5)
    assert {k[0] for k in kept} == {"b", "c"}


# ----------------------------------------------------------------- mutations
def test_parse_symbol_variants():
    assert _parse_symbol("gyrA_S83L", 83) == ("gyrA", "S", "L")
    assert _parse_symbol("23S_G2576T", 2576) == ("23S", "G", "T")
    assert _parse_symbol("pbp4_T-266A", -266) == ("pbp4", "T", "A")
    gene, ref, alt = _parse_symbol("mgrB_Q30STOP", 30)
    assert (gene, ref, alt) == ("mgrB", "Q", "*")


def test_reference_index_negative_positions_count_from_the_end():
    """Promoter coordinates are negative and measured back from the record end."""
    assert reference_index(1, 301) == 0
    assert reference_index(301, 301) == 300
    assert reference_index(-266, 301) == 35


def test_walk_alignment_reads_query_residue_at_subject_position():
    #            subject 1..5
    qseq = "ACGTA"
    sseq = "ACCTA"
    seen = walk_alignment(qseq, sseq, 1, 5, {3: None}, nucleotide=True)
    assert seen[3].reference == "C"
    assert seen[3].observed == "G"


def test_walk_alignment_handles_subject_gaps():
    qseq = "AC-GT"
    sseq = "ACGGT"
    seen = walk_alignment(qseq, sseq, 1, 5, {3: None, 4: None}, nucleotide=True)
    assert seen[3].observed == "-"
    assert seen[4].observed == "G"


def test_walk_alignment_complements_minus_strand():
    """BLAST prints minus-strand subjects complemented and descending."""
    # Subject 5..1 on the minus strand: displayed letters are complements.
    qseq = "TGCAT"
    sseq = "TGCAT"
    seen = walk_alignment(qseq, sseq, 5, 1, {5: None}, nucleotide=True)
    assert seen[5].reference == "A"   # complement of displayed T
    assert seen[5].observed == "A"


def _entry(**kwargs) -> MutationEntry:
    defaults = dict(kind="dna", taxgroup="X", key="k", position=10, symbol="g_A10T",
                    reported_symbol="g_A10T", ref="A", alt="T", drug_class="C",
                    subclass="S", name="n", gene="g")
    defaults.update(kwargs)
    return MutationEntry(**defaults)


def test_evaluate_calls_matching_alternate_allele():
    obs = AlignedObservation(observed="T", reference="A", aligned=True)
    assert evaluate(_entry(), obs)[0] is True


def test_evaluate_rejects_wild_type():
    obs = AlignedObservation(observed="A", reference="A", aligned=True)
    assert evaluate(_entry(), obs)[0] is False


def test_evaluate_refuses_when_reference_disagrees():
    """A misplaced alignment must not be allowed to call a mutation."""
    obs = AlignedObservation(observed="T", reference="G", aligned=True)
    called, note = evaluate(_entry(), obs)
    assert called is False
    assert "reference mismatch" in note


def test_evaluate_requires_coverage():
    obs = AlignedObservation(observed="", reference="", aligned=False)
    assert evaluate(_entry(), obs)[0] is False


def test_evaluate_deletion():
    obs = AlignedObservation(observed="--", reference="WR", aligned=True)
    assert evaluate(_entry(ref="WR", alt="del"), obs)[0] is True


def test_nonsense_mutations_use_the_catalogue_spelling():
    """The shipped catalogue writes stop codons as 'Ter', older ones as 'STOP'."""
    assert _parse_symbol("nfsB_W94Ter", 94) == ("nfsB", "W", "*")
    assert _parse_symbol("mgrB_Q30STOP", 30) == ("mgrB", "Q", "*")
    assert _entry(ref="W", alt="*").is_stop is True
    assert _entry(ref="W", alt="*").change_type == "nonsense"


@pytest.mark.parametrize("ref,alt,expected", [
    ("G", "T", "substitution"),
    ("G", "GG", "insertion"),      # ampC_G-15GG inserts a base
    ("T", "TGT", "insertion"),     # ampC_T-14TGT
    ("A", "del", "deletion"),
    ("W", "*", "nonsense"),
    ("G", "G", "complex"),         # would otherwise call every wild type mutant
])
def test_change_type_classification(ref, alt, expected):
    assert _entry(ref=ref, alt=alt).change_type == expected


def test_insertion_entry_is_not_called_on_the_wild_type():
    """ampC_G-15GG must not match a bare G at that position: nothing is inserted."""
    entry = _entry(ref="G", alt="GG")
    obs = AlignedObservation(observed="G", reference="G", aligned=True)
    called, _note = evaluate(entry, obs)
    assert called is False


def test_insertion_entry_is_called_when_the_query_carries_the_insertion():
    entry = _entry(ref="G", alt="GG")
    obs = AlignedObservation(observed="G", reference="G", aligned=True,
                             inserted_after="G")
    called, note = evaluate(entry, obs)
    assert called is True
    assert note == "insertion"


def test_insertion_entry_rejects_a_different_insertion():
    """ompK36_D135DGD is not satisfied by some other residue inserted at 135."""
    entry = _entry(ref="D", alt="DGD")
    obs = AlignedObservation(observed="D", reference="D", aligned=True,
                             inserted_after="AA")
    assert evaluate(entry, obs)[0] is False


def test_walk_alignment_records_an_insertion_against_the_preceding_position():
    """Query carries an extra GD after subject position 3."""
    observations = walk_alignment("ADGDK", "AD--K", 1, 4, {2: None, 3: None},
                                  nucleotide=False)
    assert observations[2].observed == "D"
    assert observations[2].inserted_after == "GD"
    assert observations[3].inserted_after == ""


def test_insertion_in_a_repeat_shifts_to_the_catalogued_position():
    """The OmpK36 loop-3 duplication, as BLAST actually aligns it.

    Reference ...F132 G133 G134 D135 T136..., query carries an extra GD. The
    aligner puts the gap after G133; AMRFinderPlus catalogues the same variant
    as ompK36_D135DGD. Both describe one duplication inside a GD repeat, so the
    insertion has to be shifted right before it can be compared.
    """
    observations = walk_alignment("FGGDGDT", "FG--GDT", 132, 136,
                                  {133: None, 135: None}, nucleotide=False)
    assert observations[133].inserted_after == ""
    assert observations[135].inserted_after == "GD"

    entry = _entry(ref="D", alt="DGD")
    assert evaluate(entry, observations[135]) == (True, "insertion")


def test_copies_spanning_keeps_one_alignment_per_genomic_copy():
    """A wild-type copy that aligns best must not hide a mutant copy.

    Real case: a chromosome carrying one wild-type blaSHV promoter that aligns
    at bitscore 537 and a mutant one at 533. Testing only the best alignment
    reports no mutation at all.
    """
    def hsp(bitscore, qstart, qend, pident=99.0):
        return SimpleNamespace(bitscore=bitscore, qstart=qstart, qend=qend,
                               sstart=1, send=300, qseq="A", sseq="A", pident=pident)

    wild = hsp(537, 2_521_192, 2_521_491)
    mutant = hsp(533, 14_685, 14_984)
    partial = hsp(307, 59_269, 59_443)
    copies = ProteinScreener._copies_spanning([wild, mutant, partial], 87)
    assert [c.bitscore for c in copies] == [537, 533, 307]

    # Two alignments of the same copy collapse to the strongest.
    duplicate = hsp(500, 14_690, 14_980)
    copies = ProteinScreener._copies_spanning([mutant, duplicate], 87)
    assert [c.bitscore for c in copies] == [533]


def test_frameshift_detected_when_alignments_change_reading_frame():
    """ompK35 broken at residue 29, exactly as BLAST reports it.

    The two pieces tile the reference and the longer one covers 92% of it in a
    single stretch, so every coverage-based test calls the gene intact. The
    change of reading frame between them is the frameshift.
    """
    def hsp(qstart, qend, sstart, send, pident=99.7):
        return SimpleNamespace(qstart=qstart, qend=qend, sstart=sstart, send=send,
                               qlen=5_000_000, pident=pident, slen=359,
                               strand="+")

    head = hsp(3_570_610, 3_570_693, 1, 28, 100.0)
    tail = hsp(3_570_690, 3_571_685, 28, 359)
    assert query_frame(head) != query_frame(tail)
    assert frameshifted([head, tail], 359) is True


def test_intact_gene_in_one_frame_is_not_frameshifted():
    def hsp(qstart, qend, sstart, send):
        return SimpleNamespace(qstart=qstart, qend=qend, sstart=sstart, send=send,
                               qlen=5_000_000, pident=99.0, slen=359,
                               strand="+")

    assert frameshifted([hsp(1_000, 1_080, 1, 27),
                         hsp(1_081, 2_074, 28, 359)], 359) is False


def test_a_separate_copy_elsewhere_is_not_a_frameshift():
    """Two intact copies far apart may sit in any frames; that is not disruption."""
    def hsp(qstart, qend):
        return SimpleNamespace(qstart=qstart, qend=qend, sstart=1, send=359,
                               qlen=5_000_000, pident=99.0, slen=359,
                               strand="+")

    assert frameshifted([hsp(1_000, 2_077), hsp(900_000, 900_001 + 1076)], 359) is False


def test_premature_stop_found_in_a_full_length_alignment():
    """ompK35_W138Ter: full coverage, 99.7% identity, and the protein ends at 138."""
    hsp = SimpleNamespace(qseq="MK" + "A" * 135 + "*" + "A" * 221,
                          sseq="MK" + "A" * 135 + "W" + "A" * 221,
                          sstart=1, send=359)
    assert premature_stop(hsp, 359) == 138


def test_terminal_stop_is_not_a_premature_stop():
    """Every protein ends in a stop codon; that is not a nonsense mutation."""
    hsp = SimpleNamespace(qseq="A" * 358 + "*", sseq="A" * 359,
                          sstart=1, send=359)
    assert premature_stop(hsp, 359) == 0


def test_copies_spanning_ignores_alignments_below_the_identity_floor():
    """A paralogue is not a copy of the gene, and its residues are not evidence.

    Taken from a genome where a topoisomerase aligned to parC at 36% identity
    and showed a serine at position 80, which was reported as parC_S80I.
    """
    def hsp(bitscore, qstart, qend, pident):
        return SimpleNamespace(bitscore=bitscore, qstart=qstart, qend=qend,
                               sstart=1, send=300, qseq="A", sseq="A", pident=pident)

    real = hsp(500, 1_000, 1_900, 99.0)
    paralogue = hsp(120, 40_000, 40_900, 36.0)
    copies = ProteinScreener._copies_spanning([real, paralogue], 87, 90.0)
    assert [c.pident for c in copies] == [99.0]
    # With no floor configured, behaviour is unchanged.
    assert len(ProteinScreener._copies_spanning([real, paralogue], 87)) == 2


def test_inserted_bases():
    assert _entry(ref="T", alt="TGT").inserted_bases == "GT"
    assert _entry(ref="G", alt="T").inserted_bases == ""


def test_count_alt_substitution():
    tokens = ["A", "A", "T", "T", "T"]
    assert _count_alt(tokens, _entry(ref="A", alt="T")) == 3


def test_count_alt_insertion_requires_the_inserted_bases():
    """A wild-type pileup must not support an insertion entry."""
    wild = ["G", "G", "G", "G"]
    mutant = ["G+1G", "G+1G", "G", "G"]
    entry = _entry(ref="G", alt="GG")
    assert _count_alt(wild, entry) == 0
    assert _count_alt(mutant, entry) == 2


def test_count_alt_deletion_counts_the_placeholder():
    assert _count_alt(["A", "*", "*", "A"], _entry(ref="A", alt="del")) == 2


def test_count_alt_returns_none_for_uncallable_changes():
    assert _count_alt(["A"], _entry(ref="A", alt="A")) is None


def test_base_counts_ignore_indel_suffixes():
    assert _base_counts(["A+2GT", "A", "T-1N", "*"]) == {"A": 2, "T": 1}


# --------------------------------------------------------------------- reads
def test_binomial_upper_tail_is_monotonic_and_finite():
    assert binomial_upper_tail(0, 100, 0.002) == 1.0
    high = binomial_upper_tail(1, 500, 0.002)
    low = binomial_upper_tail(50, 500, 0.002)
    assert 0.0 < low < high <= 1.0


def test_binomial_upper_tail_does_not_saturate_in_the_far_tail():
    """The far tail must stay distinguishable, not collapse to floating-point noise."""
    a = binomial_upper_tail(21, 464, 0.002)
    b = binomial_upper_tail(93, 464, 0.002)
    assert b < a
    assert b > 0.0
    assert math.log10(a) - math.log10(b) > 50


def test_pair_reads_groups_by_convention(tmp_path):
    names = ["s1_R1_001.fastq.gz", "s1_R2_001.fastq.gz", "s2_1.fq.gz", "s2_2.fq.gz"]
    paths = []
    for name in names:
        path = tmp_path / name
        path.write_bytes(b"")
        paths.append(path)
    sets = {rs.sample: rs for rs in pair_reads(paths)}
    assert set(sets) == {"s1", "s2"}
    assert sets["s1"].r2 is not None
    assert sets["s2"].r2 is not None


# --------------------------------------------------------------------- batch
def _write_fasta(path, records):
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def test_build_query_batch_chunks_long_contigs(tmp_path):
    fasta = tmp_path / "a.fasta"
    _write_fasta(fasta, [("chr", "A" * 1000)])
    batch = build_query_batch({"a": fasta}, tmp_path / "q.fna",
                              chunk_size=400, chunk_overlap=100)
    assert batch.n_contigs == 1
    assert len(batch.id_map) > 1
    offsets = sorted(p.offset for p in batch.id_map.values())
    assert offsets[0] == 0
    # Every chunk must overlap its neighbour by the requested amount.
    assert offsets[1] == 300
    assert all(p.contig == "chr" for p in batch.id_map.values())


def test_build_query_batch_leaves_short_contigs_whole(tmp_path):
    fasta = tmp_path / "a.fasta"
    _write_fasta(fasta, [("c1", "ACGT" * 10), ("c2", "TTTT" * 10)])
    batch = build_query_batch({"a": fasta}, tmp_path / "q.fna", chunk_size=1000)
    assert len(batch.id_map) == 2
    assert all(p.offset == 0 for p in batch.id_map.values())


def test_build_query_batch_honours_min_contig_length(tmp_path):
    fasta = tmp_path / "a.fasta"
    _write_fasta(fasta, [("short", "ACGT"), ("long", "A" * 500)])
    batch = build_query_batch({"a": fasta}, tmp_path / "q.fna", min_contig_length=100)
    assert batch.n_contigs == 1


def test_build_query_batch_clamps_oversized_overlap(tmp_path):
    """A chunk size below the default overlap adapts instead of failing."""
    fasta = tmp_path / "a.fasta"
    _write_fasta(fasta, [("c", "A" * 100)])
    batch = build_query_batch({"a": fasta}, tmp_path / "q.fna",
                              chunk_size=40, chunk_overlap=100)
    offsets = sorted(p.offset for p in batch.id_map.values())
    assert offsets[0] == 0
    assert offsets[1] == 30  # 40 - (40 // 4)
    assert batch.n_contigs == 1


# -------------------------------------------------------------------- report
def _result(sample: str, genes, element_type="AMR", database="ncbi") -> SampleResult:
    result = SampleResult(sample=sample)
    for index, gene in enumerate(genes):
        result.hits.append(Hit(sample=sample, database=database, gene=gene,
                               element_type=element_type, drug_class="BETA-LACTAM",
                               identity_pct=99.0, coverage_pct=100.0,
                               sequence="c1", start=index * 1000 + 1, end=index * 1000 + 500))
    return result


def test_matrix_binary_and_identity():
    results = [_result("s1", ["blaKPC-2", "tet(A)"]), _result("s2", ["tet(A)"])]
    binary = matrix(results, cell="binary")
    assert binary.loc["s1", "blaKPC-2"] == 1
    assert binary.loc["s2", "blaKPC-2"] == 0
    identity = matrix(results, cell="identity")
    assert identity.loc["s1", "tet(A)"] == pytest.approx(99.0)


def test_matrix_rejects_unknown_axis_and_cell():
    results = [_result("s1", ["a"])]
    with pytest.raises(HydraError):
        matrix(results, columns="nonsense")
    with pytest.raises(HydraError):
        matrix(results, cell="nonsense")


def test_matrix_excludes_redundant_hits():
    """A locus reported by two databases counts once."""
    result = _result("s1", ["blaKPC-2"])
    duplicate = Hit(sample="s1", database="card", gene="blaKPC-2", element_type="AMR",
                    sequence="c1", start=1, end=500, identity_pct=98.0, coverage_pct=100.0)
    duplicate.primary = False
    result.hits.append(duplicate)
    counts = matrix([result], cell="count")
    assert counts.loc["s1", "blaKPC-2"] == 1
    with_redundant = matrix([result], cell="count", primary_only=False)
    assert with_redundant.loc["s1", "blaKPC-2"] == 2


def test_long_and_summary_tables_have_stable_columns():
    results = [_result("s1", ["a", "b"]), _result("s2", [])]
    long = long_table(results)
    assert list(long.columns)[:4] == ["sample", "database", "element_type", "element_subtype"]
    assert len(long) == 2
    summary = summary_table(results)
    assert set(summary["sample"]) == {"s1", "s2"}
    assert summary.set_index("sample").loc["s1", "amr_genes"] == 2
    assert summary.set_index("sample").loc["s2", "amr_genes"] == 0


# ----------------------------------------------------------------- input names
class _Args:
    def __init__(self, **kwargs):
        defaults = dict(inputs=[], assemblies=[], r1=[], r2=[], reads=[],
                        input_list=None, names=[])
        defaults.update(kwargs)
        self.__dict__.update(defaults)


def _touch(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_name_renames_samples_in_order(tmp_path):
    """--name applies positionally to the assemblies then the read sets."""
    fasta = _touch(tmp_path / "asm_v2.fasta", ">c\nACGT\n")
    r1 = _touch(tmp_path / "sample_R1.fastq", "@r\nACGT\n+\nIIII\n")
    r2 = _touch(tmp_path / "sample_R2.fastq", "@r\nACGT\n+\nIIII\n")
    assemblies, readsets = collect_inputs(
        _Args(assemblies=[fasta], r1=[r1], r2=[r2], names=["isolate1"]))
    assert list(assemblies) == ["isolate1"]
    assert list(readsets) == ["sample"]


def test_name_can_pair_an_assembly_with_its_reads(tmp_path):
    """Giving both the same name is how a sample gets assembly+reads together."""
    fasta = _touch(tmp_path / "asm_v2.fasta", ">c\nACGT\n")
    r1 = _touch(tmp_path / "sample_R1.fastq", "@r\nACGT\n+\nIIII\n")
    r2 = _touch(tmp_path / "sample_R2.fastq", "@r\nACGT\n+\nIIII\n")
    assemblies, readsets = collect_inputs(
        _Args(assemblies=[fasta], r1=[r1], r2=[r2], names=["isolate1", "isolate1"]))
    assert list(assemblies) == ["isolate1"]
    assert list(readsets) == ["isolate1"]


def test_name_still_refuses_to_collapse_two_assemblies(tmp_path):
    first = _touch(tmp_path / "a.fasta", ">c\nACGT\n")
    second = _touch(tmp_path / "b.fasta", ">c\nACGT\n")
    with pytest.raises(HydraError, match="same name"):
        collect_inputs(_Args(assemblies=[first, second], names=["b"]))


# ------------------------------------------------------- read-derived variants
def _variant(**kwargs) -> Variant:
    defaults = dict(reference="ref", position=10, ref_base="G", alt_base="T",
                    depth=100, alt_count=20, allele_fraction=0.2)
    defaults.update(kwargs)
    return Variant(**defaults)


def test_variant_protein_change_from_codon_annotation():
    consensus = LocusConsensus(reference="gene", sequence="A" * 9, depth=50.0, breadth=100.0,
                               variants=[_variant(position=5, ref_base="A", alt_base="T")])
    _annotate_codons(consensus, "ATGGCATTT")
    variant = consensus.variants[0]
    assert variant.codon_position == 2
    assert variant.ref_aa == "A"          # GCA
    assert variant.alt_aa == "V"          # GTA
    assert variant.protein_change == "A2V"
    assert variant.is_synonymous is False


def test_synonymous_change_is_flagged():
    consensus = LocusConsensus(reference="g", sequence="A" * 6, depth=50.0, breadth=100.0,
                               variants=[_variant(position=6, ref_base="A", alt_base="G")])
    _annotate_codons(consensus, "ATGGCA")
    assert consensus.variants[0].is_synonymous is True


def test_variant_hits_summarise_fixed_differences(tmp_path):
    """A gene that simply differs from the closest reference is one row, not twenty."""
    mapper = ReadMapper.__new__(ReadMapper)
    consensus = LocusConsensus(
        reference="ncbi_000001", sequence="A" * 300, depth=40.0, breadth=100.0,
        variants=[_variant(position=p, allele_fraction=1.0, alt_count=40,
                           ref_aa="A", alt_aa="V", codon_position=p // 3 + 1)
                  for p in (10, 40, 70)],
    )
    hits = mapper.variant_hits("s1", "ncbi", consensus, {"gene": "tet(A)",
                                                         "accession": "NG_1"})
    assert len(hits) == 1
    assert hits[0].method == "ALLELER"
    assert "3 protein-changing position" in hits[0].note
    assert "closest reference NG_1" in hits[0].note


def test_looks_like_cds_rejects_a_non_coding_reference():
    """Promoter and rRNA references can be length-divisible by three by chance."""
    coding = "ATG" + "GCA" * 25 + "TAA"
    assert _looks_like_cds(coding) is True
    # Internal stop codons mean this frame is not a coding sequence.
    assert _looks_like_cds("ATG" + "TAA" * 25 + "TAA") is False
    assert _looks_like_cds("ACGT") is False


def test_fixed_threshold_follows_the_run_setting():
    strict = _variant(allele_fraction=0.8, fixed_threshold=0.9)
    lenient = _variant(allele_fraction=0.8, fixed_threshold=0.5)
    assert strict.is_fixed is False
    assert lenient.is_fixed is True


def test_indel_count_sees_deletions_and_insertions():
    assert _indel_count(["A", "A+2GT", "*", "T-1N", "C"]) == 3


def test_variant_hits_report_minority_alleles_individually():
    mapper = ReadMapper.__new__(ReadMapper)
    consensus = LocusConsensus(
        reference="r", sequence="A" * 300, depth=100.0, breadth=100.0,
        variants=[_variant(position=10, allele_fraction=0.25, ref_aa="S", alt_aa="L",
                           codon_position=4)],
    )
    hits = mapper.variant_hits("s1", "ncbi", consensus, {"gene": "gyrA", "accession": "X"})
    assert len(hits) == 1
    assert hits[0].method == "VARIANTR"
    assert hits[0].allele_fraction == pytest.approx(0.25)
    assert "HETERORESISTANT" in hits[0].note
    assert "S4L" in hits[0].note


# -------------------------------------------------------------------- typing
def _profile_table(rows):
    return {tuple(r[1:]): r[0] for r in rows}


def test_resolve_profile_fills_a_single_missing_locus():
    """E. faecium CC17 deletes pstS, which the scheme records as allele 0."""
    loci = ["atpA", "ddl", "gdh", "purK", "gyd", "pstS", "adk"]
    table = _profile_table([("1478", "9", "1", "1", "1", "1", "0", "1")])
    alleles = {"atpA": "9", "ddl": "1", "gdh": "1", "purK": "1", "gyd": "1",
               "pstS": "-", "adk": "1"}
    st, resolved, note = MlstTyper._resolve_profile(table, loci, alleles)
    assert st == "1478"
    assert resolved["pstS"] == "0"
    assert "pstS" in note
    # Nothing else in the table fits, so no rival STs are listed.
    assert "also fit" not in note


def test_resolve_profile_flags_competing_profiles():
    """17 H. influenzae STs differ only at fucK; say so rather than imply certainty."""
    loci = ["adk", "atpG", "frdB", "fucK", "mdh", "pgi", "recA"]
    table = _profile_table([
        ("18", "1", "1", "1", "1", "1", "1", "1"),
        ("66", "1", "1", "1", "7", "1", "1", "1"),
        ("2449", "1", "1", "1", "0", "1", "1", "1"),
    ])
    alleles = {locus: "1" for locus in loci}
    alleles["fucK"] = "-"
    st, _resolved, note = MlstTyper._resolve_profile(table, loci, alleles)
    # PubMLST's 0 convention is what the field uses, so the ST is still reported,
    # but the note has to name the STs it could equally have been.
    assert st == "2449"
    assert "also fit ST 18, 66" in note
    assert "fucK" in note


def test_scheme_profile_takes_loci_from_the_allele_files(tmp_path):
    """PubMLST can put metadata columns between the loci and clonal_complex."""
    scheme_dir = tmp_path / "pubmlst" / "aphagocytophilum"
    scheme_dir.mkdir(parents=True)
    loci = ["pheS", "glyA", "fumC", "mdh", "sucA", "dnaN", "atpA"]
    for locus in loci:
        (scheme_dir / f"{locus}.tfa").write_text(f">{locus}_1\nACGT\n")
    (scheme_dir / "aphagocytophilum.txt").write_text(
        "ST\t" + "\t".join(loci) + "\tclonal_complex\tMLST_cluster\n"
        "1\t" + "\t".join(["1"] * 7) + "\tST-1 complex\tcluster A\n")
    profiles = SchemeProfiles(tmp_path)
    found_loci, table, extra = profiles.load("aphagocytophilum")
    assert found_loci == loci
    assert table[tuple(["1"] * 7)] == "1"
    assert extra["1"] == "ST-1 complex"


def test_marker_group_separates_o_and_h_antigens():
    assert _marker_group("O88-4-wzx") == "O88"
    assert _marker_group("O88-2-wzy") == "O88"
    assert _marker_group("H7-6-fliC-origin") == "H7"
    assert _marker_group("ipaH_c") == "ipaH_c"


def test_marker_group_leaves_numbered_alleles_to_their_locus():
    """wzi alleles are numbered: they are one locus, not 500 separate markers."""
    assert _marker_group("ipaH_c") == "ipaH_c"
    assert _marker_group("O88-4-wzx") == "O88"
    # A bare number is an allele id; the caller keeps the locus as the group.
    assert _marker_group("64") == "64"
    assert "64".split(".")[0].isdigit() is True
    assert "ipaH_c".split(".")[0].isdigit() is False


def test_merge_hsps_keeps_two_copies_of_one_gene():
    """A duplicated gene is two hits; keying only on query/subject would hide one."""
    first = _hsp(qstart=20_001, qend=20_861, sstart=1, send=861, length=861, nident=861,
                 slen=861, bitscore=1500)
    second = _hsp(qstart=60_862, qend=61_722, sstart=1, send=861, length=861, nident=861,
                  slen=861, bitscore=1500)
    merged = merge_hsps([first, second])
    assert len(merged) == 2
    assert {m.coverage_pct for m in merged} == {100.0}


def _amr_hit(gene, drug_class="BETA-LACTAM", subclass="") -> Hit:
    return Hit(sample="s", database="ncbi", gene=gene, element_type="AMR",
               drug_class=drug_class, subclass=subclass)


def test_resistance_score_ignores_intrinsic_ampc():
    """Every E. coli carries blaEC; it must not make every E. coli an ESBL producer."""
    score, flags = resistance_score([_amr_hit("blaEC-15", subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is False
    assert score == 0


@pytest.mark.parametrize("gene", ["blaCTX-M-15", "blaSHV-12", "blaVEB-1", "blaPER-1"])
def test_resistance_score_detects_a_real_esbl(gene):
    """An ESBL family must not be swallowed by an AmpC family with a shared prefix."""
    score, flags = resistance_score([_amr_hit(gene, subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is True
    assert score == 1


@pytest.mark.parametrize("gene", ["blaEC-15", "blaACT-9", "blaCMY-2", "blaOXA-1", "blaADC-30"])
def test_resistance_score_excludes_ampc_and_narrow_spectrum(gene):
    _score, flags = resistance_score([_amr_hit(gene, subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is False


@pytest.mark.parametrize("gene", ["blaOXA-1", "(Bla)blaOXA-1", "blaOXA-1_1", "OXA-1",
                                  "blaDHA-1", "DHA-1", "blaSHV-187", "SHV-187"])
def test_resistance_score_excludes_narrow_spectrum_under_every_database_spelling(gene):
    """One gene reaches the scorer under one spelling per database.

    NCBI writes blaOXA-1, ARG-ANNOT (Bla)blaOXA-1, ResFinder blaOXA-1_1 and CARD
    OXA-1. Matching only the first spelling let the other three fall through to
    the subclass rule and be scored as ESBLs, which put 209 genomes of the
    validation cohort a whole resistance score above Kleborate.
    """
    _score, flags = resistance_score([_amr_hit(gene, subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is False


@pytest.mark.parametrize("gene", ["SHV-12", "blaSHV-12_1", "(Bla)blaCTX-M-15"])
def test_resistance_score_still_finds_esbls_under_other_spellings(gene):
    _score, flags = resistance_score([_amr_hit(gene, subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is True


def test_cephalosporin_subclass_alone_does_not_make_an_esbl():
    """NCBI files blaOXA-1 and blaCTX-M-15 under the same subclass.

    Across the 2188 beta-lactamase alleles NCBI and Kleborate both catalogue,
    the subclass agrees with the curated ESBL call 76.8% of the time and the
    family annotation 90.6%, so the subclass cannot be the test.
    """
    _score, flags = resistance_score([_amr_hit("blaFOO-1", subclass="CEPHALOSPORIN")])
    assert flags["esbl"] is False


@pytest.mark.parametrize("gene", ["ompK35", "ompK36", "ompC", "oprD"])
def test_porin_loss_is_not_a_carbapenemase(gene):
    """Porins are catalogued under a carbapenem subclass but hydrolyse nothing.

    Losing OmpK35 raises the carbapenem MIC, which is why the catalogues file it
    that way, but the gene being present is not a carbapenemase being present.
    Counting it scored 95 genomes of the validation cohort as carbapenemase
    producers that carry none.
    """
    _score, flags = resistance_score([_amr_hit(gene, subclass="CARBAPENEM")])
    assert flags["carbapenemase"] is False


def test_esbl_allele_hints_match_exactly_not_by_prefix():
    """blaSHV-2 is an ESBL; blaSHV-28 is chromosomal and narrow-spectrum."""
    assert resistance_score([_amr_hit("blaSHV-2")])[1]["esbl"] is True
    for narrow in ("blaSHV-28", "blaSHV-27", "blaSHV-207", "blaSHV-253"):
        assert resistance_score([_amr_hit(narrow)])[1]["esbl"] is False, narrow


def test_resistance_score_finds_carbapenemases_without_curated_subclass():
    """A database with no AMRFinderPlus family still has to score correctly."""
    score, flags = resistance_score([_amr_hit("NDM-1", subclass="")])
    assert flags["carbapenemase"] is True
    assert score == 2
    score, flags = resistance_score([_amr_hit("NDM-1"), _amr_hit("mcr-1", "COLISTIN")])
    assert score == 3


def test_virulence_score_ignores_typing_loci():
    """An ST, a serotype and a wzi allele are not virulence."""
    species = SpeciesCall(name="Escherichia coli", genus="Escherichia", species="coli")
    typing = [TypingResult(scheme="ST_achtman", call="5082"),
              TypingResult(scheme="serotype", call="O121:H7"),
              TypingResult(scheme="wzi", call="12")]
    assert virulence_score(species, typing)[0] == 0


def test_virulence_score_counts_real_loci():
    species = SpeciesCall(name="Klebsiella pneumoniae", genus="Klebsiella")
    typing = [TypingResult(scheme="AbST", call="1"), TypingResult(scheme="cbST", call="2")]
    assert virulence_score(species, typing)[0] == 5


def test_empty_results_produce_empty_tables():
    assert long_table([]).empty
    assert matrix([]).empty


def test_format_cell_preserves_small_allele_fractions():
    """Rounding an allele fraction to two decimals would erase the signal."""
    assert _format_cell(0.0043) == "0.0043"
    assert _format_cell(0.9987) == "0.9987"
    assert _format_cell(99.0) == "99"
    assert _format_cell(1.5) == "1.5"


def test_format_cell_hides_missing_values():
    assert _format_cell(float("nan")) == ""
    assert _format_cell(None) == ""
    assert _format_cell("nan") == ""


def test_class_summary_counts_distinct_genes_not_hits():
    """A gene on three replicons is one resistance determinant."""
    result = SampleResult(sample="s1")
    for start in (1, 5000, 9000):
        result.hits.append(Hit(sample="s1", database="ncbi", gene="aadA1", element_type="AMR",
                               drug_class="AMINOGLYCOSIDE", sequence=f"c{start}",
                               start=start, end=start + 500))
    summary = class_summary([result])
    assert summary.loc["s1", "AMINOGLYCOSIDE"] == 1
    counts = matrix([result], columns="class", cell="count", element_types=["AMR"])
    assert counts.loc["s1", "AMINOGLYCOSIDE"] == 3


def test_coverage_glyph_marks_covered_regions():
    full = Hit(sample="s", database="d", gene="g", coverage="1-100/100")
    half = Hit(sample="s", database="d", gene="g", coverage="1-50/100")
    assert set(_coverage_glyph(full)) == {"="}
    glyph = _coverage_glyph(half)
    assert "=" in glyph and "." in glyph
    assert _coverage_glyph(Hit(sample="s", database="d", gene="g", coverage="")) == ""


def test_gene_table_has_a_stable_column_layout():
    result = _result("s1", ["blaKPC-2"])
    result.hits[0].coverage = "1-861/861"
    frame = gene_table([result])
    assert list(frame.columns) == list(GENE_COLUMNS)
    # COVERAGE holds the full span; COVERAGE_MAP is the alignment glyph.
    assert frame.iloc[0]["COVERAGE"] == "1-861/861"
    assert set(frame.iloc[0]["COVERAGE_MAP"]) <= {"=", "."}


def test_writer_always_writes_flat_layouts_as_tsv(tmp_path):
    """--format genes must produce a file, even alongside html/json."""
    results = [_result("s1", ["blaKPC-2"])]
    written = write_outputs(results, outdir=tmp_path, formats=["genes", "json"])
    names = {p.name for p in written}
    assert "hydra.genes.tsv" in names
    assert "hydra.json" in names
    content = (tmp_path / "hydra.genes.tsv").read_text()
    assert "\t" in content.splitlines()[0]


def test_writer_honours_every_requested_table_format(tmp_path):
    results = [_result("s1", ["blaKPC-2"])]
    written = write_outputs(results, outdir=tmp_path, formats=["tsv", "csv", "elements"])
    names = {p.name for p in written}
    assert {"hydra.tsv", "hydra.csv", "hydra.elements.tsv"} <= names


# ------------------------------------------------------- upstream header formats
def test_ncbi_cds_header_conversion():
    header = ("AAA16360.1|L11078.1|1|1|stxA2b|stxA2b|Shiga_toxin_Stx2b_subunit_A "
              "L11078.1:177-1136")
    assert ncbi_header(header) == "ncbi~~~stxA2b~~~L11078.1~~~L11078.1:177-1136"


def test_ncbi_cds_header_rejects_short_records():
    assert ncbi_header("something|else") == ""


def test_card_header_conversion():
    header = "gb|GQ343019.1|+|132-1023|ARO:3002999|CblA-1 [mixed culture bacterium AX_gF3SD01_15]"
    assert card_header(header) == ("card~~~CblA-1~~~GQ343019.1~~~"
                                   "mixed culture bacterium AX_gF3SD01_15")


def test_cge_header_splits_from_the_right():
    """Gene names contain underscores, so only the last two fields are structural."""
    assert cge_header("blaNDM-19_1_MF370080", "resfinder", "beta-lactam") == \
        "resfinder~~~blaNDM-19~~~MF370080~~~beta-lactam"
    # PlasmidFinder separates the accession with a double underscore, so the copy
    # number stays on the replicon name - which is how PlasmidFinder names them.
    assert cge_header("pKPC-CAV1321_1__CP011611", "plasmidfinder", "enterobacteriales") == \
        "plasmidfinder~~~pKPC-CAV1321_1~~~CP011611~~~enterobacteriales"


def test_cge_header_keeps_a_descriptive_middle_field_out_of_the_gene_name():
    assert cge_header("repUS46_1_SAP099B017(SAP099B)_GQ900449", "plasmidfinder", "gram") == \
        "plasmidfinder~~~repUS46_1~~~GQ900449~~~gram"


def test_resfinder_copy_suffixes_normalise_away():
    """The copy number is cosmetic: both spellings must match the same locus."""
    assert _normalise_gene("blaNDM-19") == _normalise_gene("blaNDM-19_1")


def test_vfdb_header_conversion():
    header = ("VFG037176(gb|WP_001081735) (plc1) phospholipase C "
              "[Phospholipase C (VF0470) - Exotoxin (VFC0235)] [Acinetobacter baumannii ACICU]")
    assert vfdb_header(header) == ("vfdb~~~plc1~~~WP_001081735~~~phospholipase C "
                                   "[Phospholipase C (VF0470) - Exotoxin]")


def test_a_vfdb_label_without_an_accession_keeps_its_gene_name():
    """120 core records have none, and were reported by record number instead."""
    header = ("VFG037231 (basI) phosphopantetheinyl transferase component "
              "[Acinetobactin (VF0467) - Nutritional/Metabolic factor (VFC0272)] "
              "[Acinetobacter baumannii ACICU]")
    assert vfdb_header(header) == (
        "vfdb~~~basI~~~VFG037231~~~phosphopantetheinyl transferase component "
        "[Acinetobactin (VF0467) - Nutritional/Metabolic factor]")


def test_the_shipped_vfdb_core_set_needs_no_network(tmp_path):
    from hydra_amr.db.fetch import VFDB_DATE, stage
    from hydra_amr.seqio import read_fasta

    staged = stage("vfdb", tmp_path)
    names = [header.split("~~~")[1] for header, _seq in read_fasta(staged / "sequences")]
    assert len(names) == 4912
    assert not [name for name in names if name.startswith("VFG0")]
    assert VFDB_DATE in (staged / "version.txt").read_text(encoding="utf-8")


def test_vfdb_keeps_upstreams_accession_as_a_gene_symbol():
    """VFDB names a record after its accession when no gene symbol is known."""
    header = "VFG000710(gb|AAC38364) (AAC38364) Orf1 [Ler (VF0189) - Regulation (VFC0301)]"
    assert vfdb_header(header) == "vfdb~~~AAC38364~~~AAC38364~~~Orf1 [Ler (VF0189) - Regulation]"


def test_every_database_a_full_install_needs_can_be_fetched():
    for name in ("ncbi", "card", "vfdb", "protein", "resfinder", "plasmidfinder",
                 "pubmlst", "lineage", "species"):
        assert can_fetch(name), name
    # Published only as a landing page, so it still has to be fetched by hand.
    assert not can_fetch("argannot")


# --------------------------------------------------------------------- PubMLST
def _profiles(slug: str, scheme: int = 1) -> str:
    return f"https://rest.pubmlst.org/db/pubmlst_{slug}_seqdef/schemes/{scheme}/profiles_csv"


def test_pubmlst_scheme_name_uses_the_database_slug():
    assert pubmlst_scheme_name("Klebsiella pneumoniae species complex",
                               _profiles("klebsiella")) == "klebsiella"
    assert pubmlst_scheme_name("Enterococcus faecium", _profiles("efaecium")) == "efaecium"


def test_pubmlst_scheme_name_numbers_a_databases_second_scheme():
    assert pubmlst_scheme_name("Acinetobacter baumannii#1",
                               _profiles("abaumannii")) == "abaumannii"
    assert pubmlst_scheme_name("Acinetobacter baumannii#2",
                               _profiles("abaumannii", 2)) == "abaumannii_2"


def test_pubmlst_scheme_name_keeps_the_spelling_already_in_use():
    """The derived name for these differs from what everything else calls them."""
    assert pubmlst_scheme_name("Escherichia coli#1",
                               _profiles("escherichia")) == "ecoli_achtman_4"
    assert pubmlst_scheme_name("Escherichia coli#2", _profiles("ecoli")) == "ecoli"


def test_pubmlst_scheme_name_rejects_an_unparseable_url():
    assert pubmlst_scheme_name("Whatever", "https://example.org/nothing") == ""


@pytest.mark.parametrize("label,expected", [
    ("Escherichia coli#1", ("Escherichia", "coli")),
    ("Klebsiella pneumoniae species complex", ("Klebsiella", "pneumoniae")),
    ("Achromobacter spp.", ("Achromobacter", "")),
    ("Campylobacter jejuni", ("Campylobacter", "jejuni")),
])
def test_pubmlst_organism_parsing(label, expected):
    assert pubmlst_organism(label) == expected


def test_scheme_inherits_its_taxgroup_from_its_species():
    """A scheme name the curated table has never seen must still map to an organism."""
    table = _inherit_organism_by_species({
        "ecoli_achtman_4": SchemeOrganism("Escherichia", "coli", "Escherichia"),
        "escherichia_9": SchemeOrganism("Escherichia", "coli", ""),
    })
    assert table["escherichia_9"].organism == "Escherichia"


def test_species_inheritance_does_not_guess_across_an_ambiguous_genus():
    table = _inherit_organism_by_species({
        "kpneumoniae": SchemeOrganism("Klebsiella", "pneumoniae", "Klebsiella_pneumoniae"),
        "koxytoca": SchemeOrganism("Klebsiella", "oxytoca", "Klebsiella_oxytoca"),
        "kother": SchemeOrganism("Klebsiella", "variicola", ""),
    })
    assert table["kother"].organism == ""


def test_one_unreadable_assembly_does_not_discard_the_rest_of_the_batch(tmp_path):
    """A truncated download in a thousand-genome run must not cost the other 999."""
    good = tmp_path / "good.fasta"
    good.write_text(">contig\nACGTACGTACGTACGT\n")
    bad = tmp_path / "bad.fasta"
    bad.write_text("this is not a FASTA file\n")

    results = {"good": SampleResult(sample="good"), "bad": SampleResult(sample="bad")}
    kept = Pipeline._drop_unreadable(
        Pipeline.__new__(Pipeline), {"good": good, "bad": bad}, results)

    assert set(kept) == {"good"}
    # The skipped sample is still named and carries the reason, so it cannot be
    # mistaken for a genome that was screened and found to carry nothing.
    assert results["bad"].warnings
    assert "not analysed" in results["bad"].warnings[0]
    assert not results["good"].warnings


def test_a_batch_of_entirely_unreadable_assemblies_is_still_an_error(tmp_path):
    bad = tmp_path / "bad.fasta"
    bad.write_text("not a FASTA either\n")
    results = {"bad": SampleResult(sample="bad")}

    with pytest.raises(HydraError):
        Pipeline._drop_unreadable(Pipeline.__new__(Pipeline), {"bad": bad}, results)


def test_one_unreadable_read_set_does_not_discard_the_batch(tmp_path):
    """The case that ended a 25-sample batch: one FASTQ truncated to zero bytes."""
    good_r1 = tmp_path / "good_R1.fastq.gz"
    good_r1.write_bytes(b"")           # contents are not read here, only validated
    bad_r1 = tmp_path / "bad_R1.fastq.gz"
    bad_r1.write_bytes(b"")
    asm = tmp_path / "bad.fasta"
    asm.write_text(">c\nACGT\n")

    results = {"good": SampleResult(sample="good"), "bad": SampleResult(sample="bad")}
    readsets = {
        "good": ReadSet(sample="good", r1=good_r1, single=True),
        "bad": ReadSet(sample="bad", r1=bad_r1, single=True),
    }

    def only_bad_fails(path):
        if path == bad_r1:
            raise HydraError(f"input file is empty: {path}")

    pipeline = Pipeline.__new__(Pipeline)
    import hydra_amr.pipeline as mod
    original = mod.validate_fastq
    mod.validate_fastq = only_bad_fails
    try:
        kept = pipeline._drop_unreadable_reads(readsets, results, {"bad": asm})
    finally:
        mod.validate_fastq = original

    assert set(kept) == {"good"}
    assert results["bad"].warnings and "reads not analysed" in results["bad"].warnings[0]
    # The assembly is still usable, so the sample is not lost -- only its read half.
    assert "the assembly was still screened" in results["bad"].warnings[0]
    assert results["bad"].input_type == "assembly"
    assert not results["good"].warnings


def test_operon_estimate_only_applies_to_rrna_references():
    """An allele fraction on a single-copy gene is a mixed population, not operons."""
    assert is_multicopy_rrna("NZ_CP009828.1@23S_ribosomal_RNA@23S:497114-500039")
    assert is_multicopy_rrna("ACC@16S_rRNA@16S:1-1500")
    # Klebsiella's only catalogued DNA reference, and it has one copy.
    assert not is_multicopy_rrna("NZ_CP054063.1@blaSHV_promoter_region@blaSHV:2645215-2645514")
    assert not is_multicopy_rrna("ACC@pbp4_promoter@pbp4:1-300")
    assert not is_multicopy_rrna("")


def test_genus_disagreement_is_not_a_strong_species_call():
    """A scheme and a sketch naming different genera cannot both be strong evidence.

    The real case: an isolate matched the EnteroBase E. coli scheme at 8/8 exact
    loci while its sketch said Klebsiella pneumoniae at d=0.0210 -- a thousandth
    outside the override threshold -- and was reported as E. coli, confidently.
    """
    identifier = SpeciesIdentifier.__new__(SpeciesIdentifier)
    identifier.scheme_table = {
        "ecoli": SchemeOrganism("Escherichia", "coli", "Escherichia"),
    }
    identifier.sketches = []
    mlst = MlstCall(scheme="ecoli", sequence_type="43", loci_found=8, loci_total=8)
    sketch = SpeciesCall(name="Klebsiella pneumoniae", genus="Klebsiella",
                         species="pneumoniae", confidence="good", distance=0.0210)

    call = identifier.identify("s", mlst, assembly=None, sketch=sketch)

    # The sketch wins the genus: it compares the whole genome, the scheme eight loci.
    assert call.genus == "Klebsiella"
    assert call.name == "Klebsiella pneumoniae"
    # And it does not inherit the rejected call's organism catalogue.
    assert call.organism != "Escherichia"
    assert "cannot outvote" in call.evidence


def test_agreeing_scheme_and_sketch_stay_strong():
    identifier = SpeciesIdentifier.__new__(SpeciesIdentifier)
    identifier.scheme_table = {
        "klebsiella": SchemeOrganism("Klebsiella", "pneumoniae", "Klebsiella_pneumoniae"),
    }
    identifier.sketches = []
    mlst = MlstCall(scheme="klebsiella", sequence_type="101", loci_found=7, loci_total=7)
    sketch = SpeciesCall(name="Klebsiella pneumoniae", genus="Klebsiella",
                         species="pneumoniae", confidence="strong", distance=0.0036)

    call = identifier.identify("s", mlst, assembly=None, sketch=sketch)

    assert call.confidence == "strong"
    assert "genus disagreement" not in call.evidence


class _StubStore:
    """Just enough DatabaseStore for scheme selection."""

    def __init__(self, installed):
        self._installed = set(installed)

    def is_installed(self, name):
        return name in self._installed

class _StubProfiles:
    """Just enough of SchemeProfiles to exercise scheme selection."""

    def __init__(self, loci_by_scheme, profiles=None):
        self._loci = loci_by_scheme
        self._profiles = profiles or {}

    def loci(self, scheme):
        return self._loci.get(scheme, [])

    def load(self, scheme):
        # Real SchemeProfiles.load returns (loci, profile_table, extra_columns).
        return self._loci.get(scheme, []), self._profiles.get(scheme, {}), {}


def _exact(locus, allele):
    return LocusHit(locus=locus, allele=allele, identity=100.0, coverage=100.0, bitscore=1000.0)


def test_the_scheme_for_the_sketched_genus_is_always_evaluated():
    """A mixed assembly can score full marks on a neighbouring genus's scheme.

    Ranking is by exact loci. A contaminated Klebsiella isolate loses exact loci in
    the klebsiella scheme while still matching the EnteroBase E. coli scheme at 8/8,
    so the scheme for the genus the sketch actually found never reached the
    shortlist and could not be preferred over the one that outranked it.
    """
    typer = MlstTyper.__new__(MlstTyper)
    typer.profiles = _StubProfiles({
        "ecoli": ["dinB", "icdA", "pabB", "polB", "putP", "trpA", "trpB", "uidA"],
        "klebsiella": ["gapA", "infB", "mdh", "pgi", "phoE", "rpoB", "tonB"],
    })
    typer._scheme_genus = {"ecoli": "Escherichia", "klebsiella": "Klebsiella"}

    found = {
        # Full marks on the wrong genus...
        "ecoli": {l: _exact(l, "9") for l in typer.profiles.loci("ecoli")},
        # ...and two loci short on the right one, so it ranks below.
        "klebsiella": {l: _exact(l, "1") for l in typer.profiles.loci("klebsiella")[:5]},
    }

    without_genus = typer._call_sample(found, None, "")
    with_genus = typer._call_sample(found, None, "Klebsiella")

    assert without_genus.scheme == "ecoli"      # what ranking alone gives
    assert with_genus.scheme == "klebsiella"    # what the sketched genus should give


def test_mgrb_disruption_is_reported_only_for_the_organisms_it_applies_to():
    """Losing mgrB confers colistin resistance in Klebsiella and nowhere else here.

    A short alignment to a 47-residue protein is easy to come by; what makes it
    mean something is the organism it came from.
    """
    # Klebsiella, truncated: the case this exists for.
    assert loss_of_function_call("mgrB", "Klebsiella_pneumoniae", 64.0, 87.0)
    assert loss_of_function_call("mgrB", "Klebsiella_oxytoca", 50.0, 95.0)

    # Same alignment, an organism the rule says nothing about.
    assert not loss_of_function_call("mgrB", "Escherichia", 64.0, 87.0)
    assert not loss_of_function_call("mgrB", "Staphylococcus_aureus", 64.0, 87.0)
    # No species call at all is not a licence to guess.
    assert not loss_of_function_call("mgrB", None, 64.0, 87.0)
    assert not loss_of_function_call("mgrB", "", 64.0, 87.0)


def test_an_intact_or_barely_aligned_mgrb_is_not_a_disruption():
    # Intact: the gene is there and says nothing.
    assert not loss_of_function_call("mgrB", "Klebsiella_pneumoniae", 95.0, 99.0)
    assert not loss_of_function_call("mgrB", "Klebsiella_pneumoniae", 90.0, 99.0)
    # Too short to be a credible alignment to a 47-residue protein.
    assert not loss_of_function_call("mgrB", "Klebsiella_pneumoniae", 12.0, 99.0)
    # Long enough but a poor match: more likely a different protein.
    assert not loss_of_function_call("mgrB", "Klebsiella_pneumoniae", 64.0, 55.0)
    # A gene with no loss-of-function rule never qualifies.
    assert not loss_of_function_call("blaKPC", "Klebsiella_pneumoniae", 64.0, 99.0)


def test_porins_need_a_higher_identity_floor_than_mgrb():
    """ompK35 and ompK36 are ~58% identical and each aligns to the other's reference
    over its full length. At mgrB's 80% floor a paralogous full-length hit masks a
    real truncation and both genes read as intact in every genome."""
    from hydra_amr.engines.protein import LOSS_OF_FUNCTION
    assert LOSS_OF_FUNCTION["ompK35"]["min_identity"] == 90.0
    assert LOSS_OF_FUNCTION["ompK36"]["min_identity"] == 90.0
    # A paralogue-grade match is not a call, however truncated it looks.
    assert not loss_of_function_call("ompK35", "Klebsiella_pneumoniae", 60.0, 58.0)
    # The real gene, truncated, is.
    assert loss_of_function_call("ompK35", "Klebsiella_pneumoniae", 74.7, 100.0)


def test_pmrb_and_acrr_are_in_the_catalogue_with_the_calls_the_tools_make():
    """Two calls the reference tools make that Hydra used to miss.

    Kleborate reports a 1 bp insertion in HS11286's pmrB as
    ``pmrB:p.Gly20fs``; AMRFinderPlus reports EC958's acrR frameshift as
    ``acrR_F180LfsTer3``. Neither was a deliberate exclusion -- the engine
    already knew Kleborate's name for the pmrB locus and the catalogue already
    curates substitutions in both genes -- the genes were simply absent from
    this table, so no genome could ever produce the call. Adding them closes
    that gap generally: the rule is per organism, as every rule here is, and
    nothing in it names a genome.
    """
    from hydra_amr.engines.protein import LOSS_OF_FUNCTION

    # pmrB: the sensor kinase of PmrAB, scoped to the complex Kleborate types.
    assert LOSS_OF_FUNCTION["pmrB"]["class"] == "COLISTIN"
    assert LOSS_OF_FUNCTION["pmrB"]["subclass"] == "COLISTIN"
    assert loss_of_function_call("pmrB", "Klebsiella_pneumoniae", 60.0, 99.0)
    assert loss_of_function_call("pmrB", "Klebsiella_variicola", 60.0, 99.0)
    # The catalogue curates pmrB substitutions for four more taxgroups, but a
    # loss-of-function call has not been validated in them, so it must not fire.
    for elsewhere in ("Escherichia", "Salmonella", "Pseudomonas_aeruginosa",
                      "Acinetobacter_baumannii"):
        assert not loss_of_function_call("pmrB", elsewhere, 60.0, 99.0), elsewhere

    # acrR: the AcrAB-TolC repressor, with the class the AMRFinderPlus mutation
    # catalogue gives acrR for this taxgroup, so a broken acrR is annotated
    # exactly as a catalogued substitution in acrR would be.
    assert LOSS_OF_FUNCTION["acrR"]["class"] == "MULTIDRUG"
    assert LOSS_OF_FUNCTION["acrR"]["subclass"] == (
        "AMPICILLIN/CHLORAMPHENICOL/FLUOROQUINOLONE/RIFAMPIN/TETRACYCLINE")
    assert loss_of_function_call("acrR", "Escherichia", 83.3, 100.0)
    # Not in Klebsiella: the catalogue curates acrR there under tigecycline, but
    # ramR already covers that pathway and the call is not validated for it.
    assert not loss_of_function_call("acrR", "Klebsiella_pneumoniae", 83.3, 100.0)

    # Both need a porin-grade identity floor: acrR sits in the TetR/AcrR family
    # alongside ramR and envR, and pmrB alongside the other sensor kinases.
    for gene in ("pmrB", "acrR"):
        assert LOSS_OF_FUNCTION[gene]["min_identity"] == 90.0, gene
        assert not loss_of_function_call(gene, "Klebsiella_pneumoniae", 60.0, 58.0)


def test_every_loss_of_function_rule_is_organism_scoped_and_classed():
    from hydra_amr.engines.protein import LOSS_OF_FUNCTION
    for gene, rule in LOSS_OF_FUNCTION.items():
        assert rule["organisms"], gene
        assert rule["class"] and rule["subclass"], gene
        assert 0 < rule["min_partial_coverage"] < rule["intact_coverage"] <= 100, gene
        # None of them may fire outside the organisms they were established in.
        assert not loss_of_function_call(gene, "Staphylococcus_aureus", 60.0, 99.0)
        assert not loss_of_function_call(gene, None, 60.0, 99.0)


def test_element_schemes_are_scoped_to_their_genera():
    """SCCmec means something in a staphylococcus and nothing anywhere else.

    Every S. aureus carries the orfX flank the cassette integrates into, and it
    alone covers ~21% of the nearest reference. Running the scheme on an organism
    it was not defined for would be reading a flank and calling it a cassette.
    """
    typer = CassetteTyper.__new__(CassetteTyper)
    typer.store = _StubStore(installed={"sccmec"})

    staph = SpeciesCall(name="Staphylococcus aureus", genus="Staphylococcus")
    kleb = SpeciesCall(name="Klebsiella pneumoniae", genus="Klebsiella")
    assert [s.name for s in typer.applicable(staph)] == ["SCCmec"]
    assert typer.applicable(kleb) == []
    assert typer.applicable(None) == []
    assert typer.applicable(SpeciesCall()) == []


def test_a_scheme_whose_database_is_missing_is_skipped():
    typer = CassetteTyper.__new__(CassetteTyper)
    typer.store = _StubStore(installed=set())
    staph = SpeciesCall(name="Staphylococcus aureus", genus="Staphylococcus")
    assert typer.applicable(staph) == []


def test_coverage_merges_overlapping_alignments():
    from hydra_amr.typing.cassette import _coverage
    # Two alignments meeting end to end cover the whole reference once, not twice.
    assert _coverage([(1, 50), (51, 100)], 100) == 100.0
    # Overlap is not counted twice.
    assert _coverage([(1, 60), (40, 100)], 100) == 100.0
    assert _coverage([(1, 25)], 100) == 25.0
    assert _coverage([], 100) == 0.0
    assert _coverage([(1, 10)], 0) == 0.0


def test_below_the_coverage_floor_is_reported_as_absent_not_as_a_type():
    from hydra_amr.typing.cassette import SCHEMES
    typer = CassetteTyper.__new__(CassetteTyper)
    scheme = SCHEMES["SCCmec"]
    # 21% is what a methicillin-susceptible genome covers: the shared flank.
    call = typer._call(scheme, {"ref1": [(1, 2100)]}, {"ref1": 10000},
                       {"ref1": {"gene": "II(2A)", "accession": "D86934.2"}})
    assert call.call == "none"
    assert "coverage floor" in call.note
    # A real cassette clears it and reports the type the database carries.
    call = typer._call(scheme, {"ref1": [(1, 9800)]}, {"ref1": 10000},
                       {"ref1": {"gene": "II(2A)", "accession": "D86934.2"}})
    assert call.call == "II(2A)"
    assert "D86934.2" in call.note


class _StubUpdateStore:
    """A store whose downloads are recorded rather than performed."""

    def __init__(self, installed, fail=()):
        self.root = Path("/tmp/nowhere")
        self._installed = dict(installed)
        self._fail = set(fail)
        self.downloaded = []

    def installed(self):
        return self._installed

    def download(self, name, force=False):
        if name in self._fail:
            raise HydraError(f"{name} is unreachable")
        self.downloaded.append((name, force))


def _update_args(names=(), dry_run=False):
    return SimpleNamespace(names=list(names), dry_run=dry_run)


def test_db_update_never_runs_on_its_own_and_dry_run_changes_nothing():
    """Updating is a decision. A database that changes underneath a study changes
    its results, so Hydra only reaches the network when asked."""
    from hydra_amr.cli import _update
    store = _StubUpdateStore({"ncbi": {"installed": "2026-01-01"},
                              "card": {"installed": "2026-01-01"}})
    assert _update(store, _update_args(dry_run=True)) == 0
    assert store.downloaded == []


def test_db_update_refreshes_only_what_has_an_upstream_source():
    """A database imported from a local conda environment has no upstream to poll;
    saying so beats failing on it."""
    from hydra_amr.cli import _update
    store = _StubUpdateStore({"ncbi": {}, "megares": {}})   # megares: import-only
    assert _update(store, _update_args()) == 0
    assert [n for n, _ in store.downloaded] == ["ncbi"]
    assert all(force for _, force in store.downloaded)


def test_db_update_reports_failures_and_leaves_the_rest_alone():
    from hydra_amr.cli import _update
    store = _StubUpdateStore({"ncbi": {}, "card": {}}, fail={"card"})
    assert _update(store, _update_args()) == 1
    assert [n for n, _ in store.downloaded] == ["ncbi"]


def test_db_update_with_nothing_installed_says_so():
    from hydra_amr.cli import _update
    assert _update(_StubUpdateStore({}), _update_args()) == 1


def test_report_overlaps_keeps_a_hit_contained_inside_another():
    """--report-overlaps says every overlapping hit, and a contained hit is one.

    Overlap is measured against a hit's own length, so any fraction <= 1.0 still
    discards the contained one. PlasmidFinder's Col replicons are ~120 bp and
    near-identical: Col(pHAD28) sits wholly inside ColRNAI at the same locus, and
    abricate reports both.
    """
    from hydra_amr.engines.blast import deduplicate
    # (span, gene) - the second is entirely inside the first.
    hits = [((100, 231), "ColRNAI"), ((115, 231), "Col(pHAD28)")]
    kept = deduplicate(
        hits, key_span=lambda h: h[0], key_seq=lambda h: "contig1",
        key_score=lambda h: 1.0, overlap_fraction=1.0)
    # At 1.0 the contained hit is still dropped -- which is why the screen path
    # cannot simply raise the fraction and must skip de-duplication instead.
    assert [g for _, g in kept] == ["ColRNAI"]


def test_dedup_still_collapses_one_locus_reported_as_two_alleles():
    """The default path must keep folding blaTEM-1A/blaTEM-1B into one call."""
    from hydra_amr.engines.blast import deduplicate
    hits = [((100, 900), "blaTEM-1A"), ((100, 900), "blaTEM-1B")]
    kept = deduplicate(
        hits, key_span=lambda h: h[0], key_seq=lambda h: "contig1",
        key_score=lambda h: 1.0, key_tiebreak=lambda h: h[1], overlap_fraction=0.5)
    assert len(kept) == 1


def test_numbered_variants_of_one_marker_collapse_to_their_best_allele():
    """rmpA2's scheme holds 52 truncation variants of a single marker.

    Joining them all produced a 700-character cell naming nothing, on 24 of 667
    genomes. One marker gets one call: the best-scoring variant.
    """
    from hydra_amr.typing.lineage import _best_per_marker, _marker_stem
    assert _marker_stem("delete_rmpA_12") == "delete_rmpA"
    groups = [(f"delete_rmpA_{i}", (f"allele{i}", 90.0 + i, 100.0)) for i in range(1, 6)]
    collapsed = _best_per_marker(groups)
    assert len(collapsed) == 1
    assert collapsed[0][1][0] == "allele5"          # highest identity wins


def test_distinct_markers_are_not_collapsed_together():
    """ybtS and ybtX are different markers and must both be reported."""
    from hydra_amr.typing.lineage import _best_per_marker, _marker_stem
    groups = [("ybtS", ("ybtS", 99.0, 100.0)), ("ybtX", ("ybtX", 98.0, 100.0)),
              ("irp2", ("irp2", 97.0, 100.0))]
    assert len(_best_per_marker(groups)) == 3
    # A serotype antigen carries no underscore and is never rewritten.
    assert _marker_stem("O121") == "O121"
    assert _marker_stem("H7") == "H7"


def test_readme_performance_block_matches_metrics():
    """The README table is generated, so a hand-edited number fails here.

    A figure caption once read 120,380 gene calls while the table above it read
    116,381, because both were typed by hand from the same run and only one was
    updated. Both are now rendered from docs/metrics.json, and this is the check
    that keeps them that way.
    """
    root = Path(__file__).resolve().parent.parent
    sync = root / "tools" / "sync_readme.py"
    metrics = root / "docs" / "metrics.json"
    readme = root / "README.md"
    if not (sync.exists() and metrics.exists()):
        pytest.skip("metrics tooling not installed in this checkout")
    result = subprocess.run(
        [sys.executable, str(sync), str(metrics), str(readme), "--check"],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr or result.stdout


def test_banner_is_drawn_square_and_carries_the_credit():
    """The logo and wordmark are hand-drawn, so a stray character shows up here."""
    from hydra_amr import __author__, __organisation__, banner
    plain = banner.render(colour=False)
    art, _, byline = plain.partition("\n\n")
    rows = art.split("\n")
    assert len(rows) == 5
    # Both drawings are rectangular, so the two blocks stay in their columns.
    for row, logo, mark in zip(rows, banner._LOGO, banner._WORDMARK):
        assert row.startswith("  " + logo)
        assert row.rstrip() == f"  {logo}   {mark}".rstrip()
    assert {len(line) for line in banner._LOGO} == {17}
    assert {len(line) for line in banner._WORDMARK} == {33}
    assert __author__ in byline and __organisation__ in byline
    assert "\033" not in plain


def test_banner_colour_is_opt_in_and_always_closed():
    from hydra_amr import banner
    coloured = banner.render(colour=True)
    assert "\033[36m" in coloured and "\033[1m" in coloured
    # Every colour opened is closed again, or the rest of the terminal inherits it.
    assert coloured.count("\033[0m") == (coloured.count("\033[36m")
                                         + coloured.count("\033[1m")
                                         + coloured.count("\033[2m"))


def test_banner_never_reaches_stdout(capsys, monkeypatch):
    """`hydra screen --stdout` pipes a TSV table; a banner in it would corrupt it."""
    from hydra_amr import banner
    monkeypatch.delenv("HYDRA_NO_BANNER", raising=False)
    banner.show()
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Lorenzin" in captured.err

    banner.show(enabled=False)
    assert capsys.readouterr().err == ""

    monkeypatch.setenv("HYDRA_NO_BANNER", "1")
    banner.show()
    assert capsys.readouterr().err == ""


def test_attribution_is_single_sourced():
    """One name, spelled the same way in the package, the licence and the citation."""
    from hydra_amr import __author__, __organisation__, banner
    assert banner.AUTHOR == __author__ and banner.ORGANISATION == __organisation__
    assert banner.CREDIT == f"{__author__}, {__organisation__}"
    root = Path(__file__).resolve().parent.parent
    for name in ("README.md", "LICENSE", "CITATION.cff", "pyproject.toml"):
        path = root / name
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        assert "Lorenzin" in text, f"{name} does not name the author"


#: One codon per residue, enough to build a query by hand.
_BACK = {"M": "ATG", "K": "AAA", "R": "CGT", "N": "AAT", "I": "ATT", "L": "CTG",
         "A": "GCA", "V": "GTT", "G": "GGT", "E": "GAA", "Y": "TAT", "P": "CCG",
         "S": "AGC", "T": "ACC", "H": "CAT", "W": "TGG", "D": "GAT", "F": "TTT",
         "*": "TAA"}


def _dna(peptide):
    return "".join(_BACK[aa] for aa in peptide)


def test_frameshift_at_the_start_is_found_without_a_second_alignment():
    """ompK35 broken at codon 12 aligns from residue 15 at 100% identity.

    blastx never reports the 14-residue N-terminal fragment, so there is no
    second alignment to compare frames with and the gene reads as intact. The
    lesion is that those residues are still in the DNA, one base out of step.
    """
    from hydra_amr.engines.protein import edge_frameshift
    head, body = "MMKRNILAVVIP", "ALLVAGAANAAEIYNK"
    reference = head + body
    # One extra base between the two halves: the head is now out of frame.
    query = "GGGGGG" + _dna(head) + "G" + _dna(body)
    start = len("GGGGGG") + len(_dna(head)) + 1 + 1        # 1-based, body only
    hsp = _hsp(qstart=start, qend=start + 3 * len(body) - 1,
               sstart=len(head) + 1, send=len(reference), slen=len(reference))
    assert edge_frameshift(reference, query, hsp) == "N"

    # Without the inserted base the head is in frame: an intact gene whose
    # N-terminus simply went unaligned, which must not be reported.
    intact = "GGGGGG" + _dna(head) + _dna(body)
    start = len("GGGGGG") + len(_dna(head)) + 1
    hsp = _hsp(qstart=start, qend=start + 3 * len(body) - 1,
               sstart=len(head) + 1, send=len(reference), slen=len(reference))
    assert edge_frameshift(reference, intact, hsp) == ""


def test_frameshift_at_the_end_needs_novel_sequence_before_the_stop():
    """ramR frameshifted at residue 179 of 193 stops 8 residues short.

    The missing residues are not out of frame here -- they are gone. What marks
    the lesion is that translating on reads sequence that is not the
    reference's and then stops. A gene whose last residues are merely absent is
    a short allele, not a disruption.
    """
    from hydra_amr.engines.protein import edge_frameshift
    body, tail = "MKRNILAVVIPALLVAGAA", "LGFEAMWHALHEADA"
    reference = body + tail
    broken = _dna(body) + _dna("RHVARPA") + _dna("*") + "GGGGGG"
    hsp = _hsp(qstart=1, qend=3 * len(body), sstart=1, send=len(body),
               slen=len(reference))
    assert edge_frameshift(reference, broken, hsp) == "C"

    # Same truncation point, but the stop follows immediately with nothing
    # novel in between: a shorter allele, and not reported.
    short = _dna(body) + _dna("*") + "GGGGGG"
    assert edge_frameshift(reference, short, hsp) == ""


def test_edge_frameshift_reads_the_minus_strand_in_gene_orientation():
    """The flanks of a gene on the reverse strand lie the other way round."""
    from hydra_amr.engines.protein import edge_frameshift
    from hydra_amr.utils import revcomp
    head, body = "MMKRNILAVVIP", "ALLVAGAANAAEIYNK"
    reference = head + body
    forward = "GGGGGG" + _dna(head) + "G" + _dna(body)
    query = revcomp(forward)
    # The body now runs from high coordinates down to low ones.
    length = len(forward)
    lo = length - (len("GGGGGG") + len(_dna(head)) + 1 + 3 * len(body)) + 1
    hi = lo + 3 * len(body) - 1
    hsp = _hsp(qstart=hi, qend=lo, sstart=len(head) + 1, send=len(reference),
               slen=len(reference))
    assert edge_frameshift(reference, query, hsp) == "N"

    # And the other end of a reverse-strand gene, which lies at lower
    # coordinates than the alignment rather than higher ones.
    body, tail = "MKRNILAVVIPALLVAGAA", "LGFEAMWHALHEADA"
    reference = body + tail
    forward = _dna(body) + _dna("RHVARPA") + _dna("*") + "GGGGGG"
    query = revcomp(forward)
    hi = len(forward)
    hsp = _hsp(qstart=hi, qend=hi - 3 * len(body) + 1, sstart=1, send=len(body),
               slen=len(reference))
    assert edge_frameshift(reference, query, hsp) == "C"


def test_edge_frameshift_will_not_read_a_gene_that_is_in_pieces():
    """The test is for a fragment blastx could not score, not for a broken gene.

    A locus aligning over 46 of 359 residues was called frameshifted because a
    six-residue probe turned up somewhere in 900 bases of flank. Anything that
    long would have been reported as its own alignment, and frameshifted()
    would have had two frames to compare; past the bound the unaligned part
    belongs to the truncation rule.
    """
    from hydra_amr.engines.protein import edge_frameshift
    head = "MMKRNILAVVIP" + "GESTPAYKLMNV" * 8      # 108 residues, far too long
    body = "ALLVAGAANAAEIYNK"
    reference = head + body
    query = "GGGGGG" + _dna(head) + "G" + _dna(body)
    start = len("GGGGGG") + len(_dna(head)) + 1 + 1
    hsp = _hsp(qstart=start, qend=start + 3 * len(body) - 1,
               sstart=len(head) + 1, send=len(reference), slen=len(reference))
    assert edge_frameshift(reference, query, hsp) == ""
    # The same lesion within the bound is still reported.
    assert edge_frameshift(reference, query, hsp, max_missing=120) == "N"


def test_read_fasta_subset_skips_what_it_was_not_asked_for(tmp_path):
    """The query batch holds every contig in the run; the caller wants three."""
    from hydra_amr.seqio import read_fasta_subset
    path = tmp_path / "batch.fna"
    path.write_text(">s1 first contig\nACGT\nACGT\n>s2 second\nTTTT\n>s3\nGGGG\n")
    assert read_fasta_subset(path, {"s1", "s3"}) == {"s1": "ACGTACGT", "s3": "GGGG"}
    # The last record is kept when it is wanted, and nothing is returned when
    # nothing is asked for.
    assert read_fasta_subset(path, {"s3"}) == {"s3": "GGGG"}
    assert read_fasta_subset(path, set()) == {}
