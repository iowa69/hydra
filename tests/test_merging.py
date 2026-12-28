"""Pieces of a gene are not joined across inserted sequence (HYDRA-WIN PATCH 6).

Upstream merged every HSP of one reference within about twice its length plus
5 kb, so the two halves of a blaZ split by a 5.5 kb insertion became one
"complete" blaZ, and the aac(6')-Ie/aph(2'')-Ia gene that *was* the insertion
fell inside it and was filed as a duplicate of it. AMRFinderPlus never joins
them: it reports the larger piece as partial.
"""

from __future__ import annotations

from pathlib import Path

from hydra_amr.engines.blast import MAX_HSP_GAP, Hsp, merge_hsps


def _hsp(qstart, qend, sstart, send, slen=846):
    length = send - sstart + 1
    return Hsp(qseqid="contig_1", sseqid="blaZ", pident=100.0, length=length, mismatch=0,
               gapopen=0, qstart=qstart, qend=qend, sstart=sstart, send=send, evalue=1e-100,
               bitscore=2.0 * length, slen=slen, qlen=100_000, gaps=0, nident=length,
               strand="+")


def test_pieces_split_by_an_insertion_stay_apart():
    # As AMRFinderPlus reports it: the larger piece, as a partial gene.
    merged = merge_hsps([_hsp(7691, 8089, 1, 399), _hsp(13656, 14102, 400, 846)])
    assert [(m.query_start, round(m.coverage_pct)) for m in merged] == [(13656, 53)]


def test_pieces_that_touch_are_one_gene():
    # blastx splits a frameshifted gene into two adjacent HSPs; that is one locus.
    merged = merge_hsps([_hsp(1000, 1398, 1, 399), _hsp(1400, 1846, 400, 846)])
    assert [round(m.coverage_pct) for m in merged] == [100]


def test_the_gap_allowed_is_small():
    assert MAX_HSP_GAP <= 60


def test_amrprot_reference_length_excludes_the_stop_codon(tmp_path, monkeypatch):
    """AMRFinderPlus's own reference length does not count the stop codon.

    Every AMRProt sequence ends with '*'. Importing it verbatim made the stored
    length one too long, and that length is what every protein coverage is
    divided by: tet(A) read 74.25% where the real amrfinder reads 74.44% over
    the very same 297 residues.
    """
    from hydra_amr.db import manager

    source = tmp_path / "src"
    source.mkdir()
    (source / "AMRProt.fa").write_text(
        ">WP_000804063.1|1|1|tet(A)|TETA|efflux_pump|1|TETRACYCLINE|TETRACYCLINE|"
        "tetracycline_efflux_MFS_transporter_Tet(A)\n" + "M" * 399 + "*\n",
        encoding="utf-8")
    (source / "fam.tsv").write_text("#node_id\tparent_node_id\n", encoding="utf-8")

    monkeypatch.setattr(manager, "makeblastdb", lambda *a, **k: None)
    store = manager.DatabaseStore(tmp_path / "db")
    monkeypatch.setattr(store, "record", lambda *a, **k: None)
    store._import_prot(manager.DATABASES["protein"], source)

    meta = (tmp_path / "db" / "prot" / "protein" / "meta.tsv").read_text(encoding="utf-8")
    header, row = [line.split("\t") for line in meta.splitlines()[:2]]
    stored = dict(zip(header, row))
    assert stored["length"] == "399", "the stop codon must not be counted"
    assert stored["gene"] == "tet(A)"

    kept = (tmp_path / "db" / "prot" / "protein" / "AMRProt.fa").read_text(encoding="utf-8")
    assert "*" not in kept

    covered = 297                      # the residues amrfinder and Hydra agree on
    assert round(100 * covered / int(stored["length"]), 2) == 74.44


def test_an_old_install_has_its_protein_lengths_repaired(tmp_path, monkeypatch):
    """The stop-codon fix reached new installs only, so old ones keep the bias.

    Every protein coverage is divided by the stored length, so a store built
    before the strip reads a reference as PARTIAL where AMRFinderPlus reads
    COMPLETE. The installed AMRProt.fa is the copy the lengths were taken from,
    so the repair needs no download: a store whose sequences still end in "*"
    is exactly the stale case.
    """
    from hydra_amr.db import manager

    prot = tmp_path / "db" / "prot" / "amrfinderplus"
    prot.mkdir(parents=True)
    # An old store: sequence keeps its stop codon, length counts it.
    (prot / "AMRProt.fa").write_text(f">afp_000000\n{'M' * 399}*\n", encoding="utf-8")
    (prot / "meta.tsv").write_text(
        "seqid\tgene\taccession\tproduct\tclass\tsubclass\telement_type\t"
        "element_subtype\tfam_id\treportable\tfusion_part\tfusion_total\t"
        "length\tpart_of_gene\n"
        "afp_000000\ttet(A)\tWP_000804063.1\ttetA\tTETRACYCLINE\tTETRACYCLINE\t"
        "AMR\tAMR\t1\t1\t\t\t400\t\n", encoding="utf-8")

    built: list = []
    monkeypatch.setattr(manager, "makeblastdb", lambda *a, **k: built.append(a))
    store = manager.DatabaseStore(tmp_path / "db")

    assert store.repair_protein_lengths() == 1
    assert store.load_meta(prot / "meta.tsv")["afp_000000"]["length"] == "399"
    assert "*" not in (prot / "AMRProt.fa").read_text(encoding="utf-8")
    assert built, "the BLAST database must be rebuilt from the corrected FASTA"

    # Idempotent: a repaired store no longer meets the condition.
    assert store.repair_protein_lengths() == 0


def test_the_repair_finds_the_store_where_the_manifest_says_it_is(tmp_path, monkeypatch):
    """Stores have been written to prot/protein since the database was renamed.

    The repair looked only in prot/amrfinderplus, so it never ran for them.
    A reference can also end in two stops, and both have to go.
    """
    from hydra_amr.db import manager

    root = tmp_path / "db"
    prot = root / "prot" / "protein"
    prot.mkdir(parents=True)
    (prot / "AMRProt.fa").write_text(
        f">afp_000000\n{'M' * 399}*\n>afp_000001\n{'M' * 100}**\n", encoding="utf-8")
    columns = ("seqid", "gene", "accession", "product", "class", "subclass", "element_type",
               "element_subtype", "fam_id", "reportable", "fusion_part", "fusion_total",
               "length", "part_of_gene")
    rows = ["\t".join(["afp_000000"] + ["x"] * 11 + ["400", ""]),
            "\t".join(["afp_000001"] + ["x"] * 11 + ["102", ""])]
    (prot / "meta.tsv").write_text("\n".join(["\t".join(columns), *rows]) + "\n",
                                   encoding="utf-8")
    monkeypatch.setattr(manager, "makeblastdb", lambda *a, **k: None)
    store = manager.DatabaseStore(root)
    store.record("protein", kind="prot", path=str(Path("prot") / "protein"))

    assert store.protein_lengths_are_stale()
    assert store.repair_protein_lengths() == 2
    meta = store.load_meta(prot / "meta.tsv")
    assert (meta["afp_000000"]["length"], meta["afp_000001"]["length"]) == ("399", "100")
    assert not store.protein_lengths_are_stale()
    assert store.repair_protein_lengths() == 0


def test_every_vendored_patch_is_recorded_and_every_record_is_real():
    """The marker in the code and the entry in docs/engine-changes.txt must agree.

    The discipline is that an edit to the vendored engine carries a
    "HYDRA-WIN PATCH n" comment and an entry n in docs/engine-changes.txt explaining it.
    Two patches once reached the code with no entry, which is how a vendored
    fork quietly becomes undocumented, so the correspondence is checked here
    rather than relied on.
    """
    import re

    src = Path(__file__).resolve().parent.parent / "src"
    vendored = src.parent / "docs" / "engine-changes.txt"

    in_code = set()
    for path in src.rglob("*.py"):
        for number in re.findall(r"HYDRA-WIN PATCH (\d+)", path.read_text(encoding="utf-8")):
            in_code.add(int(number))

    text = vendored.read_text(encoding="utf-8")
    recorded = {int(n) for n in re.findall(r"^(\d+)\.", text, re.MULTILINE)}

    assert in_code, "no patch markers found; the search is looking in the wrong place"
    assert in_code - recorded == set(), (
        f"patched but not recorded in docs/engine-changes.txt: {sorted(in_code - recorded)}")
    # Entries 1 and 2 predate the numbered comments and describe whole files.
    assert recorded - in_code <= {1, 2}, (
        f"recorded in docs/engine-changes.txt but not in the code: {sorted(recorded - in_code)}")


def _kpc_hsp(qstart, qend, sstart, send):
    """One blastx HSP of blaKPC-2, identical to the reference over its span."""
    from hydra_amr.engines.blast import Hsp

    length = send - sstart + 1
    return Hsp(qseqid="c1", sseqid="blaKPC-2", pident=100.0, length=length,
               mismatch=0, gapopen=0, qstart=qstart, qend=qend,
               sstart=sstart, send=send, evalue=1e-99, bitscore=length * 2.0,
               slen=293, qlen=5000, gaps=0, nident=length, strand="+",
               qseq="A" * length, sseq="A" * length)


def test_a_gene_split_across_two_reading_frames_is_not_an_exact_allele():
    """merge_hsps groups by (query, subject, strand), not by reading frame.

    A gene carrying a frameshift splits into two blastx HSPs that are each 100%
    identical and together cover the reference end to end, so the merged hit
    carries identity 100.0, coverage 100.0 and n_hsps 2. Testing only identity
    and coverage therefore called it EXACTX / COMPLETE under the exact allele
    name - for blaKPC-2, an identical-to-reference carbapenemase that does not
    work.
    """
    from hydra_amr.engines.blast import merge_hsps
    from hydra_amr.engines.protein import _is_exact

    # qstart 101 is frame 2 and qstart 552 is frame 3: a genuine frameshift.
    assert (101 - 1) % 3 != (552 - 1) % 3
    split = merge_hsps([_kpc_hsp(101, 550, 1, 150), _kpc_hsp(552, 1000, 151, 293)],
                       query_scale=3.0)[0]

    assert split.n_hsps == 2
    assert split.identity_pct >= 99.999 and split.coverage_pct >= 99.999, \
        "the merged hit really does look perfect on identity and coverage alone"
    assert not _is_exact(split), "two frames is not an exact allele match"


def test_a_single_clean_block_is_still_an_exact_allele():
    """The fix must not cost the EXACTX call it was protecting."""
    from hydra_amr.engines.blast import merge_hsps
    from hydra_amr.engines.protein import _is_exact

    whole = merge_hsps([_kpc_hsp(101, 979, 1, 293)], query_scale=3.0)[0]

    assert whole.n_hsps == 1
    assert _is_exact(whole)


def _lof_hsp(qstart, qend, sstart, send, strand="+", bitscore=None):
    """One blastx alignment of mgrB, as _loss_of_function sees them."""
    from hydra_amr.engines.blast import Hsp

    length = abs(send - sstart) + 1
    return Hsp(qseqid="q", sseqid="mgrB", pident=99.0, length=length, mismatch=0,
               gapopen=0, qstart=qstart, qend=qend, sstart=sstart, send=send,
               evalue=1e-9, bitscore=bitscore or length * 2.0, slen=47,
               qlen=300_000, gaps=0, nident=length, strand=strand,
               qseq="A" * length, sseq="A" * length)


def test_one_orf_seen_from_two_chunks_is_not_a_frameshift():
    """query_frame read chunk-local coordinates.

    build_query_batch splits a contig over 300 kb into chunks stepping 280,000
    bp, and 280000 % 3 == 1, so the very same ORF reports one reading frame from
    one chunk and a different one from the next. Every loss-of-function locus is
    chromosomal, so a chromosome-scale contig is the normal case - and a false
    frameshift on mgrB or ompK35 is a false report of colistin or carbapenem
    resistance.
    """
    from hydra_amr.engines.protein import frameshifted, query_frame

    in_chunk_0 = _lof_hsp(285_000, 285_140, 1, 47)
    in_chunk_1 = _lof_hsp(5_000, 5_140, 1, 47)
    assert query_frame(in_chunk_0) != query_frame(in_chunk_1), \
        "chunk-local frames really do disagree for one ORF"

    assert not frameshifted([in_chunk_0, in_chunk_1], 47, [0, 280_000])


def test_alignments_on_opposite_strands_are_not_one_broken_gene():
    """Two HSPs facing opposite ways are not two pieces of one ORF."""
    from hydra_amr.engines.protein import frameshifted

    opposite = [_lof_hsp(1000, 1100, 1, 34, "+"),
                _lof_hsp(1150, 1050, 35, 47, "-")]

    assert not frameshifted(opposite, 47, [0, 0])


def test_a_contained_shadow_alignment_is_not_a_second_piece():
    """At evalue 1e-3 a short repeat shadow inside a real alignment is common."""
    from hydra_amr.engines.protein import frameshifted

    real = _lof_hsp(1000, 1140, 1, 47, "+", bitscore=500.0)
    shadow = _lof_hsp(1040, 1070, 10, 20, "+", bitscore=20.0)

    assert not frameshifted([real, shadow], 47, [0, 0])


def test_a_genuine_frameshift_is_still_called():
    """The fix must not cost the disruption call it exists to make."""
    from hydra_amr.engines.protein import frameshifted

    broken = [_lof_hsp(1000, 1099, 1, 33), _lof_hsp(1100, 1199, 34, 47)]

    assert frameshifted(broken, 47, [0, 0])
