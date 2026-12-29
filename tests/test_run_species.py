"""Species sketches that are damaged, sequence files in unusual layouts, short contigs left
out of every step, and what the log says about organism typing."""

from __future__ import annotations

import gzip
import random
from pathlib import Path
from types import SimpleNamespace

import pytest
from openpyxl import load_workbook

from hydra_amr.db.manager import DatabaseStore
from hydra_amr.pipeline import Pipeline
from hydra_amr.records import MlstCall, SpeciesCall
from hydra_amr.seqio import read_fasta
from hydra_amr.typing import species
from hydra_win import core, databases, mashlite

CLINICAL, KLEBORATE = "clinical_species.msh", "species_mash_sketches.msh"


def bases(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def fasta(path: Path, contigs: dict[str, str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(f">{name} from the assembler\n{seq}\n" for name, seq in contigs.items())
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return path


def sketch_of(genome: Path, target: Path) -> str:
    """Write the clinical sketch with *genome* as its first reference. Returns the name of
    the species that reference stands for."""
    real = mashlite.read_sketch(databases.CLINICAL_SKETCH)
    data = databases.CLINICAL_SKETCH.read_bytes()
    first = real.hashes[0].astype("<u8").tobytes()
    assert data.count(first) == 1
    own = mashlite.sketch_fasta(genome, real.kmer_size, real.sketch_size).astype("<u8").tobytes()
    assert len(own) == len(first)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data.replace(first, own))
    return species._clean_sketch_name(real.names[0])


def blank_one(data: bytes) -> bytes:
    """*data* with zeros over part of one reference, as a lost disk block leaves them."""
    hashes = mashlite.read_sketch(databases.CLINICAL_SKETCH).hashes[7].astype("<u8").tobytes()
    at = data.index(hashes)
    return data[:at + 800] + bytes(800) + data[at + 1600:]


DAMAGE = {
    "empty": lambda data: b"",
    "cut short": lambda data: data[:len(data) // 2],
    "cut by one word": lambda data: data[:-8],
    "second half blank": lambda data: data[:len(data) // 2] + bytes(len(data) - len(data) // 2),
    "one block blank": blank_one,
    "all blank": lambda data: bytes(len(data)),
    "another file": lambda data: b"<html>blocked by the proxy</html>" * 100,
}


@pytest.fixture
def run(tmp_path, monkeypatch):
    """core.analyse with upstream's own pipeline, except for the steps that need BLAST+.

    ``run.seen`` holds the contigs each step was given, by step.
    """
    seen: dict[str, list] = {}

    def names(path) -> list[str]:
        return [header.split()[0] for header, _seq in read_fasta(path)]

    def screen(self, batch, results, organisms, workdir):
        seen["screening"] = [piece.contig for piece in batch.id_map.values()]

    def type_organisms(self, assemblies, results, workdir):
        [path] = assemblies.values()
        seen["typing"], seen["path"] = names(path), Path(path)

    def sketch(path, *args, real=mashlite.sketch_fasta, **kwargs):
        seen["species"] = names(path)
        return real(path, *args, **kwargs)

    monkeypatch.setattr(Pipeline, "_screen_assemblies", screen)
    monkeypatch.setattr(Pipeline, "_type_organisms", type_organisms)
    monkeypatch.setattr(mashlite, "sketch_fasta", sketch)
    monkeypatch.setattr(mashlite, "_SKETCH_CACHE", {})
    # mashlite.install() changes upstream's module: put it back after the test.
    for name in ("run", "have"):
        monkeypatch.setattr(species, name, getattr(species, name))
    monkeypatch.setattr(species, "_hydra_win_mashlite", False, raising=False)
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(
        db_root=tmp_path / "db", work_root=tmp_path / "work"))
    monkeypatch.setattr(core, "ensure_databases", lambda **_: {})
    monkeypatch.setattr(core.databases, "require_core", lambda store: None)
    folder = tmp_path / "db" / "sketch" / "species"
    folder.mkdir(parents=True)
    DatabaseStore(tmp_path / "db").record("species", path="sketch/species", kind="sketch",
                                          sketches=[KLEBORATE])

    def analyse(*inputs, **options):
        return core.analyse(inputs, tmp_path / "out", **options)
    analyse.seen, analyse.sketches = seen, folder
    return analyse


def summary(workbook: Path) -> dict:
    return {row[0]: row[1] for row in load_workbook(workbook)["Summary"].iter_rows(
        max_col=2, values_only=True) if row[0]}


def warnings(caplog, text: str) -> list[str]:
    return [r.getMessage() for r in caplog.records
            if r.levelname == "WARNING" and text in r.getMessage()]


# --------------------------------------------------------- a damaged sketch file
@pytest.mark.parametrize("damage", DAMAGE)
def test_a_damaged_sketch_is_refused(tmp_path, damage):
    path = tmp_path / KLEBORATE
    path.write_bytes(DAMAGE[damage](databases.CLINICAL_SKETCH.read_bytes()))
    with pytest.raises(Exception):
        mashlite.read_sketch(path)


@pytest.mark.parametrize("damage", ["empty", "cut short", "second half blank"])
@pytest.mark.parametrize("bad, good", [(KLEBORATE, CLINICAL), (CLINICAL, KLEBORATE)])
def test_a_damaged_sketch_does_not_lose_the_other_ones_answer(run, tmp_path, caplog, damage,
                                                              bad, good):
    genome = fasta(tmp_path / "S1.fasta", {"c1": bases(5_000, 1)})
    name = sketch_of(genome, run.sketches / good)
    (run.sketches / bad).write_bytes(DAMAGE[damage](databases.CLINICAL_SKETCH.read_bytes()))
    result = run(genome, fasta(tmp_path / "S2.fasta", {"c1": bases(5_000, 2)}))

    assert [r.species.name for r in result.results] == [name, "unknown"]
    # Said once, with what to do, however many genomes there are.
    [said] = warnings(caplog, bad)
    assert str(run.sketches) in said and "start HYDRA-Win again" in said
    # And in every report, where it cannot be taken for a complete analysis.
    assert list(result.missing_analyses).count("species") == 1
    told = summary(result.workbooks["S1"])["species"]
    assert bad in told and good not in told


def test_a_sketch_file_that_is_gone_is_said_too(run, tmp_path, caplog):
    genome = fasta(tmp_path / "S1.fasta", {"c1": bases(5_000, 1)})
    sketch_of(genome, run.sketches / CLINICAL)
    result = run(genome)
    assert KLEBORATE in result.missing_analyses["species"] and warnings(caplog, KLEBORATE)


def test_without_any_readable_sketch_the_species_is_from_mlst_only(run, tmp_path):
    for name in (CLINICAL, KLEBORATE):
        (run.sketches / name).write_bytes(b"")
    result = run(fasta(tmp_path / "S1.fasta", {"c1": bases(5_000, 1)}))
    assert "from the MLST scheme only" in result.missing_analyses["species"]


def test_good_sketches_are_read_once_and_nothing_is_said(run, tmp_path, caplog, monkeypatch):
    genomes = [fasta(tmp_path / f"S{n}.fasta", {"c1": bases(5_000, n)}) for n in (1, 2, 3)]
    for name in (CLINICAL, KLEBORATE):
        (run.sketches / name).write_bytes(databases.CLINICAL_SKETCH.read_bytes())
    read = []
    monkeypatch.setattr(mashlite, "_Message",
                        lambda data, real=mashlite._Message: read.append(1) or real(data))
    result = run(*genomes)
    assert len(read) == 2 and "species" not in result.missing_analyses
    assert not warnings(caplog, ".msh")


def test_a_genome_that_cannot_be_compared_is_said(tmp_path, caplog):
    command = ["mash", "dist", "-p", "1", str(databases.CLINICAL_SKETCH), str(tmp_path / "gone.fa")]
    answer = mashlite._fake_mash(command)
    assert answer.returncode != 0 and answer.stderr
    assert warnings(caplog, "gone.fa")


# ---------------------------------------------------------- layouts and file names
def test_spaces_inside_sequence_lines_do_not_change_the_sketch(tmp_path):
    seq = bases(6_000, 3)
    lines = [seq[i:i + 60] for i in range(0, len(seq), 60)]
    plain = fasta(tmp_path / "plain.fasta", {"c1": "\n".join(lines)})
    blocks = fasta(tmp_path / "blocks.fasta", {"c1": "\n".join(
        " ".join(line[i:i + 10] for i in range(0, 60, 10)) for line in lines)})
    tabs = fasta(tmp_path / "tabs.fasta", {"c1": "\n".join(
        line[:30] + "\t" + line[30:] for line in lines)})
    expected = mashlite.sketch_fasta(plain, 21, 1000)
    assert expected.size == 1000
    for path in (blocks, tabs):
        assert mashlite.sketch_fasta(path, 21, 1000).tolist() == expected.tolist()


@pytest.mark.parametrize("name", ["-80_box3.fasta", "-r", "-p", "a\tb.fasta", "a\nb.fasta"])
def test_a_genome_is_compared_whatever_its_file_is_called(tmp_path, monkeypatch, name):
    monkeypatch.chdir(tmp_path)
    try:
        fasta(Path(name), {"c1": bases(5_000, 4)})
    except OSError:
        pytest.skip("this system has no such file names")
    answer = mashlite._fake_mash(["mash", "dist", "-p", "2", str(databases.CLINICAL_SKETCH), name])
    assert answer.returncode == 0
    rows = [line.split("\t") for line in answer.stdout.splitlines()]
    assert len(rows) == len(mashlite.read_sketch(databases.CLINICAL_SKETCH).names)
    assert {len(row) for row in rows} == {5} and all(0 <= float(row[2]) <= 1 for row in rows)


def test_reads_are_still_refused():
    assert mashlite._fake_mash(["mash", "dist", "-p", "2", "-r", "-m", "2", "a.msh",
                                "b.fastq"]).returncode != 0
    assert mashlite._fake_mash(["mash", "dist"]).returncode != 0


# ---------------------------------------------------------------- short contigs
CONTIGS = {"long": bases(4_000, 5), "short": bases(1_446, 6), "limit": bases(3_000, 7),
           "tiny": bases(300, 8)}


@pytest.mark.parametrize("file_name", ["S1.fasta", "S1.fna.gz"])
def test_every_step_leaves_out_the_same_contigs(run, tmp_path, caplog, file_name):
    caplog.set_level("INFO", logger="hydra")
    (run.sketches / KLEBORATE).write_bytes(databases.CLINICAL_SKETCH.read_bytes())
    genome = fasta(tmp_path / "in" / file_name, CONTIGS)
    before = genome.read_bytes()
    result = run(genome, settings=core.Settings(min_contig=3000))
    [sample] = result.results
    for step in ("species", "screening", "typing"):
        assert run.seen[step] == ["long", "limit"], step
    assert (sample.qc["contigs"], sample.qc["total_length"]) == (2, 7_000)
    # The report is about the user's file, which is as it was.
    assert sample.inputs == [str(genome)] and genome.read_bytes() == before
    report = summary(result.workbooks["S1"])
    assert report["Input file"] == str(genome)
    assert "3000 bp" in report["Warnings"] and "2 of 4" in report["Warnings"]
    assert "1746 bp" in report["Warnings"]
    assert any("2 of 4" in r.getMessage() and "S1" in r.getMessage() for r in caplog.records)
    assert not run.seen["path"].exists()  # the copy goes with the work folder


def test_a_contigs_length_is_counted_without_spaces(run, tmp_path):
    spaced = " ".join(bases(2_900, 9)[i:i + 10] for i in range(0, 2_900, 10))
    run(fasta(tmp_path / "S1.fasta", {"long": CONTIGS["long"], "spaced": spaced}),
        settings=core.Settings(min_contig=3000))
    assert run.seen["typing"] == run.seen["screening"] == ["long"]


def test_nothing_is_said_when_no_contig_is_left_out(run, tmp_path):
    result = run(fasta(tmp_path / "S1.fasta", CONTIGS), settings=core.Settings(min_contig=100))
    assert run.seen["typing"] == list(CONTIGS)
    assert not [w for w in result.results[0].warnings if "contigs" in w]


@pytest.mark.parametrize("shortest", [None, 0])
def test_without_a_limit_the_file_itself_is_analysed(run, tmp_path, shortest):
    genome = fasta(tmp_path / "S1.fasta", CONTIGS)
    result = run(genome, settings=core.Settings(min_contig=shortest))
    assert run.seen["path"] == genome and run.seen["typing"] == list(CONTIGS)
    assert result.results[0].inputs == [str(genome)]


def test_a_genome_without_a_long_contig_fails_in_the_apps_own_words(run, tmp_path):
    result = run(fasta(tmp_path / "S1.fasta", CONTIGS), settings=core.Settings(min_contig=5000))
    error = result.failed["S1"]
    assert "5000 bp" in error and "4000 bp" in error
    assert "Shortest contig searched" in error and "--min-contig " in error
    assert "--min-contig-length" not in error


def test_a_file_without_sequences_is_still_said_to_be_that(run, tmp_path):
    result = run(fasta(tmp_path / "S1.fasta", {"c1": ""}), settings=core.Settings(min_contig=5000))
    assert "no sequence records" in result.failed["S1"]


# ------------------------------------------------- organism typing, in the log
@pytest.mark.parametrize("name, warning, said", [
    ("Staphylococcus aureus", "Staphylococcus aureus typing skipped: its database is not "
     "installed", "data not installed"),
    ("Staphylococcus aureus", "Staphylococcus aureus typing failed: blastn stopped",
     "Staphylococcus aureus typing failed: blastn stopped"),
    ("Staphylococcus aureus", "", "not determined"),
    ("Listeria monocytogenes", "", "no module for this species"),
])
def test_the_log_says_why_there_is_no_organism_typing(run, tmp_path, caplog, monkeypatch, name,
                                                      warning, said):
    caplog.set_level("INFO", logger="hydra")

    def type_organisms(self, assemblies, results, workdir):
        [result] = results.values()
        genus, _, epithet = name.partition(" ")
        result.species = SpeciesCall(name=name, genus=genus, species=epithet, confidence="strong")
        result.mlst = MlstCall()
        result.warnings += [warning] if warning else []

    monkeypatch.setattr(Pipeline, "_type_organisms", type_organisms)
    run(fasta(tmp_path / "S1.fasta", CONTIGS))
    [line] = [m for m in caplog.messages if m.startswith("S1: organism typing: ")]
    assert line == f"S1: organism typing: {said}"
