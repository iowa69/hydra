"""The names of a run's reports, two runs in one folder, and what a run says about itself."""

from __future__ import annotations

import io
import os
import random
import re
import shutil
import time
import weakref
from pathlib import Path
from types import SimpleNamespace

import pytest
from openpyxl import load_workbook

import test_run_reports
from hydra_amr.db.manager import DatabaseStore
from hydra_win import core, databases, excel
from test_run_reports import assembly

run = test_run_reports.run  # the fixture: core.analyse without databases or BLAST+


def names(files) -> list[str]:
    return [g.name for g in core.plan_genomes(files)]


def sources(out: Path) -> dict[str, Path]:
    """name -> the assembly its report is about, for every report in *out*."""
    return {book.stem: Path((book.parent / core.SOURCE_FILE).read_text().strip())
            for book in sorted(out.glob("*/*.xlsx"))}


# ------------------------------------------------------- planned names (B168)
def test_files_of_one_name_are_named_after_their_folders(tmp_path):
    files = [tmp_path / f"S{n}" / "contigs.fasta" for n in range(1, 13)]
    assert names(files) == [f"S{n}_contigs" for n in range(1, 13)]
    assert names(files[:1]) == ["contigs"]


@pytest.mark.parametrize("files, expected", [
    # As many folders as it takes, and no more.
    (["run1/S1/contigs.fasta", "run2/S1/contigs.fasta", "run2/S2/contigs.fasta"],
     ["run1_S1_contigs", "run2_S1_contigs", "S2_contigs"]),
    (["S1/asm/contigs.fasta", "S2/asm/contigs.fasta"], ["S1_asm_contigs", "S2_asm_contigs"]),
    # A folder cannot tell these apart.
    (["S1/x.fasta", "S1/x.fna", "S2/y.fasta"], ["x", "x_2", "y"]),
    (["S1/x.fasta", "S1/x.fna", "S2/x.fasta"], ["S1_x", "S1_x_2", "S2_x"]),
    # A file whose own name is what another would get keeps it.
    (["in/S1/contigs.fasta", "in/S2/contigs.fasta", "S1_contigs.fna"],
     ["in_S1_contigs", "S2_contigs", "S1_contigs"]),
    (["a/b_c.fa", "z/b_c.fa", "in/a_b/c.fa", "y/c.fa"], ["a_b_c", "z_b_c", "in_a_b_c", "y_c"]),
])
def test_what_tells_files_apart(tmp_path, files, expected):
    files = [tmp_path / file for file in files]
    assert names(files) == expected
    assert names(files[::-1]) == expected[::-1]


def test_names_are_distinct_and_valid_on_windows_in_any_order(tmp_path):
    folders = ["S1", "s1", "CON.x", "k" * 120 + "1", "k" * 120 + "2", "a", "a/S1", "a/b", "a_b"]
    files = [tmp_path / folder / name for folder in folders for name in (
        "contigs.fasta", "Contigs.fa", "CON.fasta", "b.fna", "n" * 130 + ".fasta",
        "hydra-win.log.fa", "S1_contigs.fasta")]
    files = list(dict.fromkeys(files))                  # on Windows, S1 and s1 are one folder
    expected = dict(zip(files, names(files)))
    assert len({name.lower() for name in expected.values()}) == len(files)
    for name in expected.values():
        assert len(name) <= 100 and name == name.strip(" .")
        assert not re.search(r'[<>:"/\\|?*]', name)
        assert name.split(".")[0].upper() not in core._RESERVED
        assert name.lower() not in core._TAKEN_BY_RUN
    for seed in range(5):
        random.Random(seed).shuffle(files)
        assert dict(zip(files, names(files))) == expected


def test_the_file_column_shows_what_tells_files_apart(tmp_path):
    files = [tmp_path / file for file in ("run1/S1/c.fasta", "run2/S1/c.fasta", "S2/c.fasta",
                                          "S2/T.fasta")]
    assert core.shown_files(files) == [
        str(Path("run1/S1/c.fasta")), str(Path("run2/S1/c.fasta")), str(Path("S2/c.fasta")),
        "T.fasta"]


# ----------------------------------------------- names in the results folder
def test_a_batch_beside_another_batch_takes_more_folders(run, tmp_path):
    for batch in ("batch1", "batch2"):
        for _ in range(2):
            result, _events = run([assembly(tmp_path / batch / s / "contigs.fasta")
                                   for s in ("S1", "S2")])
            assert len(result.workbooks) == 2
    assert {name: path.parent.parent.name for name, path in sources(tmp_path / "out").items()} == {
        "S1_contigs": "batch1", "S2_contigs": "batch1",
        "batch2_S1_contigs": "batch2", "batch2_S2_contigs": "batch2"}


def test_two_files_of_one_folder_get_a_number(run, tmp_path):
    run([assembly(tmp_path / "S1" / "x.fasta")])
    result, _ = run([assembly(tmp_path / "S1" / "x.fna")])
    assert list(result.workbooks) == ["x_2"]


def test_a_file_keeps_the_name_of_its_report_in_any_run(run, tmp_path):
    a, b, c = (assembly(tmp_path / d / "contigs.fasta") for d in "ABC")
    run([b])
    expected = {"contigs": b}
    for inputs, new in (([a, b], {"A_contigs": a}), ([c, b, a], {"C_contigs": c}), ([a], {}),
                        ([c, a], {})):
        expected |= new
        result, _ = run(inputs)
        assert sources(tmp_path / "out") == expected
        assert {g.name: g.path for g in result.genomes}.items() <= expected.items()


def test_any_mix_of_runs_loses_no_report_and_writes_none_twice(run, tmp_path):
    rng = random.Random(1)
    files = [assembly(tmp_path / d / n) for d in "AB" for n in (
        "contigs.fasta", "contigs_2.fasta", "Contigs.fa", "A_contigs.fna")]
    seen = set()
    for _ in range(15):
        inputs = rng.sample(files, rng.randint(1, 5))
        result, _events = run(inputs)
        seen |= set(inputs)
        now = sources(tmp_path / "out")
        assert sorted(now.values()) == sorted(seen)
        assert all(now[g.name] == g.path for g in result.genomes)


def test_a_folder_the_user_renamed_is_left_alone(run, tmp_path):
    a = assembly(tmp_path / "in" / "S1.fasta")
    run([a])
    (tmp_path / "out" / "S1").rename(tmp_path / "out" / "S1 of May")
    result, _ = run([a])
    assert list(result.workbooks) == ["S1"]
    assert [p.name for p in (tmp_path / "out" / "S1 of May").glob("*.xlsx")] == ["S1.xlsx"]


def test_a_rename_is_logged_once_with_the_full_path_and_the_final_name(run, tmp_path, caplog):
    first = assembly(tmp_path / "batch1" / "S1" / "contigs.fasta")
    run([first, assembly(tmp_path / "batch1" / "S2" / "contigs.fasta")])
    caplog.clear()
    again = assembly(tmp_path / "batch2" / "S1" / "contigs.fasta")
    run([again, assembly(tmp_path / "batch2" / "S3" / "contigs.fasta")])
    said = [m for m in caplog.messages if "is written as" in m]
    assert len(said) == 2
    assert said[0].startswith(f"{again} is written as batch2_S1_contigs: ")
    assert str(first) in said[0]
    assert "is written as S3_contigs: another file of this run is called contigs too" in said[1]


# ----------------------------------------------------- two runs at one time
def test_two_runs_at_once_do_not_replace_each_others_report(run, tmp_path, monkeypatch):
    a, b = (assembly(tmp_path / d / "contigs.fasta") for d in "AB")
    analyse, other = core.Pipeline.run, []

    def meanwhile(self, *args):
        if not other:  # a second window starts while the first analyses its genome
            other.append(b)
            run([b])
        return analyse(self, *args)
    monkeypatch.setattr(core.Pipeline, "run", meanwhile)
    run([a])
    assert sources(tmp_path / "out") == {"contigs": a, "B_contigs": b}


def test_of_two_runs_that_start_together_one_gets_the_name(tmp_path, monkeypatch):
    a, b = (core.Genome("contigs", tmp_path / d / "contigs.fasta", "contigs") for d in "AB")
    real, looked = core._report_source, []

    def free_at_first(outdir, name):
        looked.append(name)
        return None if len(looked) == 1 else real(outdir, name)
    assert core._claim(tmp_path / "out", "contigs", a)
    monkeypatch.setattr(core, "_report_source", free_at_first)
    assert not core._claim(tmp_path / "out", "contigs", b)
    assert core._claim(tmp_path / "out", "contigs", a)
    assert real(tmp_path / "out", "contigs") == str(a.path)


def test_a_name_left_by_a_killed_run_stays_with_its_file(run, tmp_path):
    a, b = (assembly(tmp_path / d / "contigs.fasta") for d in "AB")
    assert core._claim(tmp_path / "out", "contigs", core.Genome("contigs", a, "contigs"))
    assert list(run([b])[0].workbooks) == ["B_contigs"]
    assert list(run([a])[0].workbooks) == ["contigs"]


def test_a_name_lost_during_the_analysis_is_not_written_to(run, tmp_path, monkeypatch):
    a, b = (assembly(tmp_path / d / "contigs.fasta") for d in "AB")
    analyse = core.Pipeline.run

    def meanwhile(self, *args):
        if list(args[0].values()) == [a]:  # the user deletes the folder, and another run starts
            shutil.rmtree(tmp_path / "out" / "contigs")
            run([b])
        return analyse(self, *args)
    monkeypatch.setattr(core.Pipeline, "run", meanwhile)
    result, _ = run([a])
    assert sources(tmp_path / "out") == {"contigs": b}
    assert "another assembly has its name" in result.workbook_errors["contigs"]


def test_a_genome_without_a_report_leaves_no_folder(run, tmp_path):
    result, _ = run([assembly(tmp_path / "bad.fasta"), tmp_path / "typo.fasta",
                     assembly(tmp_path / "S1.fasta")])
    assert list(result.failed) == ["bad", "typo"]
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["S1", "hydra-win.log"]


def test_quitting_leaves_no_folders_for_the_genomes_not_analysed(run, tmp_path, monkeypatch):
    def closing(self, *_args):
        raise SystemExit
    monkeypatch.setattr(core.Pipeline, "run", closing)
    with pytest.raises(SystemExit):
        run([assembly(tmp_path / f"S{n}.fasta") for n in range(3)])
    assert [p.name for p in (tmp_path / "out").iterdir()] == ["hydra-win.log"]


def test_a_file_the_user_called_source_txt_is_kept(run, tmp_path):
    note = assembly(tmp_path / "out" / "S1" / "S1.fasta").with_name("source.txt")
    note.write_text("sent by hospital X\n")
    result, _ = run([note.with_name("S1.fasta")])
    assert list(result.workbooks) == ["S1"] and note.read_text() == "sent by hospital X\n"


# ------------------------------------------------------------ saving a workbook
def test_the_temporary_file_is_closed_before_it_is_deleted(run, tmp_path, monkeypatch):
    opened, still_open = [], []

    def full_disk(_content, path, *_, **__):
        handle = open(path, "wb")  # noqa: SIM115 - left open, as a failed zip file is
        opened.append(weakref.ref(handle))
        raise OSError(28, "No space left on device")
    real = Path.unlink

    def unlink(self, *args, **kwargs):
        if self.suffix == ".part":
            handle = opened[-1]()  # alive but closed when a ResourceWarning refers to it
            still_open.append(handle is not None and not handle.closed)
        return real(self, *args, **kwargs)
    monkeypatch.setattr(excel, "write_genome_workbook", full_disk)
    monkeypatch.setattr(Path, "unlink", unlink)
    result, _ = run([assembly(tmp_path / "S1.fasta")])
    assert still_open == [False] and "No space left" in result.workbook_errors["S1"]


@pytest.mark.parametrize("windows, refusals, saved", [
    (True, 2, True), (True, 99, False), (False, 1, False)])
def test_a_workbook_held_for_a_moment_is_saved(tmp_path, monkeypatch, windows, refusals, saved):
    waits, tries = [], []

    def replace(_source, _target):
        tries.append(1)
        if len(tries) <= refusals:
            raise PermissionError(13, "Access is denied")
    monkeypatch.setattr(core, "WINDOWS", windows)
    monkeypatch.setattr(core.os, "replace", replace)
    monkeypatch.setattr(core.time, "sleep", waits.append)
    try:
        core._put_in_place(tmp_path / "S1.part", tmp_path / "S1.xlsx")
        assert saved
    except PermissionError:
        assert not saved
    assert sum(waits) <= 3 and (len(waits) > 0) == windows


@pytest.mark.parametrize("name", ["S1", "GCF_000240185.1_genomic", "S1.xlsx"])
def test_the_temporary_name_is_not_longer_than_the_note(tmp_path, monkeypatch, name):
    path = core._workbook_path(tmp_path, name)
    monkeypatch.setattr(core.os, "getpid", lambda: 2**32 - 1)
    partial = core._partial(path)
    assert partial.parent == path.parent and partial != path
    assert len(partial.name) <= len(core.SOURCE_FILE)
    monkeypatch.setattr(core.os, "getpid", lambda: 7)
    assert core._partial(path) != partial               # two runs never share one


# ------------------------------------------- what a second look at these fixes found
def test_patients_with_long_names_are_never_mistaken(tmp_path):
    files = [tmp_path / f"{'hospital_ward_' * 4}{run}" / f"{'bloodculture_' * 4}patient_{n}.fasta"
             for run in ("may", "june") for n in (1, 12)]
    names = [genome.name for genome in core.plan_genomes(files)]
    assert len(set(names)) == 4 and max(map(len, names)) <= 100
    assert [name.rsplit("_", 1)[1] for name in names] == ["1", "12", "1", "12"]


def test_a_link_that_goes_away_during_the_run_does_not_lose_the_report(run, tmp_path,
                                                                        monkeypatch):
    target = assembly(tmp_path / "server" / "S1.fasta")
    link = tmp_path / "S1.fasta"
    try:
        link.symlink_to(target)
    except OSError:
        pytest.skip("no links here")
    analyse = test_run_reports._Pipeline.run

    def unplugged(self, *args):
        link.unlink()
        return analyse(self, *args)
    monkeypatch.setattr(test_run_reports._Pipeline, "run", unplugged)
    result, _ = run([link])
    assert not result.failed and not result.workbook_errors
    assert (tmp_path / "out" / "S1" / "S1.xlsx").exists()


def test_the_real_path_is_looked_up_once(tmp_path, monkeypatch):
    [genome] = core._keep_reports([core.Genome("S1", tmp_path / "S1.fasta", "S1")], tmp_path)
    monkeypatch.setattr(core.os.path, "realpath", lambda path: f"Z:/{path}")
    assert core._claim(tmp_path, "S1", genome)          # still its own
    core._release(tmp_path, genome)
    assert not (tmp_path / "S1").exists()


def test_a_locked_junction_is_not_reported_as_unreadable(tmp_path, monkeypatch):
    good = assembly(tmp_path / "Documents" / "S1.fasta")
    walk = os.walk

    def windows(top, onerror=None, **options):
        for name in ("My Music", "patients"):
            onerror(PermissionError(13, "Access is denied", str(Path(top) / name)))
        yield from walk(top, onerror=onerror, **options)
    monkeypatch.setattr(core.os, "walk", windows)
    monkeypatch.setattr(core.os.path, "isjunction", lambda path: str(path).endswith("My Music"),
                        raising=False)
    intake = core.scan_inputs([tmp_path / "Documents"])
    assert intake.assemblies == [good]
    assert [path.name for path in intake.unreadable] == ["patients"]


@pytest.mark.parametrize("content", ["", "\0" * 80], ids=["empty", "zeros"])
def test_a_blank_note_does_not_block_its_name(tmp_path, content):
    genome = core.Genome("S1", tmp_path / "S1.fasta", "S1")
    note = tmp_path / "S1" / core.SOURCE_FILE
    note.parent.mkdir()
    note.write_text(content)
    assert not core._claim(tmp_path, "S1", genome)      # another run may be writing it now
    os.utime(note, (time.time() - 90,) * 2)
    assert core._claim(tmp_path, "S1", genome)
    assert note.read_text().strip() == os.path.realpath(genome.path)


def test_a_note_that_cannot_be_written_leaves_nothing_behind(tmp_path, monkeypatch):
    class Full(io.StringIO):
        def write(self, _text):
            raise OSError(28, "No space left on device")

    def full(path, *_args, **_options):
        Path(path).touch()
        return Full()
    monkeypatch.setattr(core, "open", full, raising=False)
    assert core._claim(tmp_path, "S1", core.Genome("S1", tmp_path / "S1.fasta", "S1"))
    assert not (tmp_path / "S1" / core.SOURCE_FILE).exists()


def test_the_length_check_covers_the_note(tmp_path, monkeypatch):
    out = tmp_path / ("o" * (238 - len(str(tmp_path)) - 1))
    tried = []
    monkeypatch.setattr(Path, "touch", lambda self, *_: tried.append(self))
    monkeypatch.setattr(Path, "unlink", lambda self, *_: None)
    core._check_length(core._workbook_path(out, "S1"))
    assert [len(path.name) for path in tried] == [len(core.SOURCE_FILE)]


def test_a_report_gets_its_note_back_when_another_window_released_the_name(run, tmp_path,
                                                                           monkeypatch):
    real = excel.write_genome_workbook

    def write(result, path, *args, **options):
        path.with_name(core.SOURCE_FILE).unlink()       # the other window was closed now
        return real(result, path, *args, **options)
    monkeypatch.setattr(excel, "write_genome_workbook", write)
    file = assembly(tmp_path / "S1.fasta")
    run([file])
    assert core._report_source(tmp_path / "out", "S1") == os.path.realpath(file)


# ----------------------------------------------- failed downloads (B143)
@pytest.fixture
def firewalled(tmp_path, monkeypatch):
    """A store without the spa data; every download attempt is counted and fails."""
    store = DatabaseStore(tmp_path / "db")
    state = SimpleNamespace(store=store, attempts=[])

    def install(_store, keys, progress=None):
        state.attempts += keys
        for key in keys:
            databases.record_outcome(store, f"typing-{key}", "the connection timed out")
        return dict.fromkeys(keys, "the connection timed out")
    monkeypatch.setattr(core.netfetch, "install", lambda: None)
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(db_root=store.root))
    monkeypatch.setattr(core, "DatabaseStore", lambda _root: store)
    monkeypatch.setattr(databases, "install_clinical_sketch", lambda _store: None)
    monkeypatch.setattr(databases, "missing", lambda _store: [])
    monkeypatch.setattr(databases, "organism_missing", lambda _store: ["saureus"])
    monkeypatch.setattr(databases, "install_organisms", install)
    return state


def test_a_run_does_not_repeat_a_download_that_just_failed(firewalled, monkeypatch, caplog):
    failed = {"typing-saureus": "the connection timed out"}
    assert core.ensure_databases(retry=False) == failed
    assert firewalled.attempts == ["saureus"]
    caplog.clear()
    assert core.ensure_databases(retry=False) == failed
    assert firewalled.attempts == ["saureus"]                       # nothing was asked again
    assert "failed at" in caplog.text and "the connection timed out" in caplog.text
    assert "Retry download" in caplog.text
    core.ensure_databases()                                         # Retry, --fetch-db, start-up
    assert len(firewalled.attempts) == 2
    now = time.time()
    monkeypatch.setattr(core.time, "time", lambda: now + core.RETRY_AFTER + 5)
    core.ensure_databases(retry=False)
    assert len(firewalled.attempts) == 3


@pytest.mark.parametrize("record", ["{}", "[1]", '{"typing-saureus": "timed out"}',
                                    '{"typing-saureus": {"reason": "x"}}',
                                    '{"typing-saureus": {"reason": "x", "when": "yesterday"}}',
                                    '{"typing-saureus": {"reason": "x", "when": '
                                    '"2999-01-01 00:00:00"}}'])
def test_a_record_that_says_no_time_does_not_stop_the_download(firewalled, record):
    path = firewalled.store.root / databases.STATUS_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(record)
    core.ensure_databases(retry=False)
    assert firewalled.attempts == ["saureus"]


def test_card_waits_too_but_a_database_of_the_zip_does_not(firewalled, monkeypatch):
    asked = []

    def install(store, names, progress=None):
        asked.append(names)
        for name in names:
            databases.record_outcome(store, name, "the connection timed out")
        return dict.fromkeys(names, "the connection timed out")

    monkeypatch.setattr(databases, "missing", lambda _store: ["card", "ncbi"])
    monkeypatch.setattr(databases, "adopt", lambda *args: [])
    monkeypatch.setattr(databases, "organism_missing", lambda _store: [])
    monkeypatch.setattr(databases, "install", install)
    first = core.ensure_databases(retry=False)
    assert core.ensure_databases(retry=False) == first and set(first) == {"card", "ncbi"}
    assert asked == [["card", "ncbi"], ["ncbi"]]


def test_only_a_run_waits_before_it_tries_again(run, tmp_path, monkeypatch):
    asked = []
    monkeypatch.setattr(core, "ensure_databases", lambda **options: asked.append(options) or {})
    run([assembly(tmp_path / "S1.fasta")])
    assert asked[0]["retry"] is False


# ------------------------------------------- what the log and the Summary say
def test_the_engine_is_told_which_databases_are_searched(run, tmp_path, monkeypatch):
    configs, init = [], core.Pipeline.__init__

    def keep(self, config, *args):
        configs.append(config)
        init(self, config, *args)
    monkeypatch.setattr(core.Pipeline, "__init__", keep)
    result, _ = run([assembly(tmp_path / "S1.fasta")])
    assert configs[0].databases == result.databases and len(result.databases) > 5


@pytest.mark.parametrize("installed", [True, False])
def test_the_summary_says_how_the_species_was_named(run, tmp_path, monkeypatch, installed):
    monkeypatch.setattr(core.DatabaseStore, "is_installed",
                        lambda _self, name: installed or name != "species")
    result, _ = run([assembly(tmp_path / "S1.fasta")])
    text = "\n".join(str(cell) for row in load_workbook(result.workbooks["S1"])["Summary"]
                     .iter_rows(values_only=True) for cell in row if cell)
    assert ("Mash distance to Kleborate" in text) is installed
    assert ("named from the MLST scheme only; the Mash sketches were not installed" in text) \
        is not installed


# ------------------------------------------------------- the progress bar (B165)
def test_the_protein_search_gets_half_of_the_bar(tmp_path):
    news = []
    nucleotide = [str(tmp_path / "db" / "nucl" / f"d{n}" / "sequences.fa") for n in range(9)]
    protein = str(tmp_path / "db" / "prot" / "protein" / "AMRProt.fa")
    later = [str(tmp_path / "work" / "g0" / f"{n}.fa") for n in range(9)]
    tracker = core._BlastProgress(len(nucleotide) + 5, lambda *event: news.append(event), 0.1, 0.9)
    calls = [("blastn", db) for db in nucleotide] + [("blastx", protein)] \
        + [("blastx", db) for db in later]
    for program, db in calls:
        tracker([program, "-query", "q.fa", "-db", db])
        tracker(["makeblastdb", "-in", "x"])
    shares = [(fraction - 0.1) / 0.8 for fraction, _message in news]
    assert len(news) == len(calls) and shares[0] == pytest.approx(0)
    assert shares == sorted(shares) and shares[-1] <= 1
    assert shares[10] - shares[9] == pytest.approx(0.5)
    assert shares[11] - shares[10] < 0.05                         # a small blastx: a small step
    assert [m for _f, m in news if "longest" in m] == [
        "Searching protein (blastx), the longest step"]
