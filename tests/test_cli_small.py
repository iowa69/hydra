"""Small faults of the command line: a log that cannot be written, a pipe given as a genome,
and two copies that analyse one file into one results folder."""

from __future__ import annotations

import builtins
import io
import logging
import os
import threading

import pytest
from openpyxl import load_workbook

import test_cli_inputs
import test_run_reports
from hydra_win import cli, core
from test_cli_inputs import fasta

restore_logging = test_cli_inputs.restore_logging  # a fixture that runs by itself
engine = test_cli_inputs.engine                    # cli.main without databases or BLAST+
run = test_run_reports.run                         # core.analyse without them


# --------------------------------------------- --log with HYDRA_WIN_HANG_DUMP set
@pytest.fixture
def armed(monkeypatch):
    """The watchdog threads the periodic stack dump started, never run here.

    The dump is a plain Python thread: faulthandler's own timer walks frames
    without the GIL and crashed the run it was watching (tests/test_hang_dump.py).
    """
    started = []

    class Recorded(threading.Thread):
        def start(self):
            started.append(self)

    monkeypatch.setattr(threading, "Thread", Recorded)
    monkeypatch.setenv("HYDRA_WIN_HANG_DUMP", "300")
    yield started


def test_a_log_that_cannot_be_written_is_said_in_one_line_and_does_not_end_the_command(
        armed, tmp_path, monkeypatch, capsys):
    (tmp_path / "file").write_text("not a folder")
    log = tmp_path / "file" / "run.log"
    said = []
    for hang_dump in (True, False):
        if not hang_dump:
            monkeypatch.delenv("HYDRA_WIN_HANG_DUMP")
        assert cli.main(["--version", "--log", str(log)]) == 0
        captured = capsys.readouterr()
        assert captured.out.startswith("HYDRA-Win ")
        said.append([line.split("] ", 1)[1] for line in captured.err.splitlines()])
    assert len(said[0]) == 1 and f"cannot write the log file {log}" in said[0][0]
    assert said[0] == said[1] and not armed             # as without the variable


def test_only_the_stacks_cannot_be_written_and_the_log_says_so(armed, tmp_path):
    log = tmp_path / "run.log"
    (tmp_path / "run.log.stacks.txt").mkdir()
    assert cli.main(["--version", "--log", str(log)]) == 0
    logging.getLogger("hydra").warning("still logging")
    first, second = log.read_text(encoding="utf-8").splitlines()
    assert "cannot write the file" in first and "run.log.stacks.txt" in first
    assert "still logging" in second and not armed


def test_the_stacks_still_go_beside_a_log_that_can_be_written(armed, tmp_path):
    assert cli.main(["--version", "--log", str(tmp_path / "run.log")]) == 0
    assert (tmp_path / "run.log.stacks.txt").exists()
    assert [thread.name for thread in armed] == ["hang-dump"]


# ------------------------------------------------------------- a pipe as a genome
@pytest.fixture
def pipe(tmp_path, monkeypatch):
    """Makes named pipes. A test that opens one fails instead of waiting for ever."""
    if not hasattr(os, "mkfifo"):
        pytest.skip("no named pipes in folders here")
    made = set()

    def guard(real):
        def opened(file, *args, **kwargs):
            assert str(file) not in made, f"{file} was opened"
            return real(file, *args, **kwargs)
        return opened
    for module, name in ((builtins, "open"), (io, "open"), (os, "open")):
        monkeypatch.setattr(module, name, guard(getattr(module, name)))

    def make(path):
        path.parent.mkdir(parents=True, exist_ok=True)
        os.mkfifo(path)
        made.add(str(path))
        return path
    return make


def test_a_pipe_named_or_in_a_folder_is_left_out_and_said(pipe, tmp_path):
    good = fasta(tmp_path / "run" / "good.fasta")
    inside, named = pipe(tmp_path / "run" / "S1.fasta"), pipe(tmp_path / "S2")
    reads = pipe(tmp_path / "run" / "reads.fastq")
    pipe(tmp_path / "run" / "control")                  # like any other file in a folder
    intake = core.scan_inputs([tmp_path / "run", named, named])
    assert intake.assemblies == [good] and intake.special == [inside, named]
    assert intake.fastq == [reads] and not intake.missing and not intake.unreadable
    message = core.scan_inputs([named]).rejection_message()
    assert message == ("1 input was not added (S2): it is a pipe or a device, not a file. "
                       "Save its output to a file and add that.")
    assert "2 inputs were not added (S1.fasta, S2): they are pipes" in intake.rejection_message()


def test_a_skipped_pipe_is_reported_and_fails_the_command(engine, pipe, tmp_path, capsys):
    good, named = fasta(tmp_path / "good.fasta"), pipe(tmp_path / "S1.fasta")
    out = tmp_path / "out"
    assert cli.main(["--cli", str(good), str(named), "--out", str(out)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [
        f"good\t{out / 'good' / 'good.xlsx'}",
        f"{named}\tFAILED: skipped, it is a pipe or a device, not a file"]
    said = [line for line in captured.err.splitlines() if str(named) in line]
    assert len(said) == 1 and "skipping" in said[0] and "it is a pipe" in said[0]
    assert "skipping" in (out / "hydra-win.log").read_text(encoding="utf-8")


def test_a_run_without_pipes_succeeds(engine, tmp_path, capsys):
    good = fasta(tmp_path / "good.fasta")
    assert cli.main(["--cli", str(good), "--out", str(tmp_path / "out")]) == 0
    assert "skip" not in "".join(capsys.readouterr())


# ------------------------------------------- two runs of one file into one folder
def identity_used(workbook) -> str:
    rows = load_workbook(workbook)["Summary"].iter_rows(max_col=2, values_only=True)
    return dict(rows)["Minimum identity (%)"].split("%")[0]


def test_a_report_that_another_run_wrote_meanwhile_is_not_replaced_in_silence(
        run, tmp_path, monkeypatch, caplog):
    genome, book = fasta(tmp_path / "S1.fasta"), tmp_path / "out" / "S1" / "S1.xlsx"
    analyse, second = core.Pipeline.run, []

    def meanwhile(self, *args):
        if not second:                                  # started later, finished first
            second.append(None)
            second[0], _ = run([genome], settings=core.Settings(min_identity=95))
            assert identity_used(book) == "95" and "changed while" not in caplog.text
        return analyse(self, *args)
    monkeypatch.setattr(core.Pipeline, "run", meanwhile)
    first, _ = run([genome], settings=core.Settings(min_identity=85))
    assert first.workbooks == second[0].workbooks == {"S1": book} and not first.workbook_errors
    assert identity_used(book) == "85"
    said = [r for r in caplog.records if "changed while this run was going on" in r.getMessage()]
    assert len(said) == 1 and said[0].levelno == logging.WARNING
    assert said[0].getMessage().startswith("S1.xlsx ")
    assert "identity 85%" in said[0].getMessage()       # whose report is there now
    assert "own results folder" in (book.parents[1] / "hydra-win.log").read_text(encoding="utf-8")


def test_one_run_after_the_other_replaces_its_own_report_without_a_warning(run, tmp_path, caplog):
    genome, out = fasta(tmp_path / "S1.fasta"), tmp_path / "out"
    for identity in (85, 95, 90):
        result, _ = run([genome], settings=core.Settings(min_identity=identity))
        assert result.workbooks == {"S1": out / "S1" / "S1.xlsx"}
        assert identity_used(out / "S1" / "S1.xlsx") == str(identity)
    assert sorted(path.name for path in out.iterdir()) == ["S1", "hydra-win.log"]
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_a_report_deleted_during_the_run_is_written_again_without_a_warning(run, tmp_path,
                                                                            monkeypatch, caplog):
    genome, book = fasta(tmp_path / "S1.fasta"), tmp_path / "out" / "S1" / "S1.xlsx"
    run([genome])
    analyse = core.Pipeline.run

    def deleted(self, *args):
        book.unlink()
        return analyse(self, *args)
    monkeypatch.setattr(core.Pipeline, "run", deleted)
    run([genome])
    assert book.exists() and "changed while" not in caplog.text
