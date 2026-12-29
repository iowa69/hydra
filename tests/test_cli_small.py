"""Small faults of the command line: a log that cannot be written, a pipe given as a genome,
and two copies that analyse one file into one results folder."""

from __future__ import annotations

import faulthandler
import logging

import pytest

import test_cli_inputs
from hydra_win import cli

restore_logging = test_cli_inputs.restore_logging  # a fixture that runs by itself


# --------------------------------------------- --log with HYDRA_WIN_HANG_DUMP set
@pytest.fixture
def armed(monkeypatch):
    """The files the periodic stack dump was started with."""
    files = []
    monkeypatch.setattr(faulthandler, "dump_traceback_later",
                        lambda seconds, repeat, file: files.append(file))
    monkeypatch.setenv("HYDRA_WIN_HANG_DUMP", "300")
    yield files
    for handle in files:
        handle.close()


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
    assert [handle.name for handle in armed] == [str(tmp_path / "run.log.stacks.txt")]
