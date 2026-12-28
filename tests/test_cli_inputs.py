"""What --cli and a dropped folder take in, what they say about the rest, and the logs."""

from __future__ import annotations

import io
import logging
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from hydra_amr.utils import HydraError
from hydra_win import cli, core
from test_excel import _result

LOG = logging.getLogger("hydra")


@pytest.fixture(autouse=True)
def restore_logging():
    before = LOG.handlers[:], LOG.propagate, LOG.level
    yield
    for handler in LOG.handlers:
        if handler not in before[0]:
            handler.close()
    LOG.handlers[:], LOG.propagate = before[:2]
    LOG.setLevel(before[2])


@pytest.fixture
def engine(tmp_path, monkeypatch):
    """core.analyse and cli.main with the databases and the pipeline replaced."""
    class Store:
        def __init__(self, root):
            self.root = root

        def is_installed(self, name):
            return True

        def installed(self):
            return {}

    class Pipeline:
        def __init__(self, *_):
            pass

        def run(self, assemblies, readsets, workdir):
            (name, path), = assemblies.items()
            if not path.exists() or name.startswith("bad"):
                raise HydraError("cannot read this assembly")
            return [_result(name)]

    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(
        db_root=tmp_path / "db", work_root=tmp_path / "work", describe=lambda: "stub"))
    monkeypatch.setattr(core.mashlite, "install", lambda: None)
    monkeypatch.setattr(core, "ensure_databases", lambda **_: {})
    monkeypatch.setattr(core, "DatabaseStore", Store)
    monkeypatch.setattr(core.databases, "require_core", lambda store: None)
    monkeypatch.setattr(core, "Pipeline", Pipeline)
    analyse = core.analyse

    def with_workbook_errors(*args, **kwargs):
        result = analyse(*args, **kwargs)
        result.workbook_errors = getattr(result, "workbook_errors", {})
        return result

    monkeypatch.setattr(core, "analyse", with_workbook_errors)


def fasta(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">c\nACGT\n")
    return path


def cannot_stat(monkeypatch, *names):
    """Make these files behave like a link Windows refuses to follow (WinError 1920)."""
    def patched(real):
        def check(self, *args, **kwargs):
            if self.name in names:
                raise OSError(22, "The file cannot be accessed by the system", str(self))
            return real(self, *args, **kwargs)
        return check
    monkeypatch.setattr(Path, "is_file", patched(Path.is_file))
    monkeypatch.setattr(Path, "is_dir", patched(Path.is_dir))


# ----------------------------------------------------------- scanning (B42, B47)
def test_one_unreadable_entry_does_not_lose_the_folder(tmp_path, monkeypatch):
    for name in ("a.fasta", "link.fasta", "z.fna"):
        fasta(tmp_path / "run" / name)
    fasta(tmp_path / "run" / "notes.txt")
    cannot_stat(monkeypatch, "link.fasta", "notes.txt")
    intake = core.scan_inputs([tmp_path / "run"])
    assert [p.name for p in intake.assemblies] == ["a.fasta", "z.fna"]
    assert [p.name for p in intake.unreadable] == ["link.fasta"]   # notes.txt never matters
    message = intake.rejection_message()
    assert "1 file could not be read (link.fasta)" in message and "add it again" in message


def test_an_unreadable_path_named_explicitly_does_not_lose_the_others(tmp_path, monkeypatch):
    files = [fasta(tmp_path / "link.fasta"), fasta(tmp_path / "ok.fasta")]
    cannot_stat(monkeypatch, "link.fasta")
    intake = core.scan_inputs(files)
    assert intake.assemblies == files[1:] and intake.unreadable == files[:1]
    assert not intake.missing


def cannot_list(monkeypatch, *names):
    """Make these folders behave like ones the user has no right to list."""
    real = os.scandir

    def scandir(path):
        if Path(path).name in names:
            raise PermissionError(13, "Permission denied", str(path))
        return real(path)
    monkeypatch.setattr(os, "scandir", scandir)


def test_a_folder_that_cannot_be_listed_is_said_and_the_rest_is_kept(tmp_path, monkeypatch):
    found = [fasta(tmp_path / "run" / name) for name in ("a.fasta", "z/b.fasta")]
    for name in ("sub", "$RECYCLE.BIN", "System Volume Information"):
        fasta(tmp_path / "run" / name / "old.fasta")
    cannot_list(monkeypatch, "sub", "$RECYCLE.BIN", "System Volume Information")
    intake = core.scan_inputs([tmp_path / "run"])
    assert intake.assemblies == found
    assert intake.unreadable == [tmp_path / "run" / "sub"]
    assert "1 file or folder could not be read (sub)" in intake.rejection_message()


def test_deleted_genomes_in_the_recycle_bin_are_not_added(tmp_path):
    fasta(tmp_path / "usb" / "$RECYCLE.BIN" / "S-1-5" / "$R1.fasta")
    assert core.scan_inputs([tmp_path / "usb"]).assemblies == []


def test_macos_companion_files_are_not_genomes(tmp_path):
    run = tmp_path / "run"
    for name in ("S1.fasta", "._S1.fasta", "._S2.fna.gz", "._reads.fastq.gz",
                 "__MACOSX/run/._S1.fasta"):
        fasta(run / name)
    intake = core.scan_inputs([run])
    assert [p.name for p in intake.assemblies] == ["S1.fasta"]
    assert intake.rejection_message() == ""
    # Selected one by one, it is said that they are left out.
    assert core.scan_inputs([run / "._S1.fasta"]).other == [run / "._S1.fasta"]


# ------------------------------------------------------------ exit code (B51)
def test_a_missing_input_is_reported_and_fails_the_command(engine, tmp_path, capsys):
    good = fasta(tmp_path / "good.fasta")
    missing = [tmp_path / "typo.fasta", tmp_path / "batch2" / "*.fna", tmp_path / "nofolder"]
    code = cli.main(["--cli", str(good), *map(str, missing), "--out", str(tmp_path / "out")])
    captured = capsys.readouterr()
    lines = captured.out.splitlines()
    assert code == 1
    assert [line for line in lines if line.startswith("good\t") and "FAILED" not in line]
    assert sum("FAILED" in line for line in lines) == 3
    assert sum(line.startswith("typo\tFAILED") for line in lines) == 1
    assert "skipping" not in captured.err   # it is a failed genome, not a skipped one


def finished(tmp_path, names, **fields):
    """What core.analyse returns for a run that analysed *names*."""
    return SimpleNamespace(**{
        "results": [_result(name) for name in names], "genomes": [], "failed": {},
        "workbooks": {name: tmp_path / f"{name}.xlsx" for name in names}, "cumulative": None,
        "cumulative_error": "", "workbook_errors": {}, "missing_analyses": {}, **fields})


@pytest.mark.parametrize("names, fields, line, code", [
    (["A", "B"], {"workbook_errors": {"B": "B.xlsx was NOT updated"}},
     "B\tFAILED: B.xlsx was NOT updated", 1),
    (["A", "B"], {"failed": {"typo": "cannot find typo.fasta"}},
     "typo\tFAILED: cannot find typo.fasta", 1),
    (["A", "B"], {"cumulative_error": "it was NOT updated"},
     "Cumulative_results\tFAILED: it was NOT updated", 1),
    # --cumulative with one genome: nothing to compare, and not a failure.
    (["A"], {"cumulative_error": "it needs two genomes"},
     "Cumulative_results\tNOT WRITTEN: it needs two genomes", 0),
    (["A"], {"cumulative_error": "it needs two genomes", "failed": {"B": "bad"}},
     "Cumulative_results\tNOT WRITTEN: it needs two genomes", 1),
])
def test_what_was_not_written_is_printed_and_sets_the_exit_code(
        engine, tmp_path, monkeypatch, capsys, names, fields, line, code):
    monkeypatch.setattr(core, "analyse", lambda *_, **__: finished(tmp_path, names, **fields))
    args = ["--cli", str(tmp_path), "--out", str(tmp_path / "out"), "--cumulative"]
    assert cli.main(args) == code
    assert line in capsys.readouterr().out.splitlines()


def test_an_unreadable_input_is_reported_and_fails_the_command(engine, tmp_path, monkeypatch,
                                                               capsys):
    fasta(tmp_path / "run" / "good.fasta")
    fasta(tmp_path / "run" / "link.fasta")
    cannot_stat(monkeypatch, "link.fasta")
    assert cli.main(["--cli", str(tmp_path / "run"), "--out", str(tmp_path / "out")]) == 1
    failed = [x for x in capsys.readouterr().out.splitlines() if "FAILED" in x]
    assert len(failed) == 1 and "link.fasta" in failed[0]


def test_a_folder_that_cannot_be_listed_fails_the_command(engine, tmp_path, monkeypatch,
                                                           capsys):
    fasta(tmp_path / "run" / "good.fasta")
    locked = fasta(tmp_path / "run" / "locked" / "S2.fasta").parent
    cannot_list(monkeypatch, "locked")
    assert cli.main(["--cli", str(tmp_path / "run"), "--out", str(tmp_path / "out")]) == 1
    assert f"{locked}\tFAILED: it cannot be read" in capsys.readouterr().out.splitlines()


def test_a_complete_run_with_reads_beside_it_still_succeeds(engine, tmp_path, capsys):
    fasta(tmp_path / "run" / "good.fasta")
    fasta(tmp_path / "run" / "r_R1.fastq.gz")
    fasta(tmp_path / "run" / "._good.fasta")
    assert cli.main(["--cli", str(tmp_path / "run"), "--out", str(tmp_path / "out")]) == 0
    assert "FAILED" not in capsys.readouterr().out


# --------------------------------------------------------- the console (B49, B54)
@pytest.mark.parametrize("redirected", ["stdout", "stderr"])
def test_a_stream_redirected_on_its_own_is_kept(monkeypatch, redirected):
    import ctypes

    other = {"stdout": "stderr", "stderr": "stdout"}[redirected]
    target, console = io.StringIO(), io.StringIO()
    kernel32 = SimpleNamespace(AttachConsole=lambda pid: 1)
    with monkeypatch.context() as patch:
        patch.setattr(cli, "os", SimpleNamespace(name="nt"))
        patch.setattr(ctypes, "windll", SimpleNamespace(kernel32=kernel32), raising=False)
        patch.setattr(cli, "open", lambda *a, **k: console, raising=False)
        patch.setattr(sys, redirected, target)
        patch.setattr(sys, other, None)
        cli.attach_console()
        got = getattr(sys, redirected), getattr(sys, other)
    assert got[0] is target and got[1] is console


def test_a_name_outside_the_code_page_does_not_fail_the_run(engine, tmp_path, monkeypatch):
    names = ["good", "z\u03b2\u03a9", "zz"]
    files = [str(fasta(tmp_path / f"{name}.fasta")) for name in names]
    raw = io.BytesIO()
    with monkeypatch.context() as patch:
        patch.setattr(sys, "stdout", io.TextIOWrapper(raw, encoding="cp1252"))
        code = cli.main(["--cli", *files, "--out", str(tmp_path / "out")])
        sys.stdout.flush()
        text = raw.getvalue().decode("utf-8")
    assert code == 0
    assert [line.split("\t")[0] for line in text.splitlines()] == names


# --------------------------------------------------------------- logs (B52, B55, B31)
def test_an_unusable_log_path_is_said_and_does_not_silence_the_run(engine, tmp_path, capsys):
    (tmp_path / "logs").mkdir()
    (tmp_path / "empty").mkdir()
    code = cli.main(["--cli", str(tmp_path / "empty"), "--out", str(tmp_path / "out"),
                     "--log", str(tmp_path / "logs")])
    err = capsys.readouterr().err
    assert code == 1
    assert "cannot write the log file" in err and str(tmp_path / "logs") in err
    assert "no FASTA assemblies found" in err


@pytest.mark.parametrize("flags, detailed", [([], False), (["-v"], True)])
def test_verbose_reaches_the_log_file(engine, tmp_path, flags, detailed):
    log = tmp_path / "run.log"
    code = cli.main(["--cli", str(fasta(tmp_path / "bad.fasta")), "--out", str(tmp_path / "out"),
                     "--log", str(log), *flags])
    LOG.debug("card: 40%")
    text = log.read_text(encoding="utf-8")
    assert code == 1 and "bad failed: cannot read this assembly" in text
    assert ("Traceback" in text) is detailed and (" DEBUG " in text) is detailed
    assert "40%" not in text


@pytest.mark.parametrize("error, traceback", [
    (HydraError("the bundled databases are missing"), False), (KeyError("card"), True)])
def test_the_reason_a_run_failed_is_in_its_own_log(engine, tmp_path, monkeypatch, error,
                                                   traceback):
    def fail(*_, **__):
        raise error

    monkeypatch.setattr(core, "_analyse", fail)
    seen = []
    handler = logging.Handler()
    handler.emit = seen.append
    LOG.addHandler(handler)
    before = len(LOG.handlers)
    with pytest.raises(type(error)):
        core.analyse([tmp_path], tmp_path / "out")
    text = (tmp_path / "out" / "hydra-win.log").read_text(encoding="utf-8")
    assert text.count(f"ERROR analysis failed: {error}") == 1
    assert ("Traceback" in text) is traceback
    assert not seen and len(LOG.handlers) == before   # the caller reports it on screen


# ------------------------------------------------------- import on a complete PC (B50)
@pytest.mark.parametrize("imported, gone, organisms_gone, code", [
    (["card"], [], ["saureus"], 0),
    ([], [], [], 0),            # nothing was missing: not a failure
    ([], ["card"], [], 1),
    ([], [], ["saureus"], 1),
])
def test_import_db_fails_only_while_something_is_missing(engine, tmp_path, monkeypatch, imported,
                                                         gone, organisms_gone, code):
    monkeypatch.setattr(core.databases, "import_folder", lambda store, folder: (imported, "message"))
    monkeypatch.setattr(core.databases, "missing", lambda store: gone)
    monkeypatch.setattr(core.databases, "organism_missing", lambda store: organisms_gone)
    assert cli.main(["--import-db", str(tmp_path)]) == code
