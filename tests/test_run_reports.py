"""What a run writes: names that hold, reports that are never lost, and errors that are told."""

from __future__ import annotations

import os
import time
from pathlib import Path
from types import SimpleNamespace

import pytest
from openpyxl import load_workbook

from hydra_amr.utils import HydraError
from hydra_win import core, excel
from test_excel import _result


class _Store:
    def __init__(self, root):
        self.root = root

    def is_installed(self, name):
        return True

    def installed(self):
        return {}


class _Pipeline:
    analysed: list = []

    def __init__(self, config, store, options):
        pass

    def run(self, assemblies, readsets, workdir):
        (name, path), = assemblies.items()
        Path(workdir).mkdir(parents=True)
        self.analysed.append(Path(path))
        if "bad" in name:
            raise HydraError("cannot read this assembly")
        return [_result(name)]


@pytest.fixture
def run(tmp_path, monkeypatch):
    """core.analyse without databases or BLAST+, into tmp_path/out."""
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(
        db_root=tmp_path / "db", work_root=tmp_path / "work"))
    monkeypatch.setattr(core.mashlite, "install", lambda: None)
    monkeypatch.setattr(core, "ensure_databases", lambda **_: {})
    monkeypatch.setattr(core, "DatabaseStore", _Store)
    monkeypatch.setattr(core.databases, "require_core", lambda store: None)
    monkeypatch.setattr(core, "Pipeline", _Pipeline)
    monkeypatch.setattr(_Pipeline, "analysed", [])

    def analyse(inputs, **options):
        events = []
        result = core.analyse(inputs, options.pop("out", tmp_path / "out"),
                              on_genome=events.append, **options)
        return result, [e for e in events if e.status != "running"]
    return analyse


def assembly(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">c\nACGT\n")
    return path


def title(workbook: Path) -> str:
    return load_workbook(workbook)["Summary"]["A1"].value


# ------------------------------------------------------ a file that disappears
@pytest.mark.parametrize("planned", [True, False])
def test_a_file_that_disappears_keeps_its_name_and_fails(run, tmp_path, planned):
    a = assembly(tmp_path / "patientA" / "contigs.fasta")
    b = assembly(tmp_path / "patientB" / "contigs.fasta")
    inputs = core.plan_genomes([a, b]) if planned else [a, b]
    a.unlink()
    result, events = run(inputs)
    assert [(e.genome.name, e.genome.path, e.status) for e in events] == [
        ("patientA_contigs", a, "failed"), ("patientB_contigs", b, "done")]
    assert str(a) in events[0].error and result.failed == {"patientA_contigs": events[0].error}
    assert list(result.workbooks) == ["patientB_contigs"] and len(result.genomes) == 2


def test_only_missing_files_is_a_run_where_all_failed(run, tmp_path):
    result, events = run([tmp_path / "typo.fasta"])
    assert list(result.failed) == ["typo"] and not result.workbooks
    with pytest.raises(HydraError, match="no FASTA assemblies"):
        run([])


def test_the_names_of_genomes_are_used_as_given(run, tmp_path):
    given = core.Genome("isolate 7", assembly(tmp_path / "x.fasta"), "x")
    result, _ = run([given, assembly(tmp_path / "in" / "isolate 7.fasta")])
    assert [g.name for g in result.genomes] == ["isolate 7", "in_isolate 7"]


# ------------------------------------------------- another file's report stays
def test_another_file_with_the_same_name_does_not_replace_a_report(run, tmp_path, caplog):
    out = tmp_path / "out"
    a = assembly(tmp_path / "patientA" / "contigs.fasta")
    b = assembly(tmp_path / "patientB" / "contigs.fasta")
    run(core.plan_genomes([a]))
    before = (out / "contigs" / "contigs.xlsx").read_bytes()

    result, (event,) = run(core.plan_genomes([b]))
    assert (out / "contigs" / "contigs.xlsx").read_bytes() == before
    # The event, the folder, the workbook and the result carry one name.
    name = "patientB_contigs"
    book = out / name / f"{name}.xlsx"
    assert (event.genome.name, event.genome.path, event.workbook) == (name, b, book)
    assert result.workbooks == {name: book} and title(book) == f"HYDRA-Win report: {name}"
    assert (book.parent / "hydra-win-source.txt").read_text() == f"{b}\n"
    assert any(str(a) in m and f"written as {name}" in m for m in caplog.messages)


def test_the_same_file_replaces_its_own_report(run, tmp_path):
    a = assembly(tmp_path / "patientA" / "contigs.fasta")
    b = assembly(tmp_path / "patientB" / "contigs.fasta")
    for _ in range(2):
        for path, name in ((a, "contigs"), (b, "patientB_contigs")):
            result, _events = run([path])
            assert list(result.workbooks) == [name]
    # In one list, in the other order: each still replaces its own.
    result, events = run(core.plan_genomes([b, a]))
    assert [(e.genome.name, e.genome.path) for e in events] == [
        ("patientB_contigs", b), ("contigs", a)]
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == [
        "contigs", "hydra-win.log", "patientB_contigs"]


def test_a_report_that_does_not_say_its_source_is_not_replaced(run, tmp_path):
    old = tmp_path / "out" / "S1" / "S1.xlsx"
    old.parent.mkdir(parents=True)
    old.write_bytes(b"made by an earlier version")
    result, _ = run([assembly(tmp_path / "in" / "S1.fasta")])
    assert list(result.workbooks) == ["in_S1"]
    assert old.read_bytes() == b"made by an earlier version"


# ------------------------------------------------------- workbooks not saved
def _refuse(monkeypatch, name, exc):
    """Fail, as the system does, when the workbook *name* is put in place."""
    real = os.replace

    def replace(source, target):
        if Path(target).name == name:
            raise exc
        real(source, target)
    monkeypatch.setattr(core.os, "replace", replace)


def test_a_workbook_open_in_excel_does_not_lose_the_genome(run, tmp_path, monkeypatch):
    files = [assembly(tmp_path / f"{n}.fasta") for n in ("S1", "S2")]
    run(files)
    before = (tmp_path / "out" / "S1" / "S1.xlsx").read_bytes()
    _refuse(monkeypatch, "S1.xlsx", PermissionError(13, "Permission denied"))
    result, events = run(files, cumulative=True)
    assert not result.failed and list(result.workbooks) == ["S2"]
    assert list(result.workbook_errors) == ["S1"]
    assert "close it and run again" in result.workbook_errors["S1"]
    first = events[0]
    assert (first.status, first.workbook) == ("done", None) and first.result is not None
    assert first.workbook_error == result.workbook_errors["S1"] and events[1].workbook_error == ""
    rows = load_workbook(result.cumulative)["Summary"].iter_rows(min_row=2, max_row=3,
                                                                 values_only=True)
    assert [r[0] for r in rows] == ["S1", "S2"]
    assert (tmp_path / "out" / "S1" / "S1.xlsx").read_bytes() == before


@pytest.mark.parametrize("writer, name", [("write_genome_workbook", "S1/S1.xlsx"),
                                          ("write_cumulative_workbook",
                                           "Cumulative_results.xlsx")])
def test_a_save_that_fails_part_way_leaves_the_old_workbook(run, tmp_path, monkeypatch,
                                                            writer, name):
    files = [assembly(tmp_path / f"{n}.fasta") for n in ("S1", "S2")]
    run(files, cumulative=True)
    book = tmp_path / "out" / name
    before = book.read_bytes()

    def full_disk(content, path, *_, **__):
        Path(path).write_bytes(b"PK half a work")
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(excel, writer, full_disk)
    result, _ = run(files, cumulative=True)
    assert book.read_bytes() == before and not list(book.parent.glob("*.part"))
    error = result.cumulative_error or result.workbook_errors["S1"]
    assert "NOT updated (No space left on device)" in error and "Excel" not in error


def test_a_cumulative_workbook_that_was_skipped_is_reported(run, tmp_path):
    good, bad = assembly(tmp_path / "S1.fasta"), assembly(tmp_path / "bad.fasta")
    result, _ = run([good, bad], cumulative=True)
    assert result.cumulative is None and len(result.results) < 2
    assert "needs at least two analysed genomes" in result.cumulative_error
    assert "earlier run" not in result.cumulative_error
    run([good, assembly(tmp_path / "S2.fasta")], cumulative=True)
    result, _ = run([good, bad], cumulative=True)
    assert "The one in the folder is from an earlier run" in result.cumulative_error
    assert run([good], cumulative=True)[0].cumulative_error
    assert run([good, bad])[0].cumulative_error == ""    # not asked for


# ------------------------------------------------------------ names and paths
def test_a_long_name_keeps_its_end_where_the_sample_number_is():
    names = [core.genome_name(f"{'run_' * 30}patient_{n}.fasta") for n in (1, 12)]
    assert [name[-10:] for name in names] == ["_patient_1", "patient_12"]
    assert all(len(name) <= 100 and name.startswith("run_run_") for name in names)
    # No space or dot at the cut, nor at the end.
    assert core.genome_name("x" * 47 + ". " + "-" * 40 + " ." + "y" * 49 + ".fasta") == \
        "x" * 47 + ".." + "y" * 49


def test_a_path_that_is_too_long_fails_before_the_analysis(run, tmp_path, monkeypatch):
    real = Path.touch

    def touch(self, *args, **kwargs):
        if len(str(self)) >= 260:
            raise FileNotFoundError(2, "No such file or directory")
        real(self, *args, **kwargs)
    monkeypatch.setattr(Path, "touch", touch)
    out = tmp_path / ("o" * (150 - len(str(tmp_path))))
    result, _ = run([assembly(tmp_path / f"{'n' * 70}.fasta"), assembly(tmp_path / "S1.fasta")],
                    out=out)
    assert "too long" in result.failed["n" * 70] and "shorter" in result.failed["n" * 70]
    assert [p.name for p in _Pipeline.analysed] == ["S1.fasta"]
    # Where the system takes long paths, nothing is refused.
    monkeypatch.setattr(Path, "touch", real)
    assert not run([tmp_path / f"{'n' * 70}.fasta"], out=out)[0].failed


# ------------------------------------------------------------ scratch folders
def test_scratch_folders_of_runs_that_never_ended_are_removed(run, tmp_path):
    work = tmp_path / "work"
    # run-*: from a version that also gave this name to the folders of --keep-temp.
    ages = {"scratch-old": 8, "scratch-of-a-pc-that-slept": 3, "kept-old": 8, "run-old": 8}
    for name, days in ages.items():
        (work / name / "g0").mkdir(parents=True)
        os.utime(work / name, (time.time() - days * 86400,) * 2)
    run([assembly(tmp_path / "S1.fasta")])
    assert sorted(p.name for p in work.iterdir()) == [
        "kept-old", "run-old", "scratch-of-a-pc-that-slept"]
    run([tmp_path / "S1.fasta"], keep_temp=True)
    assert len(list(work.glob("kept-*/g0"))) == 2
