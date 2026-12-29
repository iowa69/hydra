"""The genome table, a run and quitting, on a real (withdrawn) Tk window.

``core.analyse`` is replaced throughout: no engine, no BLAST+, no network.
"""

from __future__ import annotations

import logging
import os
import subprocess
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from hydra_win import core, excel

tk = pytest.importorskip("tkinter")

# Tk's X input method can stall for minutes on a Linux desktop.
os.environ["XMODIFIERS"] = "@im=none"


@pytest.fixture
def app(monkeypatch):
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from hydra_win import gui

    # Nothing here may look at (or create) this computer's own database folder.
    monkeypatch.setattr(gui.App, "database_status", lambda self: [
        {"name": "card", "title": "CARD", "route": "first launch", "installed": True,
         "missing": [], "error": "", "version": "1", "impact": ""}])
    monkeypatch.setattr(excel, "headline", lambda result, missing=None: {"species": result})
    # Several table tests stand a plain string in for the result, because the table
    # is their subject. Let the Reserve flags see a real one and pass the rest by.
    monkeypatch.setattr(core, "reserve_text",
                        lambda result, real=core.reserve_text:
                        real(result) if hasattr(result, "hits") else "")
    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    window = gui.App(root, check_db=False)
    window.quiet = True
    yield window
    try:
        root.destroy()
    except tk.TclError:
        pass  # the test closed the window
    log.handlers[:], log.propagate, log.level = handlers, propagate, level


def assembly(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">c\nACGT\n")
    return path


def event(genome, status, **values):
    out = core.GenomeEvent(genome, status, **{k: v for k, v in values.items()
                                              if k != "workbook_error"})
    out.workbook_error = values.get("workbook_error", "")
    return out


def result(genomes, outdir, **values):
    out = core.AnalysisResult(outdir=outdir, results=[], cumulative=None, log_path=None,
                              databases=[], genomes=genomes,
                              workbooks=values.pop("workbooks", {}))
    out.workbook_errors = {}
    for name, value in values.items():
        setattr(out, name, value)
    return out


def run(app, monkeypatch, outdir, analyse) -> None:
    """Click Run with *analyse* in place of the engine, and wait for the end."""
    monkeypatch.setattr(core, "analyse", analyse)
    app.out_var.set(str(outdir))
    app.run()
    deadline = time.monotonic() + 10
    while app.busy and time.monotonic() < deadline:
        app.root.update()
        time.sleep(0.01)
    assert not app.busy


def log_text(app) -> str:
    return app.log.get("1.0", "end")


# ------------------------------------------------------------------ the table
def test_removing_genomes_selects_no_others(app, tmp_path):
    app.add_paths([assembly(tmp_path / f"{name}.fasta") for name in "ABCDE"])
    app.tree.selection_set(("g0", "g2"))
    app.remove_selected()
    assert [r["sample"] for r in app.table_snapshot()] == ["B", "D", "E"]
    assert app.tree.selection() == () and str(app.remove_button["state"]) == "disabled"
    app.remove_selected()                               # a second click removes nothing
    assert len(app.files) == 3


def test_adding_genomes_keeps_the_selection(app, tmp_path):
    app.add_paths([assembly(tmp_path / f"{name}.fasta") for name in "AB"])
    app.tree.selection_set(("g1",))
    app.add_paths([assembly(tmp_path / "C.fasta")])
    assert app.tree.selection() == ("g1",)


def test_files_are_looked_up_once(app, tmp_path, monkeypatch):
    """On a network drive every look-up takes a moment."""
    app.add_paths([assembly(tmp_path / f"S{n}" / "contigs.fasta") for n in range(5)])
    asked, scan, said = [], core.scan_inputs, []
    for name in ("stat", "resolve"):
        def look_up(self, *args, real=getattr(Path, name), **kwargs):
            asked.append(self.parent.name)
            return real(self, *args, **kwargs)
        monkeypatch.setattr(Path, name, look_up)
    monkeypatch.setattr(core, "scan_inputs", lambda paths: (
        said.append(app.status.cget("text")), scan(paths))[1])
    app.add_paths([assembly(tmp_path / "new" / "contigs.fasta")])
    app.tree.selection_set(("g0",))
    app.remove_selected()
    assert set(asked) == {"new"}
    assert said == ["Looking for assemblies…"] and app.status.cget("text") == "Ready"
    assert "0 B" not in [r["size"] for r in app.table_snapshot()]


# ---------------------------------------------------------------------- a run
def test_a_missing_file_does_not_move_results_to_another_row(app, tmp_path, monkeypatch):
    files = [assembly(tmp_path / "run1" / "S.fasta"), assembly(tmp_path / "run2" / "S.fasta"),
             assembly(tmp_path / "run2" / "T.fasta")]
    app.add_paths(files)
    files[0].unlink()
    seen = []

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        seen.extend(inputs)
        on_genome(event(inputs[0], "failed", error="file not found"))
        for genome in inputs[1:]:
            on_genome(event(genome, "done", result=f"species of {genome.name}"))
        return result(inputs, outdir, failed={"run1_S": "file not found"})

    run(app, monkeypatch, tmp_path / "out", analyse)
    assert [(g.name, g.path) for g in seen] == list(zip(("run1_S", "run2_S", "T"), files))
    rows = [(r["sample"], r["status"], r["species"]) for r in app.table_snapshot()]
    assert rows == [("run1_S", "Failed", ""), ("run2_S", "Done", "species of run2_S"),
                    ("T", "Done", "species of T")]
    assert app.status.cget("text").startswith("Finished: 2 of 3 genomes analysed. 1 failed")


def test_a_row_takes_the_name_the_run_gave_its_report(app, tmp_path, monkeypatch):
    files = [assembly(tmp_path / "contigs.fasta"), assembly(tmp_path / "T.fasta")]
    app.add_paths(files)
    book = tmp_path / "out" / "contigs_2" / "contigs_2.xlsx"

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        # The results folder holds another contigs.fasta's report already.
        final = core.Genome(name="contigs_2", path=inputs[0].path, base="contigs")
        on_genome(event(inputs[0], "running"))
        on_genome(event(final, "done", result="E. coli", workbook=book))
        on_genome(event(inputs[1], "done", result="S. aureus"))
        return result([final, inputs[1]], outdir, workbooks={"contigs_2": book})

    run(app, monkeypatch, tmp_path / "out", analyse)

    def shown():
        return [(r["sample"], r["status"], r["species"]) for r in app.table_snapshot()]
    expected = [("contigs_2", "Done", "E. coli"), ("T", "Done", "S. aureus")]
    assert shown() == expected
    assert "renamed" in app.table_snapshot()[0]["tags"]
    assert "contigs.fasta → contigs_2" in app.rename_label.cget("text")
    app.add_paths([assembly(tmp_path / "U.fasta")])     # redraws the table
    assert shown() == [*expected, ("U", "Ready", "")]

    opened = []
    monkeypatch.setattr(app, "_open", opened.append)
    monkeypatch.setattr(app.tree, "identify_row", lambda _y: "g0")
    app.on_double_click(SimpleNamespace(y=0))
    assert opened == [book]


def test_a_result_is_dropped_when_the_planned_name_changes(app, tmp_path, monkeypatch):
    app.add_paths([assembly(tmp_path / "run1" / "S.fasta"),
                   assembly(tmp_path / "run2" / "S.fasta")])

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        for genome in inputs:
            on_genome(event(genome, "done", result="E. coli"))
        return result(inputs, outdir)

    run(app, monkeypatch, tmp_path / "out", analyse)
    app.tree.selection_set(("g0",))
    app.remove_selected()                               # run2_S is now plain S
    assert [(r["sample"], r["status"]) for r in app.table_snapshot()] == [("S", "Ready")]


def test_a_finished_row_keeps_its_report_when_its_planned_name_changes(app, tmp_path,
                                                                       monkeypatch):
    app.add_paths([assembly(tmp_path / "S1" / "contigs.fasta")])
    book = tmp_path / "out" / "contigs" / "contigs.xlsx"

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        on_genome(event(inputs[0], "done", result="E. coli", workbook=book))
        return result(inputs, outdir, workbooks={"contigs": book})

    run(app, monkeypatch, tmp_path / "out", analyse)
    app.add_paths([assembly(tmp_path / "S2" / "contigs.fasta")])   # both now get their folder
    assert [(r["sample"], r["status"], r["species"]) for r in app.table_snapshot()] == [
        ("contigs", "Done", "E. coli"), ("S2_contigs", "Ready", "")]


def test_what_was_not_saved_is_said_before_the_path_and_in_a_notice(app, tmp_path,
                                                                    monkeypatch):
    app.add_paths([assembly(tmp_path / "A.fasta"), assembly(tmp_path / "B.fasta")])
    book = tmp_path / "out" / "B" / "B.xlsx"

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        on_genome(event(inputs[0], "done", result="E. coli", workbook_error="open in Excel"))
        on_genome(event(inputs[1], "done", result="E. coli", workbook=book))
        return result(inputs, outdir, workbooks={"B": book},
                      workbook_errors={"A": "open in Excel"},
                      cumulative_error="Cumulative_results.xlsx was NOT updated")

    run(app, monkeypatch, tmp_path / "out", analyse)
    rows = app.table_snapshot()
    assert [(r["status"], r["species"]) for r in rows] == [("Not saved", "E. coli"),
                                                           ("Done", "E. coli")]
    assert "failed" in rows[0]["tags"]
    assert app.status.cget("text") == (
        "Finished: 2 of 2 genomes analysed. 1 workbook not saved. "
        f"Cumulative_results.xlsx was NOT updated. 1 workbook in {tmp_path / 'out'}")
    assert app.notice_text == "A: open in Excel\nCumulative_results.xlsx was NOT updated"


def test_a_long_status_is_wrapped_not_cut(app):
    app.root.deiconify()
    app.root.update()
    app.status.configure(text="a long results folder / " * 40)
    app.root.update()
    assert app.status.winfo_reqwidth() <= app.status.master.winfo_width()
    assert app.log.winfo_rooty() + app.log.winfo_height() \
        <= app.root.winfo_rooty() + app.root.winfo_height()


# ------------------------------------------------------------ nothing is silent
def test_a_path_that_cannot_be_opened_is_reported(app, tmp_path, monkeypatch):
    from hydra_win import gui

    def refuse(_path):
        raise OSError(1155, "No application is associated with the specified file")

    monkeypatch.setattr(gui, "open_path", refuse)
    app.last_output = tmp_path
    app.open_results()
    assert "No application is associated" in log_text(app)
    app.last_output = tmp_path / "gone"
    app.open_results()
    assert "moved or deleted" in log_text(app)


def test_an_error_in_a_callback_reaches_the_log_and_updates_go_on(app, monkeypatch):
    def fail(_event):
        monkeypatch.undo()
        raise ValueError("bad event")

    monkeypatch.setattr(app, "_handle", fail)
    app.events.put(("log", "lost"))
    app.events.put(("log", "still here"))
    deadline = time.monotonic() + 5
    while "still here" not in log_text(app) or "bad event" not in log_text(app):
        assert time.monotonic() < deadline
        app.root.update()
        time.sleep(0.01)


# ------------------------------------------------------------------- quitting
def test_quitting_stops_the_search_and_leaves_no_scratch_folder(app, tmp_path, monkeypatch):
    from hydra_win import gui

    app.add_paths([assembly(tmp_path / "A.fasta")])
    scratch = tmp_path / "work" / "run-1"
    children, searching = [], threading.Event()

    def analyse(inputs, outdir, *, progress, **_kwargs):
        scratch.mkdir(parents=True)
        try:
            for _database in range(3):
                try:
                    progress(0.1, "Searching")
                    searching.set()
                    # As the engine does it: nobody holds the Popen object.
                    children.append(subprocess.run(
                        ["blastn", "-c", "import time; time.sleep(60)"],
                        executable=sys.executable))
                except Exception:  # noqa: BLE001 - as the engine does between searches
                    pass
        finally:
            scratch.rmdir()

    monkeypatch.setattr(core, "analyse", analyse)
    monkeypatch.setattr(gui.messagebox, "askyesno", lambda *_a, **_k: True)
    app.out_var.set(str(tmp_path / "out"))
    app.run()
    assert searching.wait(5)
    started = time.monotonic()
    app.on_close()
    assert time.monotonic() - started < 4
    assert not app.run_thread.is_alive() and not scratch.exists()
    assert len(children) == 1 and children[0].returncode != 0
    with pytest.raises(tk.TclError):
        app.root.winfo_exists()


# ------------------------------------------------- files given to the program
def test_files_dropped_on_the_icon_are_added(app, tmp_path, monkeypatch):
    from hydra_win import gui

    fasta = assembly(tmp_path / "EC958.fasta")
    app.root.mainloop = lambda: None
    monkeypatch.setattr(gui, "_dpi_aware", lambda: None)
    monkeypatch.setattr(gui, "make_root", lambda: app.root)
    monkeypatch.setattr(gui, "App", lambda _root: app)
    assert gui.main([str(fasta)]) == 0
    assert app.files == [fasta] and app.notice_text == ""


def test_options_without_cli_are_named_as_ignored(app, tmp_path):
    from hydra_win import gui

    fasta = assembly(tmp_path / "EC958.fasta")
    other = assembly(tmp_path / "results" / "old.fasta").parent
    gui._add_arguments(app, [str(fasta), "--out", str(other)])
    assert app.files == [fasta]                         # --out's value is not an input
    assert app.notice_text == (f"Ignored: --out {other}. Options only work together with "
                               "--cli.")


def test_a_genome_whose_markers_threaten_a_reserve_agent_is_marked(app, tmp_path, monkeypatch):
    """A tint of its own, not the one a renamed row wears: the two mean very
    different things and a reader must be able to tell them apart."""
    import test_excel_matrix as matrix
    files = [assembly(tmp_path / "A.fasta"), assembly(tmp_path / "B.fasta")]
    app.add_paths(files)
    flagged = matrix._usa300(genes=("mecA",))
    plain = matrix._ec958(genes=("blaTEM-1",))

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        on_genome(event(inputs[0], "done", result=flagged))
        on_genome(event(inputs[1], "done", result=plain))
        return result(list(inputs), outdir)

    run(app, monkeypatch, tmp_path / "out", analyse)
    rows = app.table_snapshot()
    assert "alert" in rows[0]["tags"]
    assert "alert" not in rows[1]["tags"]


def test_a_failed_rerun_does_not_keep_the_alert_tint_of_the_run_before(app, tmp_path, monkeypatch):
    """A row that was alerted and is then run again must not keep the red tint
    from the earlier result once the new run has failed: the tint would claim a
    result that this run did not produce."""
    import test_excel_matrix as matrix
    files = [assembly(tmp_path / "A.fasta")]
    app.add_paths(files)
    flagged = matrix._usa300(genes=("mecA",))

    def analyse(inputs, outdir, *, on_genome, **_kwargs):
        on_genome(event(inputs[0], "done", result=flagged))
        on_genome(event(inputs[0], "failed", error="boom"))
        return result(list(inputs), outdir)

    run(app, monkeypatch, tmp_path / "out", analyse)
    rows = app.table_snapshot()
    assert "alert" not in rows[0]["tags"]
