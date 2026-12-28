"""Start-up, the Databases window and the database line of the main window.

The database folder, the downloads and the analysis are stand-ins: no network.
Skipped without a display.
"""

from __future__ import annotations

import logging
import threading
import time
from types import SimpleNamespace

import pytest

from hydra_win import core, databases, runtime

tk = pytest.importorskip("tkinter")


@pytest.fixture
def app(tmp_path, monkeypatch):
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from hydra_win import gui

    monkeypatch.setattr(runtime, "prepare", lambda: SimpleNamespace(db_root=tmp_path / "db"))
    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    window = gui.App(root, check_db=False)
    window.quiet = True
    yield window
    root.destroy()
    log.handlers[:], log.propagate, log.level = handlers, propagate, level


def until(app, condition, seconds: float = 10) -> None:
    deadline = time.monotonic() + seconds
    while not condition():
        assert time.monotonic() < deadline, "timed out"
        app.root.update()
        time.sleep(0.01)


def row(name: str, title: str, installed: bool = True, **more) -> dict:
    return {"name": name, "title": title, "route": "bundled", "installed": installed,
            "impact": "" if installed else f"{title} not screened"} | more


def card(installed: bool = True, **more) -> dict:
    return row("card", "CARD", installed, route="first launch", **more)


def saureus(missing=("spa",), **more) -> dict:
    return row("typing-saureus", "Staphylococcus aureus typing", missing=list(missing),
               route="bundled + first launch", **more)


@pytest.fixture
def store(app, monkeypatch):
    """What the database folder holds; a test changes `rows` as it goes."""
    state = SimpleNamespace(rows=[row("ncbi", "NCBI"), card()], error=None, threads=[])

    def status():
        state.threads.append(threading.current_thread())
        if state.error:
            raise state.error
        return [dict(r) for r in state.rows]

    monkeypatch.setattr(app, "database_status", status)
    monkeypatch.setattr(databases, "missing", lambda _store: [
        r["name"] for r in state.rows
        if not r["installed"] and not r["name"].startswith("typing-")])
    monkeypatch.setattr(databases, "organism_missing", lambda _store: [
        r["name"].removeprefix("typing-") for r in state.rows if r.get("missing")])
    return state


@pytest.fixture
def download(monkeypatch):
    """core.ensure_databases, which waits for `go` and then does `outcome()`."""
    state = SimpleNamespace(go=threading.Event(), calls=0, outcome=dict)

    def ensure(progress=None, offline=False):
        state.calls += 1
        assert state.go.wait(10)
        return state.outcome()

    monkeypatch.setattr(core, "ensure_databases", ensure)
    yield state
    state.go.set()


def state_of(button) -> str:
    return str(button["state"])


def run_result(tmp_path) -> SimpleNamespace:
    return SimpleNamespace(outdir=tmp_path, genomes=[1], failed={}, workbooks={}, cumulative=None,
                           cumulative_error="", missing_analyses={}, workbook_errors={})


def genome(folder, name: str = "a.fasta"):
    path = folder / name
    path.write_text(">c\nACGT\n")
    return path


# ------------------------------------------------ B2, B125: a part is missing
def test_a_missing_part_is_not_reported_as_every_database_installed(app, store):
    store.rows = [card(), saureus(error="the proxy refused spa.ridom.de")]
    dialog = app.show_databases()
    assert app.db_label.cget("text") == \
        "Databases: 1 of 2 ready · missing: typing-saureus (spa)"
    assert "Every database is installed" not in dialog.detail.cget("text")
    assert "Staphylococcus aureus typing: no spa data" in dialog.detail.cget("text")
    assert dialog.status_text(dialog.rows[1]) == \
        "Installed, except spa: the proxy refused spa.ridom.de"
    assert "missing" in dialog.tree.item(dialog.tree.get_children()[1], "tags")
    assert state_of(dialog.retry_button) == "normal"


def test_rows_without_an_error_key_are_shown(app, store):
    store.rows = [card(installed=False, reason="not installed yet"), saureus()]
    dialog = app.show_databases()
    assert [dialog.status_text(r) for r in dialog.rows] == [
        "MISSING: not installed yet", "Installed, except spa: not installed yet"]


def test_an_error_alone_keeps_retry_available(app, store):
    store.rows = [card(), saureus(missing=(), error="timed out")]
    dialog = app.show_databases()
    assert state_of(dialog.retry_button) == "normal"
    assert dialog.status_text(dialog.rows[1]) == \
        "Installed, but the last download failed: timed out"
    store.rows = [card(error=""), saureus(missing=(), error="")]
    dialog = app.show_databases()
    assert dialog.detail.cget("text") == "Every database is installed."
    assert state_of(dialog.retry_button) == "disabled"


def test_a_missing_part_at_the_end_of_the_list_is_in_view(app, store):
    app.root.deiconify()    # on Windows, the windows of a hidden one are hidden too
    store.rows = [row(f"db{n}", f"Database {n}") for n in range(21)] + [saureus()]
    dialog = app.show_databases()
    until(app, lambda: dialog.tree.winfo_viewable() and dialog.tree.winfo_height() > 100)
    until(app, lambda: dialog.tree.yview()[1] == 1.0)
    dialog.tree.yview_moveto(0)
    until(app, lambda: dialog.tree.yview()[0] == 0.0)
    dialog.fill(store.rows)                             # with the window open
    until(app, lambda: dialog.tree.yview()[1] == 1.0)
    # Windows gives the window its new size, for the text below the list, only later.
    dialog.win.geometry("900x900")
    until(app, lambda: dialog.win.winfo_height() == 900)
    until(app, lambda: dialog.tree.yview()[1] == 1.0)
    dialog.win.geometry("900x560")
    until(app, lambda: dialog.win.winfo_height() == 560)
    until(app, lambda: dialog.tree.yview()[1] == 1.0, 3)
    dialog.win.geometry("900x900")
    dialog.close()                                      # closed before it could scroll
    app.root.update()


def test_a_long_reason_is_shown_whole(app, store):
    reason = ("through the proxy proxy.hospital.example:8080: the certificate is not trusted, ask "
              "your IT department for the certificate of the proxy; directly: the connection "
              "timed out; with the Windows downloader: "
              "https://spa.ridom.de/dynamic/a-very-long-address-that-has-no-spaces/sparepeats.fasta"
              " answered HTTP 407")
    store.rows = [card(), saureus(error=reason), row("last", "Last")]
    dialog = app.show_databases()
    dialog.win.update()
    lines = [dialog.tree.item(iid, "values") for iid in dialog.tree.get_children()]
    assert [line[0] for line in lines if line[0]] == \
        ["CARD", "Staphylococcus aureus typing", "Last"]
    shown = [line[2] for line in lines[1:-1]]
    assert "".join("".join(shown).split()) == \
        "".join(f"Installed, except spa: {reason}".split())
    room = dialog.tree.column("status", "width")
    assert all(app.fonts["base"].measure(line) < room for line in shown)
    assert all("missing" in dialog.tree.item(iid, "tags")
               for iid in dialog.tree.get_children()[1:-1])


def test_the_failure_message_says_what_a_run_goes_without(app, store):
    store.rows = [card(), saureus()]
    app._handle(("db_done", {"typing-saureus": "timed out"}))
    assert app.status.cget("text").endswith("Runs go ahead without them: no spa data")
    store.rows = [card()]
    app._handle(("db_done", {"databases": "the disk is full"}))
    assert "go ahead without them" not in app.status.cget("text")


def test_the_next_start_fetches_a_missing_part(app, store, download):
    store.rows = [card(), saureus()]
    app.check_databases()
    until(app, lambda: download.calls == 1)
    assert app.db_label.cget("text") == "Getting 1 database(s)…"
    store.rows = [card(), saureus(missing=())]
    download.go.set()
    until(app, lambda: not app.busy)
    assert app.db_label.cget("text") == "Databases: all 2 ready"


# ------------------------------------------------ B27: import during a download
def test_import_waits_for_a_download(app, store, download, tmp_path, monkeypatch):
    imported = []
    monkeypatch.setattr(databases, "import_folder",
                        lambda _store, folder: (imported.append(folder), "imported card"))
    store.rows = [card(installed=False)]
    dialog = app.show_databases()
    assert state_of(dialog.import_button) == "normal"
    app.retry_downloads()
    assert state_of(dialog.import_button) == state_of(dialog.retry_button) == "disabled"
    assert "available when the download has finished" in dialog.detail.cget("text")
    assert "wait until" in app.import_databases(str(tmp_path))
    assert imported == []
    download.go.set()
    until(app, lambda: not app.busy)
    assert state_of(dialog.import_button) == state_of(dialog.retry_button) == "normal"
    assert app.import_databases(str(tmp_path)) == "imported card"
    assert imported == [str(tmp_path)]


# ------------------------------------------------ B9: genomes during a download
def test_genomes_can_be_added_during_a_download(app, store, download, tmp_path):
    app.retry_downloads()
    app.add_paths([genome(tmp_path)])
    assert [p.name for p in app.files] == ["a.fasta"] and app.notice_text == ""
    assert state_of(app.files_button) == state_of(app.folder_button) == "normal"
    assert state_of(app.run_button) == "disabled"
    download.go.set()
    until(app, lambda: not app.busy)
    assert state_of(app.run_button) == "normal"


def test_the_analysis_notice_goes_when_the_analysis_ends(app, store, tmp_path):
    go = threading.Event()
    app._start(go.wait, 10)
    assert state_of(app.files_button) == "disabled"
    app.add_paths([genome(tmp_path)])
    assert app.files == [] and app.notice_text.startswith("An analysis is running")
    go.set()
    app._handle(("run_done", run_result(tmp_path)))
    assert app.notice_text == "" and not app.notice.winfo_manager()


# ------------------------------------------------ B4: after a run
@pytest.mark.parametrize("ending", ["run_done", "run_failed"])
def test_a_run_updates_the_databases_shown(app, store, tmp_path, ending):
    event = (ending, run_result(tmp_path) if ending == "run_done" else "no BLAST+")
    store.rows = [card(installed=False)]
    app._start(lambda: None)
    dialog = app.show_databases()
    assert state_of(dialog.retry_button) == "disabled"
    assert "available when the analysis has finished" in dialog.detail.cget("text")
    app._handle(event)
    assert state_of(dialog.retry_button) == "normal"

    app._start(lambda: None)
    store.rows = [card()]  # the run downloaded it
    app._handle(event)
    assert app.db_label.cget("text") == "Databases: all 1 ready"
    assert dialog.detail.cget("text") == "Every database is installed."


# ------------------------------------------------ B12: an unreadable folder
def test_an_unreadable_folder_is_not_reported_as_installed(app, store):
    store.error = OSError("manifest.json is damaged")
    dialog = app.show_databases()
    text = dialog.detail.cget("text")
    assert "could not be read: manifest.json is damaged" in text and "Unzip" in text
    assert state_of(dialog.retry_button) == state_of(dialog.import_button) == "disabled"
    # Opened again, it looks again: the problem may be gone.
    store.error = None
    app.show_databases()
    assert "being prepared" in dialog.detail.cget("text")
    until(app, lambda: not app.busy)
    assert dialog.detail.cget("text") == "Every database is installed."
    assert app.db_label.cget("text") == "Databases: all 2 ready"


def test_looking_again_keeps_the_result_of_the_run_on_the_status_line(app, store):
    app.db_error = "manifest.json is damaged"
    app._start(lambda: None)
    app._handle(("run_failed", "no database folder"))
    until(app, lambda: not app.busy)
    assert app.status.cget("text") == "Analysis failed: see the log"


def test_a_run_that_worked_does_not_look_for_an_earlier_folder_problem(app, store, tmp_path):
    app.db_error = "manifest.json is damaged"
    app._start(lambda: None)
    app._handle(("run_done", run_result(tmp_path)))
    assert not app.busy and not app.db_error
    assert app.status.cget("text").startswith("Finished")


def test_a_slow_check_after_a_failed_run_keeps_its_message(app, store, monkeypatch):
    app.status.configure(text="Analysis failed: see the log")
    app.db_work = "preparing"
    app._explain_preparing()
    assert app.status.cget("text") == "Analysis failed: see the log"


# ------------------------------------------------ B83: the first start
def test_the_databases_are_prepared_off_the_window_thread(app, store, monkeypatch, tmp_path):
    go, threads = threading.Event(), []

    def prepare():
        threads.append(threading.current_thread())
        assert go.wait(10)
        return SimpleNamespace(db_root=tmp_path / "db")

    monkeypatch.setattr(runtime, "prepare", prepare)
    app.check_databases()
    assert app.db_label.cget("text") == "Preparing databases…"
    dialog = app.show_databases()  # must not wait for the copy either
    assert "being prepared" in dialog.detail.cget("text")
    until(app, lambda: app.status.cget("text").startswith("Preparing the databases"))
    go.set()
    until(app, lambda: not app.busy)
    assert threads and threading.main_thread() not in threads + store.threads
    assert app.status.cget("text") == "Ready"
    assert dialog.detail.cget("text") == "Every database is installed."


def test_a_failed_check_at_start_is_reported(app, store, monkeypatch):
    def prepare():
        raise OSError("no writable folder")

    monkeypatch.setattr(runtime, "prepare", prepare)
    app.check_databases()
    until(app, lambda: not app.busy)
    assert app.db_label.cget("text") == "Database folder problem (see the log)"
    assert "no writable folder" in app.log.get("1.0", "end")


def test_the_check_at_start_leaves_a_run_alone(app, store):
    app._start(lambda: None)
    app.check_databases()
    assert app.busy and app.db_work == "" and store.threads == []
