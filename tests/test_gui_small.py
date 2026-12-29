"""The window while databases download.

The database folder and the downloads are stand-ins: no network. Skipped
without a display.
"""

from __future__ import annotations

import logging
import os
import threading
import time
from types import SimpleNamespace

import pytest

from hydra_win import core, databases, runtime

# An X input method (ibus) can hang Tk on Linux; it is read when Tk starts.
os.environ["XMODIFIERS"] = "@im=none"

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


def until(app, condition, seconds: float = 5) -> None:
    deadline = time.monotonic() + seconds
    while not condition():
        assert time.monotonic() < deadline, "timed out"
        app.root.update()
        time.sleep(0.01)


def state_of(button) -> str:
    return str(button["state"])


# ------------------------------------------------ while databases download
@pytest.fixture
def genomes(app, tmp_path):
    for name in ("a", "b", "c"):
        (tmp_path / f"{name}.fasta").write_text(">c\nACGT\n")
    app.add_paths([tmp_path / f"{name}.fasta" for name in ("a", "b", "c")])
    app.tree.selection_set("g0")
    app._update_buttons()
    return app.files


@pytest.fixture
def work(app, monkeypatch):
    """Database work that goes on until the test ends it."""
    go = threading.Event()
    row = {"name": "card", "title": "CARD", "route": "first launch", "installed": True}
    monkeypatch.setattr(app, "database_status", lambda: go.wait(10) and [row])
    monkeypatch.setattr(databases, "missing", lambda _store: [])
    monkeypatch.setattr(databases, "organism_missing", lambda _store: [])
    monkeypatch.setattr(core, "ensure_databases", lambda progress=None: go.wait(10) and {})
    yield go
    go.set()


@pytest.mark.parametrize("start", ["check_databases", "retry_downloads"])
def test_genomes_and_settings_can_change_while_databases_arrive(app, genomes, work, start):
    getattr(app, start)()
    assert app.busy and app.db_work
    for button in (app.remove_button, app.clear_button, app.settings_button, app.browse_button,
                   app.cumulative_check):
        assert state_of(button) == "normal"
    assert state_of(app.run_button) == "disabled"

    app.remove_button.invoke()
    assert [p.name for p in app.files] == ["b.fasta", "c.fasta"]
    app.settings_button.invoke()
    app.settings_dialog.set("identity", "95")
    assert app.settings_dialog.ok()
    assert app.settings.min_identity == 95
    app.clear_button.invoke()
    assert app.files == [] and app.table_snapshot() == []
    assert app.busy                                     # none of it ended the work

    work.set()
    until(app, lambda: not app.busy)
    assert app.settings.min_identity == 95


def test_genomes_and_settings_are_refused_during_an_analysis(app, genomes, work):
    app._start(work.wait, 10)
    for button in (app.remove_button, app.clear_button, app.settings_button, app.browse_button,
                   app.cumulative_check, app.files_button, app.folder_button, app.run_button):
        assert state_of(button) == "disabled"
    app.remove_selected()                               # the Delete key
    app.clear()
    assert len(app.files) == 3
    assert app.open_settings() is None and app.settings_dialog is None
