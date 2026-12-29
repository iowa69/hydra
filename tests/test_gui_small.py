"""The window while databases download, and on a small screen.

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

#: What 1366x768 at 125% leaves above the taskbar, before scaling. Narrower than
#: that (1092), so that it also fits the 1024x768 screen of the Windows tests.
SMALL = 1000, 566


@pytest.fixture
def app(tmp_path, monkeypatch):
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from hydra_win import gui

    monkeypatch.setattr(gui, "_work_area", lambda window: (
        0, 0, *(int(side * gui._scale(window)) for side in SMALL)))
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


# ------------------------------------------------ 1366x768 at 125%
def rows(missing: int = 0) -> list[dict]:
    """As many databases as there are; the last *missing* have a part missing."""
    return [{"name": f"db{n}", "title": f"Organism {n} typing", "route": "bundled",
             "installed": True, "impact": "",
             "missing": ["cap data"] if n >= 21 - missing else [],
             "error": "the proxy refused it" if n >= 21 - missing else ""} for n in range(21)]


def buttons_in(widget) -> list:
    found = [widget] if widget.winfo_class() == "TButton" else []
    return found + [b for child in widget.winfo_children()
                    if child.winfo_class() != "Toplevel" for b in buttons_in(child)]


def fits(window, widgets) -> bool:
    """The window ends above the taskbar and shows all of *widgets*."""
    from hydra_win import gui

    end = window.winfo_rooty() + window.winfo_height()
    return end <= gui._work_area(window)[3] and all(
        w.winfo_viewable() and w.winfo_height() >= w.winfo_reqheight()
        and w.winfo_rooty() + w.winfo_height() <= end for w in widgets)


def show(app, window) -> None:
    """Windows hides what belongs to a hidden main window, and sizes it only when shown."""
    app.root.deiconify()
    until(app, lambda: window.winfo_viewable() and window.winfo_height() > 100)


def test_the_databases_window_keeps_its_buttons_on_a_small_screen(app, monkeypatch):
    monkeypatch.setattr(app, "database_status", rows)
    dialog = app.show_databases()
    show(app, dialog.win)
    buttons = buttons_in(dialog.win)
    assert [b.cget("text") for b in buttons] == ["Retry download", "Import from folder…", "Close"]
    until(app, lambda: fits(dialog.win, [*buttons, dialog.detail]))
    assert dialog.tree.yview()[1] < 1                   # the list is what gives way

    # More text below the list, with the window open: the list makes room for it.
    before = dialog.tree.winfo_height(), dialog.detail.winfo_height()
    dialog.fill(rows(missing=8))
    until(app, lambda: dialog.detail.winfo_height() > before[1])
    until(app, lambda: dialog.tree.winfo_height() < before[0])
    until(app, lambda: fits(dialog.win, [*buttons, dialog.detail]))
    first = dialog.missing_lines[0]
    until(app, lambda: dialog.tree.bbox(first))         # and still shows what is missing
    dialog.close()


def test_the_other_windows_keep_their_buttons_on_a_small_screen(app):
    show(app, app.root)
    until(app, lambda: fits(app.root, [*buttons_in(app.root), app.log, app.db_link]))
    dialog = app.open_settings()
    show(app, dialog.win)
    until(app, lambda: fits(dialog.win, buttons_in(dialog.error.master)))
    assert dialog.canvas.yview()[1] < 1
    dialog.cancel()
