"""The window's own logic, on a real (withdrawn) Tk window. Skipped without a display."""

from __future__ import annotations

import logging
import os
from pathlib import Path

import pytest

from hydra_win import __version__, core

# An X input method (ibus) can hang Tk on Linux; it is read when Tk starts.
os.environ["XMODIFIERS"] = "@im=none"

tk = pytest.importorskip("tkinter")


@pytest.fixture
def app():
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from hydra_win import gui

    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    window = gui.App(root, check_db=False)
    window.quiet = True
    yield window
    root.destroy()
    log.handlers[:], log.propagate, log.level = handlers, propagate, level


def touch(path: Path, text: str = ">c\nACGT\n") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def test_the_window_opens_even_when_tk_refuses_the_logo(monkeypatch):
    """The logo is decoration; a window that will not open without it is worse.

    Tk on Windows intermittently refuses `image create photo` with a bare
    TclError, which used to take the whole window - and the test suite - down
    with it.
    """
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from hydra_win import gui

    def refuse(*_args, **_kwargs):
        raise tk.TclError()

    monkeypatch.setattr(gui.tk, "PhotoImage", refuse)
    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    try:
        window = gui.App(root, check_db=False)
        assert window.root.title().startswith("HYDRA-Win")
        assert window._image(48) is None
    finally:
        root.destroy()
        log.handlers[:], log.propagate, log.level = handlers, propagate, level


def test_branding(app):
    assert app.root.title() == f"HYDRA-Win {__version__}"


def test_fastq_is_refused_with_one_notice(app, tmp_path):
    for name in ("a_R1.fastq.gz", "a_R2.fastq.gz", "b_R1.fq.gz", "b_R2.fq.gz"):
        touch(tmp_path / "reads" / name, "@r\nA\n+\nI\n")
    touch(tmp_path / "reads" / "a.fasta")
    app.add_paths([tmp_path / "reads"])
    assert [p.name for p in app.files] == ["a.fasta"]
    assert app.notice_text.startswith("4 FASTQ read files were not added.")
    assert app.notice.winfo_manager() == "pack"
    assert [r["sample"] for r in app.table_snapshot()] == ["a"]
    app.dismiss_notice()
    assert not app.notice.winfo_manager()


def test_duplicate_names_are_visible(app, tmp_path):
    app.add_paths([touch(tmp_path / "run1" / "S.fasta"), touch(tmp_path / "run2" / "S.fasta")])
    rows = app.table_snapshot()
    assert [r["sample"] for r in rows] == ["run1_S", "run2_S"]
    assert [r["file"] for r in rows] == [str(Path(run, "S.fasta")) for run in ("run1", "run2")]
    assert "renamed" in rows[0]["tags"] and "renamed" in rows[1]["tags"]
    assert "S.fasta → run2_S" in app.rename_label.cget("text")
    assert str(app.run_button["state"]) == "normal"
    app.add_paths([tmp_path / "run1" / "S.fasta"])  # the same file twice is one genome
    assert len(app.files) == 2


def test_settings_dialog_validates_and_applies(app):
    dialog = app.open_settings()
    dialog.set("identity", "150")
    assert "between 0 and 100" in dialog.error.cget("text")
    assert dialog.ok() is False and app.settings_dialog is dialog
    dialog.set("identity", "95")
    dialog.set("threads", "2")
    assert dialog.ok() is True and app.settings_dialog is None
    assert app.settings == core.Settings(min_identity=95, threads=2)
    assert "≥ 95%" in app.settings_summary.cget("text")
    dialog = app.open_settings()
    dialog.reset()
    dialog.ok()
    assert app.settings == core.Settings()
    assert app.settings_summary.cget("text").startswith("Thresholds: Automatic")


def test_automatic_settings_follow_the_ones_that_are_set(app):
    dialog = app.open_settings()
    assert dialog.vars["card.identity"].get() == "80"
    dialog.set("gene_identity", "70")
    assert dialog.vars["card.identity"].get() == "70"
    assert "which genes count" in dialog.notes["card.identity"].cget("text")
    assert dialog.vars["vfdb.identity"].get() == "80"
    dialog.set("identity", "85")
    assert dialog.vars["card.identity"].get() == dialog.vars["vfdb.identity"].get() == "85"
    dialog.set("identity", None)
    dialog.set("gene_identity", None)
    assert dialog.vars["card.identity"].get() == "80"
    dialog.set("card.coverage", "75")
    dialog.count_other.set(True)
    assert dialog.ok()
    assert app.settings == core.Settings(count_other=True, per_database={"card": (None, 75.0)})
    assert "2 more changed" in app.settings_summary.cget("text")
    dialog = app.open_settings()                       # reopened as it was left
    assert dialog.vars["card.coverage"].get() == "75" and dialog.count_other.get()
    dialog.reset()
    assert dialog.ok() and app.settings == core.Settings()


def test_the_page_does_not_offer_90_as_ncbis_cutoff(app):
    dialog = app.open_settings()
    assert dialog.vars["gene_identity"].get() == "varies"
    dialog.auto["gene_identity"].set(False)             # unticked, nothing typed yet
    dialog._update()
    assert "must be a number" in dialog.error.cget("text") and dialog.ok() is False
    dialog.set("gene_identity", "90")
    assert "stricter ones too" in dialog.notes["gene_identity"].cget("text")
    dialog.cancel()


def test_a_preset_fills_in_another_tools_cutoffs(app, monkeypatch):
    from hydra_win import gui
    monkeypatch.setattr(gui.messagebox, "askyesno", lambda *a, **k: True)
    dialog = app.open_settings()
    assert dialog.preset.get() == "Automatic (recommended)"
    dialog.use_preset("abricate (80% / 80%)")
    assert dialog.vars["plasmidfinder.identity"].get() == "80"
    dialog.set("coverage", "77")
    assert dialog.preset.get() == core.CUSTOM_PRESET
    dialog.use_preset("Automatic (recommended)")
    assert dialog.ok() and app.settings == core.Settings()


def test_a_preset_does_not_overwrite_a_cutoff_typed_by_hand_unless_asked(app, monkeypatch):
    """A typed cut-off is the user's own choice. Choosing a preset must ask before
    it replaces one, and a 'No' leaves the typed value and the box as they were."""
    from hydra_win import gui
    asked = []
    monkeypatch.setattr(gui.messagebox, "askyesno",
                        lambda *a, **k: asked.append(a) or False)
    dialog = app.open_settings()
    dialog.set("identity", "91")
    dialog.use_preset("abricate (80% / 80%)")
    assert asked, "the preset must ask before replacing a typed cut-off"
    assert dialog.vars["identity"].get() == "91"
    assert dialog.preset.get() == core.CUSTOM_PRESET


def test_contradicting_settings_are_explained(app):
    dialog = app.open_settings()
    dialog.set("partial_coverage", "95")
    assert "cannot be above" in dialog.error.cget("text")
    assert dialog.ok() is False
    dialog.set("gene_coverage", "98")
    assert dialog.error.cget("text") == ""
    dialog.cancel()


def test_the_settings_buttons_stay_on_screen(app):
    dialog = app.open_settings()
    dialog.win.update()
    assert dialog.win.winfo_height() <= app.root.winfo_screenheight()
    assert dialog.error.master.winfo_y() + dialog.error.master.winfo_height() \
        <= dialog.win.winfo_height()
    dialog.cancel()


def test_about_window(app):
    app.show_about()
    texts = [w.cget("text") for w in app.about_window.winfo_children() if isinstance(w, tk.Label)]
    assert "HYDRA-Win" in texts and "Giovanni Lorenzin · IOWA-BioTech" in texts
    assert any("github.com/iowa69/hydra" in t for t in texts)
    app.about_window.destroy()


def test_databases_dialog_shows_each_database_and_why_it_is_missing(app, tmp_path,
                                                                     monkeypatch):
    from hydra_amr.db.manager import DatabaseStore

    from hydra_win import databases

    store = DatabaseStore(tmp_path / "db")
    (store.root / "prot" / "amrfinderplus").mkdir(parents=True)
    store.record("protein", kind="prot", path="prot/amrfinderplus", version="2026-05-15.1")
    databases.record_outcome(store, "pubmlst", "the proxy server requires authentication "
                                               "(HTTP 407)")
    monkeypatch.setattr(type(app), "database_status",
                        lambda self: databases.status(store))
    dialog = app.show_databases()
    assert len(dialog.rows) == len(databases.ALL)
    statuses = {r["name"]: dialog.status_text(r) for r in dialog.rows}
    assert statuses["protein"].startswith("Installed")
    assert statuses["pubmlst"] == "MISSING: the proxy server requires authentication (HTTP 407)"
    assert "PubMLST (no MLST)" in app.db_label.cget("text")
    assert "NO MLST" in dialog.detail.cget("text")
    assert str(dialog.retry_button["state"]) == "normal"
    dialog.close()
    assert app.db_dialog is None
