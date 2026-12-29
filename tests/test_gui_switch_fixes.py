"""Settings opened again and again, a preset over typed cut-offs, and the table's Reserve
alert, on real widgets. Skipped without a display."""

from __future__ import annotations

import ctypes
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from hydra_win import core, excel

# The first test hands the input method back to the program it starts.
os.environ["XMODIFIERS"] = "@im=none"

tk = pytest.importorskip("tkinter")

ABRICATE, STARAMR = "abricate (80% / 80%)", "staramr (98% / 60%)"
AUTOMATIC = "Automatic (recommended)"


@pytest.fixture
def app(monkeypatch):
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    from hydra_win import gui

    monkeypatch.setattr(gui.App, "database_status", lambda self: [])
    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    window = gui.App(root, check_db=False)
    window.quiet = True
    yield window
    root.destroy()
    log.handlers[:], log.propagate, log.level = handlers, propagate, level


# ------------------------------------------------------------ opening Settings
REOPEN = """
from hydra_win import gui
root = gui.make_root()
app = gui.App(root, check_db=False)
root.update()
for n in range(1, 11):
    app.settings_button.invoke()
    root.update()
    app.settings_dialog.cancel()
    root.update()
    print(n, flush=True)
"""


def test_settings_opens_ten_times_in_a_row(app):
    """In a program of its own, with the desktop's input method: a hang inside Tk
    cannot be interrupted from Python, and Tk reads XMODIFIERS only when it starts."""
    from hydra_win import gui

    env = {**os.environ, "XMODIFIERS": "@im=ibus",
           "PYTHONPATH": str(Path(gui.__file__).resolve().parents[1])}
    try:
        done = subprocess.run([sys.executable, "-c", REOPEN], env=env, capture_output=True,
                              text=True, timeout=60)
    except subprocess.TimeoutExpired as exc:
        out = exc.stdout or b""
        opened = (out if isinstance(out, str) else out.decode()).split()
        pytest.fail(f"Settings hung after it had opened {len(opened)} times")
    assert done.returncode == 0, done.stderr
    assert done.stdout.split() == [str(n) for n in range(1, 11)]


def test_tk_does_not_wait_for_an_x_input_method(app):
    if app.root.tk.call("tk", "windowingsystem") != "x11":
        pytest.skip("X11 only")
    assert not app.root.tk.getboolean(app.root.tk.call("tk", "useinputmethods"))


# --------------------------------------------------- a preset over typed values
@pytest.fixture
def asked(monkeypatch):
    """The questions put to the user, each answered with ``asked.answer``."""
    from hydra_win import gui

    class Asked(list):
        answer = False

    questions = Asked()
    monkeypatch.setattr(gui.messagebox, "askyesno",
                        lambda _title, text, **_k: questions.append(text) or questions.answer)
    return questions


def pick(dialog, name: str) -> None:
    """Choose *name* in the real box, which shows it before the program hears of it."""
    box = next(w for w in dialog.page.winfo_children() if w.winfo_class() == "TCombobox")
    box.current(list(core.PRESETS).index(name))
    box.event_generate("<<ComboboxSelected>>")


def everything(dialog) -> dict:
    return {"preset": dialog.preset.get(), "count_other": dialog.count_other.get(),
            "error": dialog.error.cget("text"),
            **{key: (dialog.auto[key].get(), dialog.vars[key].get(),
                     dialog.notes[key].cget("text"), str(dialog.spins[key].cget("state")))
               for key in dialog.vars}}


@pytest.mark.parametrize("typed", [{"identity": "91"}, {"card.coverage": "77"},
                                   {"identity": "80", "coverage": "80", "vfdb.identity": "70"},
                                   {"identity": "abc"}],
                         ids=["one", "one-database", "over-a-preset", "not-a-number"])
def test_no_leaves_every_value_and_the_preset_box_as_they_were(app, asked, typed):
    dialog = app.open_settings()
    dialog.count_other.set(True)
    for key, text in {**typed, "threads": "2", "gene_identity": "95"}.items():
        dialog.set(key, text)
    before = everything(dialog)
    assert before["preset"] == core.CUSTOM_PRESET
    pick(dialog, STARAMR)
    assert len(asked) == 1 and "staramr" in asked[0]
    assert everything(dialog) == before


def test_yes_replaces_the_database_cutoffs_and_nothing_else(app, asked):
    asked.answer = True
    dialog = app.open_settings()
    for key, text in {"identity": "91", "card.identity": "77", "threads": "2",
                      "gene_identity": "95"}.items():
        dialog.set(key, text)
    pick(dialog, STARAMR)
    assert len(asked) == 1 and dialog.preset.get() == STARAMR
    assert dialog.ok()
    assert app.settings == core.Settings(min_identity=98, min_coverage=60, threads=2,
                                         gene_identity=95)


@pytest.mark.parametrize("key, text", [("threads", "2"), ("min_contig", "500"),
                                       ("gene_identity", "95"), ("mutation_coverage", "80")])
def test_a_value_no_preset_touches_is_no_reason_to_ask(app, asked, key, text):
    dialog = app.open_settings()
    dialog.set(key, text)
    pick(dialog, ABRICATE)
    assert asked == [] and dialog.preset.get() == ABRICATE
    assert dialog.vars[key].get() == text and not dialog.auto[key].get()


def test_nothing_is_asked_from_one_preset_to_the_next(app, asked):
    dialog = app.open_settings()
    for name in (AUTOMATIC, ABRICATE, ABRICATE, STARAMR, AUTOMATIC):    # the shown one too
        pick(dialog, name)
        assert asked == [] and dialog.preset.get() == name
    assert dialog.ok() and app.settings == core.Settings()


# --------------------------------------------------------------- the run page
def genomes(app, folder: Path, *names: str) -> list[core.Genome]:
    files = [folder / name for name in names]
    for path in files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(">c\nACGT\n")
    app.add_paths(files)
    return app.genomes()


def finish(app, monkeypatch, genome, *, reserve: str) -> None:
    """The news that *genome* is done, as a run sends it."""
    monkeypatch.setattr(excel, "headline", lambda result, missing=None: {"species": "S. aureus"})
    monkeypatch.setattr(core, "reserve_text", lambda result: reserve)
    app._handle(("genome", core.GenomeEvent(genome, "done")))


def test_the_reserve_alert_stays_when_the_table_is_drawn_again(app, tmp_path, monkeypatch):
    first, second = genomes(app, tmp_path, "A.fasta", "B.fasta")
    finish(app, monkeypatch, first, reserve="linezolid (cfr)")
    finish(app, monkeypatch, second, reserve="")
    assert "alert" in app.table_snapshot()[0]["tags"]
    genomes(app, tmp_path, "C.fasta")                   # adding a genome draws it again
    assert ["alert" in row["tags"] for row in app.table_snapshot()] == [True, False, False]
    app.clear()
    genomes(app, tmp_path, "A.fasta")
    assert "alert" not in app.table_snapshot()[0]["tags"]


def _pixel(widget, x: int, y: int) -> str:
    """The colour on the screen at (x, y) of *widget* (X11)."""
    x11 = ctypes.CDLL("libX11.so.6")
    x11.XOpenDisplay.restype = x11.XGetImage.restype = ctypes.c_void_p
    x11.XGetImage.argtypes = [ctypes.c_void_p, ctypes.c_ulong, ctypes.c_int, ctypes.c_int,
                              ctypes.c_uint, ctypes.c_uint, ctypes.c_ulong, ctypes.c_int]
    x11.XGetPixel.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
    x11.XGetPixel.restype = ctypes.c_ulong
    x11.XCloseDisplay.argtypes = [ctypes.c_void_p]
    display = x11.XOpenDisplay(None)
    image = x11.XGetImage(display, widget.winfo_id(), x, y, 1, 1, 0xFFFFFFFF, 2)
    colour = x11.XGetPixel(image, 0, 0) & 0xFFFFFF
    x11.XCloseDisplay(display)
    return f"#{colour:06x}"


def test_a_renamed_genome_still_shows_its_reserve_alert(app, tmp_path, monkeypatch):
    """Both tints are due; the name is explained under the table as well, the alert is not."""
    from hydra_win import gui

    if app.root.tk.call("tk", "windowingsystem") != "x11":
        pytest.skip("reads the screen through X11")
    alerted, renamed = genomes(app, tmp_path, "S1/contigs.fasta", "S2/contigs.fasta")
    assert alerted.renamed and renamed.renamed
    finish(app, monkeypatch, alerted, reserve="linezolid (cfr)")
    app.root.update()
    time.sleep(0.2)
    app.root.update()
    colours = []
    for iid in app.tree.get_children():
        x, y, _width, _height = app.tree.bbox(iid)
        colours.append(_pixel(app.tree, x + 3, y + 3))
    assert colours == [gui.C["alert_bg"], gui.C["warn_bg"]]


def test_a_failed_run_leaves_its_folder_and_log_within_reach(app, tmp_path, monkeypatch):
    """It says "see the log", and hydra-win.log is in the results folder."""
    genomes(app, tmp_path, "A.fasta")
    app.out_var.set(str(tmp_path / "out"))

    def analyse(inputs, outdir, **_kwargs):
        raise core.HydraError("no BLAST+")

    monkeypatch.setattr(core, "analyse", analyse)
    app.run_button.invoke()
    assert str(app.open_button["state"]) == "disabled"
    deadline = time.monotonic() + 10
    while app.busy and time.monotonic() < deadline:
        app.root.update()
        time.sleep(0.01)
    assert "failed" in app.status.cget("text")
    opened = []
    monkeypatch.setattr(app, "_open", opened.append)
    app.open_button.invoke()
    assert opened == [tmp_path / "out"]
