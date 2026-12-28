"""The Settings dialog, driven by real Tk events. Skipped without a display."""

from __future__ import annotations

import logging
import os

import pytest

from hydra_win import core

# An X input method (ibus) can hang Tk on Linux; it is read when Tk starts.
os.environ["XMODIFIERS"] = "@im=none"

tk = pytest.importorskip("tkinter")


@pytest.fixture
def app():
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    from hydra_win import gui

    log = logging.getLogger("hydra")
    handlers, propagate, level = list(log.handlers), log.propagate, log.level
    window = gui.App(root, check_db=False)
    window.quiet = True
    yield window
    root.destroy()
    log.handlers[:], log.propagate, log.level = handlers, propagate, level


def untick(dialog, key: str, text: str) -> None:
    """Untick Automatic and leave *text* in the box, as a user would."""
    dialog.auto[key].set(False)
    dialog._update()
    dialog.vars[key].set(text)


def press_enter_on(dialog, text: str) -> None:
    button = next(w for w in dialog.error.master.winfo_children()
                  if w.winfo_class() == "TButton" and w.cget("text") == text)
    dialog.win.update()
    button.focus_force()
    dialog.win.update()
    button.event_generate("<Return>")


def preset_box(dialog):
    return next(w for w in dialog.page.winfo_children() if w.winfo_class() == "TCombobox")


@pytest.mark.parametrize("event", ["<Button-4>", "<Button-5>", "<MouseWheel>"])
def test_the_wheel_over_the_preset_box_scrolls_the_page_only(app, event):
    dialog = app.open_settings()
    dialog.use_preset("abricate (80% / 80%)")          # one above it, one below it
    dialog.win.geometry("700x300")                     # too short for the page
    dialog.win.update()
    dialog.canvas.yview_moveto(0.5)
    before = dialog.canvas.yview()
    preset_box(dialog).event_generate(event, **({"delta": -120} if "Wheel" in event else {}))
    assert dialog.preset.get() == "abricate (80% / 80%)"
    assert (dialog.canvas.yview() < before) if event == "<Button-4>" \
        else (dialog.canvas.yview() > before)
    dialog.cancel()


def test_enter_on_cancel_cancels(app):
    dialog = app.open_settings()
    dialog.set("identity", "55")
    press_enter_on(dialog, "Cancel")
    assert app.settings_dialog is None and app.settings == core.Settings()


def test_enter_on_reset_resets_and_stays_open(app):
    dialog = app.open_settings()
    dialog.set("identity", "55")
    press_enter_on(dialog, "Reset to Automatic")
    assert app.settings_dialog is dialog and dialog.auto["identity"].get()
    assert app.settings == core.Settings()
    dialog.cancel()


def test_enter_elsewhere_still_means_ok(app):
    dialog = app.open_settings()
    dialog.set("identity", "55")
    dialog.win.update()
    dialog.spins["identity"].focus_force()
    dialog.win.update()
    dialog.spins["identity"].event_generate("<Return>")
    assert app.settings_dialog is None and app.settings == core.Settings(min_identity=55)


def test_values_come_back_as_they_were_entered(app):
    dialog = app.open_settings()
    dialog.set("min_contig", str(core.MAX_CONTIG_LENGTH))
    dialog.set("identity", "97.12345")
    dialog.set("coverage", "80")
    assert dialog.ok()
    dialog = app.open_settings()
    assert dialog.vars["min_contig"].get() == "1000000"
    assert dialog.vars["identity"].get() == "97.12345"
    assert dialog.vars["card.identity"].get() == "97.12345"      # Automatic follows it
    assert dialog.vars["coverage"].get() == "80"
    assert dialog.ok()
    assert app.settings == core.Settings(min_identity=97.12345, min_coverage=80,
                                         min_contig=core.MAX_CONTIG_LENGTH)


def test_an_unticked_setting_needs_a_value(app):
    dialog = app.open_settings()
    for key, name in (("identity", "Minimum identity"), ("threads", "Threads"),
                      ("partial_coverage", "Partial gene"), ("gene_identity", "Counted gene"),
                      ("min_contig", "Shortest contig"), ("card.identity", "CARD identity")):
        for text in ("", " ", "automatic"):
            untick(dialog, key, text)
            error = dialog.error.cget("text")
            assert error.startswith(name) and "tick Automatic" in error, (key, text)
            assert str(dialog.spins[key].cget("style")) == "Invalid.TSpinbox"
            assert dialog.ok() is False and app.settings_dialog is dialog
        dialog.set(key, None)
        assert dialog.error.cget("text") == ""
    assert dialog.ok() and app.settings == core.Settings()


def test_zero_is_a_value(app):
    dialog = app.open_settings()
    untick(dialog, "min_contig", "0")
    assert dialog.ok() and app.settings == core.Settings(min_contig=0)


@pytest.mark.parametrize("event", ["<<Increment>>", "<<Decrement>>"])
def test_the_arrows_do_not_turn_varies_into_zero(app, event):
    dialog = app.open_settings()
    spin = dialog.spins["gene_identity"]
    untick(dialog, "gene_identity", "varies")
    spin.event_generate(event)
    assert spin.get() == "varies" and dialog.ok() is False
    dialog.set("gene_identity", "")
    spin.event_generate(event)
    assert spin.get() == ""
    dialog.set("gene_identity", "95")                  # a number steps as usual
    spin.event_generate(event)
    assert spin.get() == ("96" if event == "<<Increment>>" else "94")
    dialog.cancel()
