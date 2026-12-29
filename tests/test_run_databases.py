"""What ensure_databases() reuses and puts in place before a run (no network, no BLAST)."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from hydra_amr.db.manager import DatabaseStore
from hydra_win import core, databases
from test_database_import import add_typing, downloaded, shipped, write

TYPING = [f"typing-{key}" for key in databases.ORGANISM_DOWNLOADS]


@pytest.fixture
def pc(tmp_path, monkeypatch):
    """This version's store, and an earlier version's in another folder. Downloads are
    recorded in `asked` and fail."""
    state = SimpleNamespace(store=shipped(tmp_path / "db"), old=tmp_path / "old", asked=[])

    def refuse(_store, names, progress=None):
        state.asked += names
        return dict.fromkeys(names, "the connection timed out")

    monkeypatch.setattr(core.netfetch, "install", lambda: None)
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(db_root=state.store.root))
    monkeypatch.setattr(core.runtime, "legacy_db_roots", lambda: [state.old])
    # Only CARD of the gene databases is looked for: the others are not the subject here.
    monkeypatch.setattr(databases, "missing",
                        lambda store: [] if store.is_installed("card") else ["card"])
    monkeypatch.setattr(databases, "install", refuse)
    monkeypatch.setattr(databases, "install_organisms", refuse)
    return state


# ------------------------------------------------ typing data of an earlier version
@pytest.mark.parametrize("offline", [True, False])
def test_the_typing_data_an_earlier_version_downloaded_is_reused(pc, offline):
    old = downloaded(pc.old)
    for route in databases.ORGANISM_ROUTES:
        add_typing(old, route.key, route.bundled, "an older release")
    assert core.ensure_databases(offline=offline) == {} and pc.asked == []
    store = DatabaseStore(pc.store.root)
    assert store.is_installed("card") and set(TYPING) <= set(store.installed())
    root = databases.organism_root(store) / "saureus"
    assert "downloaded" in (root / "spa" / "spatypes.txt").read_text()
    # What this version brought itself is not replaced by the older files.
    assert "bundled" in (root / "markers" / "markers.fna").read_text()


def test_typing_data_is_reused_when_no_gene_database_is_missing(pc):
    old = downloaded(pc.old)
    databases.adopt(pc.store, ["card"], [old.root])
    assert core.ensure_databases(offline=True) == {}


def test_only_the_typing_data_no_earlier_version_has_is_downloaded(pc):
    old = downloaded(pc.old)
    (databases.organism_root(old) / "saureus" / "spa" / "spatypes.txt").unlink()
    assert core.ensure_databases() == {"typing-saureus": "the connection timed out"}
    assert pc.asked == ["saureus"]


# ---------------------------------------------------------- the clinical sketch
@pytest.fixture
def no_species(tmp_path, monkeypatch):
    """A store with everything but the species database, and how to add that."""
    packaged = write(tmp_path / "app" / "clinical_species.msh", "of this version")
    monkeypatch.setattr(databases, "CLINICAL_SKETCH", packaged)
    monkeypatch.setattr(databases, "CLINICAL_SOURCES", tmp_path / "app" / "none.tsv")
    state = SimpleNamespace(store=DatabaseStore(tmp_path / "db"), old=tmp_path / "old")

    def add_species(store):
        write(store.root / "sketch" / "species" / "kleborate.msh")
        store.record("species", kind="sketch", path="sketch/species", sketches=["kleborate.msh"])

    state.add_species = add_species
    state.sketch = state.store.root / "sketch" / "species" / packaged.name
    monkeypatch.setattr(core.netfetch, "install", lambda: None)
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(db_root=state.store.root))
    monkeypatch.setattr(core.runtime, "legacy_db_roots", lambda: [state.old])
    monkeypatch.setattr(databases, "missing",
                        lambda store: [] if store.is_installed("species") else ["species"])
    monkeypatch.setattr(databases, "organism_missing", lambda store: [])
    return state


def test_the_run_that_downloads_the_species_database_has_the_clinical_sketch(
        no_species, monkeypatch):
    def install(store, names, progress=None):
        no_species.add_species(store)
        return {}

    monkeypatch.setattr(databases, "install", install)
    assert core.ensure_databases() == {}
    assert no_species.sketch.read_text() == "of this version"


def test_a_species_database_taken_over_gets_the_clinical_sketch_of_this_version(no_species):
    no_species.add_species(DatabaseStore(no_species.old))
    write(no_species.old / "sketch" / "species" / no_species.sketch.name, "an older release")
    assert core.ensure_databases(offline=True) == {}
    assert no_species.sketch.read_text() == "of this version"


def test_a_clinical_sketch_that_cannot_be_written_does_not_stop_the_run(
        no_species, monkeypatch, caplog):
    def refuse(_store):
        raise OSError("access denied")

    no_species.add_species(DatabaseStore(no_species.old))
    monkeypatch.setattr(databases, "install_clinical_sketch", refuse)
    assert core.ensure_databases() == {}
    assert "could not install the clinical species sketch: access denied" in caplog.text
