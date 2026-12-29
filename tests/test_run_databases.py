"""What ensure_databases() reuses and puts in place before a run (no network, no BLAST)."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from hydra_amr.db.manager import DatabaseStore
from hydra_win import core, databases
from test_database_import import add_typing, downloaded, shipped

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
