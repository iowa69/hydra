"""Importing and reusing databases, the status rows, and half-finished typing data.

No network and no BLAST: stores are laid out by hand as the importers leave them.
"""

from __future__ import annotations

import errno
import shutil
from pathlib import Path

import pytest

from hydra_amr.db.manager import DatabaseStore
from hydra_amr.typing.organisms import ecoli, saureus
from hydra_amr.typing.organisms import registry as organisms
from hydra_amr.utils import HydraError
from hydra_win import databases, netfetch

RETRIEVED = "2025-03-01 10:00:00"


def write(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def fasta(path: Path, records: int = 2, kind: str = "n") -> None:
    write(path, ">x\nACGT\n" * records)
    for index in ("hr", "in", "sq"):
        write(path.with_name(f"{path.name}.{kind}{index}"))


def add(store: DatabaseStore, name: str, date: str = RETRIEVED, **fields) -> None:
    store.record(name, **fields)
    store.manifest()["databases"][name]["installed"] = date
    store._save_manifest()


def add_card(store: DatabaseStore, date: str = RETRIEVED, name: str = "card") -> Path:
    folder = store.root / "nucl" / name
    fasta(folder / "sequences.fna")
    write(folder / "meta.tsv")
    add(store, name, date, kind="nucl", path=f"nucl/{name}", version="4.0.1", sequences=2)
    return folder


def add_protein(store: DatabaseStore) -> None:
    folder = store.root / "prot" / "amrfinderplus"
    fasta(folder / "AMRProt.fa", kind="p")
    for file in ("meta.tsv", "fam.tsv", "AMRProt-mutation.tsv"):
        write(folder / file)
    fasta(store.root / "mutation" / "dna" / "Escherichia.fna")
    write(store.root / "mutation" / "dna" / "Escherichia.tsv")
    add(store, "protein", kind="prot", path="prot/amrfinderplus", version="2026-05-15.1",
        sequences=2, organisms=["Escherichia"])


def add_typing(store: DatabaseStore, key: str, sets=None, text: str = "x") -> Path:
    """The named sets of a module (all by default), without a manifest entry."""
    root = databases.organism_root(store) / key
    for name, patterns in organisms.DB_LAYOUT[key].items():
        if sets is not None and name not in sets:
            continue
        for pattern in databases.DOWNLOAD_FILES.get(name, patterns):
            path = pattern.rstrip("*")
            write(root / (f"{path}data.fna" if path.endswith("/") else path), text)
    return root


def shipped(root: Path) -> DatabaseStore:
    """A store as the zip lays it out: every bundled typing set, none in the manifest."""
    store = DatabaseStore(root)
    for route in databases.ORGANISM_ROUTES:
        add_typing(store, route.key, route.bundled, "bundled")
    return store


def downloaded(root: Path) -> DatabaseStore:
    """The same after a first launch on a PC where every download worked."""
    store = shipped(root)
    add_card(store)
    for key in databases.ORGANISM_DOWNLOADS:
        add_typing(store, key, databases.ORGANISM_BY_KEY[key].download, "downloaded")
        add(store, f"typing-{key}", kind="organism", path=f"organisms/{key}")
    return store


def import_card_and_typing(store: DatabaseStore, folder: Path) -> tuple[list[str], str]:
    """import_folder(), without the gene databases that are not the subject here."""
    return databases.import_folder(store, folder, ("card",))


# ------------------------------------------------------------- incomplete copies
@pytest.mark.parametrize("file", ["sequences.fna", "meta.tsv", "sequences.fna.nsq"])
def test_an_incomplete_copy_is_refused_and_a_good_one_still_imports(tmp_path, file):
    usb = DatabaseStore(tmp_path / "usb")
    folder = add_card(usb)
    shutil.copytree(usb.root, tmp_path / "good")
    (folder / file).unlink()
    here = DatabaseStore(tmp_path / "db")

    imported, message = databases.import_folder(here, usb.root)
    assert imported == []
    assert f"card (the copy is incomplete, without nucl/card/{file})" in message
    assert "holds none" not in message and "copy the whole 'db' folder again" in message
    assert not here.is_installed("card") and "card" in databases.missing(here)
    assert list(here.root.glob(".import*")) == [] and not (here.root / "nucl").exists()

    imported, message = databases.import_folder(here, tmp_path / "good")
    assert imported == ["card"] and here.is_installed("card")


def test_a_fasta_cut_short_is_refused(tmp_path):
    usb = DatabaseStore(tmp_path / "usb")
    write(add_card(usb) / "sequences.fna", ">x\nAC")
    imported, message = databases.import_folder(DatabaseStore(tmp_path / "db"), usb.root)
    assert imported == [] and "part of nucl/card/sequences.fna" in message


def test_the_newer_blast_index_is_checked_whole(tmp_path):
    store = DatabaseStore(tmp_path / "db")
    folder = add_card(store)
    entry = store.installed()["card"]
    assert databases._lacking(store.root, "card", entry) == ""
    for index in ("ndb", "not", "ntf"):
        write(folder / f"sequences.fna.{index}")
    assert databases._lacking(store.root, "card", entry) == "nucl/card/sequences.fna.nto"


def test_every_other_kind_of_database_is_checked(tmp_path):
    store = DatabaseStore(tmp_path / "db")
    fasta(store.root / "mlst" / "blast" / "mlst.fna")
    write(store.root / "mlst" / "pubmlst" / "ecoli" / "adk.tfa")
    mlst = {"path": "mlst", "sequences": 2, "schemes": 1}
    assert databases._lacking(store.root, "pubmlst", mlst) == ""
    assert databases._lacking(store.root, "pubmlst", {**mlst, "schemes": 2}) == \
        "part of mlst/pubmlst"
    fasta(store.root / "typing" / "lineage" / "blast" / "alleles.fna")
    lineage = {"path": "typing/lineage", "sequences": 2, "modules": ["ybt"]}
    assert databases._lacking(store.root, "lineage", lineage) == "typing/lineage/ybt/alleles.fna"
    write(store.root / "sketch" / "species" / "a.msh")
    sketch = {"path": "sketch/species", "sketches": ["a.msh", "b.msh"]}
    assert databases._lacking(store.root, "species", sketch) == "sketch/species/b.msh"


# -------------------------------------------- AMRFinderPlus and its DNA references
def test_the_dna_point_mutation_references_come_with_the_protein_database(tmp_path):
    usb, here = DatabaseStore(tmp_path / "usb"), DatabaseStore(tmp_path / "db")
    add_protein(usb)
    imported, _message = databases.import_folder(here, usb.root)
    assert imported == ["protein"]
    assert here.mutation_organisms() == ["Escherichia"]
    assert (here.root / "mutation" / "dna" / "Escherichia.tsv").exists()

    # A PC where an earlier version left them out gets them by importing again.
    shutil.rmtree(here.root / "mutation")
    assert databases.import_folder(here, usb.root)[0] == ["protein"]
    assert here.mutation_organisms() == ["Escherichia"]


@pytest.mark.parametrize("gone,named", [("mutation", "mutation/dna"),
                                        ("mutation/dna/Escherichia.tsv",
                                         "mutation/dna/Escherichia.tsv")])
def test_a_protein_database_without_its_dna_references_is_refused(tmp_path, gone, named):
    usb, here = DatabaseStore(tmp_path / "usb"), DatabaseStore(tmp_path / "db")
    add_protein(usb)
    path = usb.root / gone
    shutil.rmtree(path) if path.is_dir() else path.unlink()
    imported, message = databases.import_folder(here, usb.root)
    assert imported == [] and f"without {named})" in message
    assert not here.is_installed("protein")


# ------------------------------------------------------------ what is still missing
def test_a_complete_import_says_nothing_is_missing(tmp_path):
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    assert not [name for name in here.installed() if name.startswith("typing-")]
    imported, message = import_card_and_typing(here, usb.root)
    assert sorted(imported) == ["card", "typing-ecoli", "typing-hinfluenzae", "typing-saureus"]
    assert "missing" not in message
    assert databases.organism_missing(here) == []
    assert import_card_and_typing(here, usb.root) == \
        ([], "every database is already installed")


def test_only_what_is_really_missing_is_named(tmp_path):
    here, usb = shipped(tmp_path / "db"), DatabaseStore(tmp_path / "usb")
    add_card(usb)
    _imported, message = import_card_and_typing(here, usb.root)
    assert message.endswith("still missing: typing-saureus, typing-hinfluenzae, typing-ecoli")
    imported, message = import_card_and_typing(here, usb.root)
    assert imported == [] and "holds none of the missing databases (typing-saureus, " \
        "typing-hinfluenzae, typing-ecoli)" in message


def test_typing_data_the_other_pc_has_from_its_zip_can_be_imported(tmp_path):
    usb, here = shipped(tmp_path / "usb"), DatabaseStore(tmp_path / "db")
    add_card(usb)
    imported, message = import_card_and_typing(here, usb.root)
    assert "typing-spyogenes" in imported and "typing-spyogenes" not in \
        databases.organism_missing(here)
    # As in the zip, the manifest only lists what was downloaded.
    assert "typing-spyogenes" not in here.installed()


# ---------------------------------------------------- whose files win, old or new
def test_reused_typing_data_leaves_the_files_of_this_version_alone(tmp_path):
    for copy in ("adopt", "import"):
        old, here = downloaded(tmp_path / copy / "old"), shipped(tmp_path / copy / "db")
        for route in databases.ORGANISM_ROUTES:
            add_typing(old, route.key, route.bundled, "an older release")
        write(old.root / "organisms" / "saureus" / "markers" / "dropped.fna")
        add_card(here)
        if copy == "adopt":
            names = [f"typing-{key}" for key in databases.ORGANISM_DOWNLOADS]
            assert databases.adopt(here, names, [old.root]) == names
        else:
            assert len(import_card_and_typing(here, old.root)[0]) == 3
        root = databases.organism_root(here)
        assert (root / "saureus" / "spa" / "spatypes.txt").read_text() == "downloaded"
        assert databases.organism_missing(here) == []
        for route in databases.ORGANISM_ROUTES:
            for name in route.bundled:
                files = organisms.get(route.key).files_for(name, root)
                assert files and {p.read_text() for p in files} == {"bundled"}, (copy, name)


def test_an_imported_gene_database_wins_over_what_is_left_of_one_here(tmp_path):
    usb, here = DatabaseStore(tmp_path / "usb"), DatabaseStore(tmp_path / "db")
    add_card(usb)
    write(here.root / "nucl" / "card" / "sequences.fna", ">left over\nAC\n")
    assert databases.import_folder(here, usb.root)[0] == ["card"]
    assert (here.root / "nucl" / "card" / "sequences.fna").read_text() == ">x\nACGT\n" * 2
    # One that is installed is never replaced.
    write(usb.root / "nucl" / "card" / "sequences.fna", "newer")
    assert databases.adopt(here, ["card"], [usb.root]) == []
    assert (here.root / "nucl" / "card" / "sequences.fna").read_text() != "newer"


# ------------------------------------------------------------ dates and bad paths
def test_a_copied_database_keeps_the_date_it_was_retrieved(tmp_path):
    usb = DatabaseStore(tmp_path / "usb")
    add_card(usb)
    imported, reused = DatabaseStore(tmp_path / "a"), DatabaseStore(tmp_path / "b")
    databases.import_folder(imported, usb.root)
    databases.adopt(reused, ["card"], [usb.root])
    for store in (imported, reused):
        entry = DatabaseStore(store.root).installed()["card"]
        assert entry["installed"] == RETRIEVED
        assert databases.version_text("card", entry) == "4.0.1, retrieved 2025-03-01"
    assert imported.installed()["card"]["imported_from"] == str(usb.root)


@pytest.mark.parametrize("path", ["../_internal", "nucl/../../_internal", ".", "{absolute}"])
def test_a_manifest_cannot_send_files_outside_the_database_folder(tmp_path, path):
    usb, here = DatabaseStore(tmp_path / "usb" / "db"), DatabaseStore(tmp_path / "app" / "db")
    add_card(usb)
    planted = tmp_path / "usb" / "_internal"
    shutil.copytree(usb.root / "nucl" / "card", planted)
    usb.record("card", path=path.format(absolute=planted))
    mine = write(tmp_path / "app" / "_internal" / "sequences.fna", "the program")
    imported, message = databases.import_folder(here, usb.root)
    assert imported == [] and "outside the database folder" in message
    assert mine.read_text() == "the program" and not here.is_installed("card")


# ------------------------------------------------------------------ failed copies
def test_a_copy_that_fails_is_reported_as_such(tmp_path, monkeypatch):
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    copy = shutil.copy2

    def full_disk(source, target):
        if "card" in str(source):
            raise OSError(errno.ENOSPC, "No space left on device")
        return copy(source, target)

    monkeypatch.setattr(databases.shutil, "copy2", full_disk)
    imported, message = import_card_and_typing(here, usb.root)
    assert "typing-saureus" in imported and "card" not in imported
    assert "could not be imported: card ([Errno 28] No space left on device)" in message
    assert "still missing" not in message and not here.is_installed("card")

    imported, message = import_card_and_typing(here, usb.root)
    assert imported == [] and "holds none" not in message and "No space left" in message
    assert list(here.root.glob(".import*")) == []


def test_an_unreadable_manifest_is_named(tmp_path):
    write(tmp_path / "usb" / "manifest.json", '{"databases": {"card"')
    imported, message = databases.import_folder(DatabaseStore(tmp_path / "db"), tmp_path / "usb")
    assert imported == [] and "manifest.json (it cannot be read)" in message


# --------------------------------------------- failed and half-finished downloads
def test_a_failed_typing_download_says_why(tmp_path):
    store = shipped(tmp_path / "db")
    databases.record_outcome(store, "typing-saureus", "spa.ridom.de timed out")
    databases.record_outcome(store, "card", "HTTP 503")
    rows = {row["name"]: row for row in
            databases.status(store) + databases.organism_status(store)}
    assert all("error" in row for row in rows.values())
    assert rows["card"]["error"] == rows["card"]["reason"] == "HTTP 503"
    assert rows["ncbi"]["error"] == ""
    row = rows["typing-saureus"]
    assert row["installed"] and not row["complete"] and row["missing"] == ["spa"]
    assert row["error"] == row["reason"] == "spa.ridom.de timed out" and row["failed_at"]
    assert rows["typing-ecoli"]["error"] == ""
    assert rows["typing-ecoli"]["reason"] == "not installed yet"

    # Once the data is there, however it came, the old failure is not shown.
    add_typing(store, "saureus", ["spa"])
    add_card(store)
    rows = {row["name"]: row for row in
            databases.status(store) + databases.organism_status(store)}
    assert rows["typing-saureus"]["complete"] and rows["typing-saureus"]["error"] == ""
    assert rows["typing-saureus"]["reason"] == "" and rows["card"]["error"] == ""


def test_the_files_of_every_download_set_are_known():
    for route in databases.ORGANISM_ROUTES:
        for name in route.download:
            folder, = organisms.DB_LAYOUT[route.key][name]
            assert len(databases.DOWNLOAD_FILES[name]) > 1
            assert all(path.startswith(folder) for path in databases.DOWNLOAD_FILES[name])


@pytest.mark.parametrize("key,name", [("saureus", "spa"), ("hinfluenzae", "cap"),
                                      ("ecoli", "shigeifinder")])
def test_a_set_with_only_some_of_its_files_is_still_missing(tmp_path, key, name):
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / key
    *first, last = databases.DOWNLOAD_FILES[name]
    for path in first:
        write(root / path)
    write(root / last, "")                              # cut off before its first byte
    assert key in databases.organism_missing(store)
    row = next(r for r in databases.organism_status(store) if r["name"] == f"typing-{key}")
    assert row["missing"] == [name] and not row["complete"]
    write(root / last)
    assert key not in databases.organism_missing(store)


@pytest.mark.parametrize("module,download", [(saureus, "_get"), (ecoli, "_download")])
def test_an_interrupted_download_is_finished_by_the_next_one(tmp_path, monkeypatch,
                                                             module, download):
    store = shipped(tmp_path / "db")
    key, served = module.KEY, []
    last = {"saureus": "spatypes.txt", "ecoli": "genes.json"}[key]

    def fetch(url, dest):
        if fetch.broken and dest.name == last:
            raise HydraError(f"could not download {url}: timed out")
        served.append(dest.name)
        write(dest, "x" * 200_000)

    monkeypatch.setattr(netfetch, "install", lambda: None)
    monkeypatch.setattr(module, download, fetch)
    monkeypatch.setattr(module, "_makeblastdb", lambda *args: None)
    monkeypatch.setattr(module, "_efetch_slice", lambda marker: "ACGT", raising=False)
    monkeypatch.setattr("time.sleep", lambda seconds: None)
    fetch.broken = True
    assert key in databases.install_organisms(store, [key])
    assert key in databases.organism_missing(store)
    fetch.broken = False
    assert databases.install_organisms(store, [key]) == {}
    assert last in served and key not in databases.organism_missing(store)


def test_a_completion_stamp_does_not_stop_an_incomplete_module(tmp_path, monkeypatch):
    # Copied from another PC together with half of the cap set.
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / "hinfluenzae"
    stamp = write(root / "version.json", "{}")
    seen = []
    monkeypatch.setattr(netfetch, "install", lambda: None)
    monkeypatch.setattr(store, "install_organism",
                        lambda name, force: seen.append((name, stamp.exists())))
    databases.install_organisms(store, ["hinfluenzae"])
    add_typing(store, "hinfluenzae", ["cap"])
    write(stamp, "{}")
    databases.install_organisms(store, ["hinfluenzae"])
    assert seen == [("typing-hinfluenzae", False), ("typing-hinfluenzae", True)]


def test_half_a_set_on_the_usb_stick_is_not_imported(tmp_path):
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    (usb.root / "organisms" / "saureus" / "spa" / "spatypes.txt").unlink()
    imported, message = import_card_and_typing(here, usb.root)
    assert "typing-saureus" not in imported and "typing-ecoli" in imported
    assert "typing-saureus (the copy is incomplete, without spa)" in message
    assert not (here.root / "organisms" / "saureus" / "spa").exists()


def test_what_an_interrupted_download_left_is_replaced_by_a_whole_set(tmp_path):
    old, here = downloaded(tmp_path / "old"), shipped(tmp_path / "db")
    spa = databases.organism_root(here) / "saureus" / "spa"
    write(spa / "sparepeats.fasta", "left over")
    assert databases.adopt(here, ["typing-saureus"], [old.root]) == ["typing-saureus"]
    assert {path.read_text() for path in spa.iterdir()} == {"downloaded"}
