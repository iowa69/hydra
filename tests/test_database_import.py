"""Importing and reusing databases, the status rows, and half-finished typing data.

No network and no BLAST: stores are laid out by hand as the importers leave them.
"""

from __future__ import annotations

import errno
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from hydra_amr.db import fetch, manager
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.typing.organisms import _hinf_nmen_common, ecoli, hinfluenzae, saureus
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


def like_the_real_one(path: Path, text: str) -> str:
    """*text* in a form that passes for the content of a downloaded file."""
    return {".json": f'{{"C1": {{"{text}": 1}}}}', ".txt": f"t001,26-30\n{text},26\n"}.get(
        path.suffix, f">{text}\nACGT\n")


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


#: Files a module looks for by name before it downloads them; any other will do.
NAMED = {"fimtyper/": ["fimH.fsa"], "stxtyper/": ["stx.prot"],
         "virulencefinder/": ["virulence_ecoli.fsa", "notes.txt"], "markers/": ["markers.fna"]}


def add_typing(store: DatabaseStore, key: str, sets=None, text: str = "x") -> Path:
    """The named sets of a module (all by default), without a manifest entry."""
    root = databases.organism_root(store) / key
    for name, patterns in organisms.DB_LAYOUT[key].items():
        if sets is not None and name not in sets:
            continue
        for pattern in databases.DOWNLOAD_FILES.get(name, patterns):
            files = NAMED.get(pattern, ["data.fna"]) if pattern.endswith("/") else [""]
            for path in (root / (pattern.rstrip("*") + file) for file in files):
                write(path, like_the_real_one(path, text))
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
        assert "downloaded" in (root / "saureus" / "spa" / "spatypes.txt").read_text()
        assert databases.organism_missing(here) == []
        for route in databases.ORGANISM_ROUTES:
            for name in route.bundled:
                files = organisms.get(route.key).files_for(name, root)
                assert files and all("bundled" in p.read_text() for p in files), (copy, name)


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
        write(root / path, like_the_real_one(Path(path), "x"))
    write(root / last, "")                              # cut off before its first byte
    assert key in databases.organism_missing(store)
    row = next(r for r in databases.organism_status(store) if r["name"] == f"typing-{key}")
    assert row["missing"] == [name] and not row["complete"]
    write(root / last, like_the_real_one(Path(last), "x"))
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
        write(dest, like_the_real_one(dest, "x"))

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
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / "nmeningitidis"
    stamp = write(root / "version.json", "{}")
    shutil.rmtree(root / "capsule")
    seen = []

    def fetch(db_dir):
        seen.append((db_dir / "nmeningitidis" / stamp.name).exists())
        add_typing(DatabaseStore(db_dir.parent), "nmeningitidis", ["capsule"])

    monkeypatch.setattr(netfetch, "install", lambda: None)
    monkeypatch.setattr(organisms.get("nmeningitidis").module, "fetch", fetch)
    assert databases.install_organisms(store, ["nmeningitidis"]) == {} and seen == [False]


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
    assert all("downloaded" in path.read_text() for path in spa.iterdir())


# ----------------------------------------------- a web page instead of the data
PAGE = "<!DOCTYPE html>\n<html><body>\n>Access to this site is blocked</body></html>\n"


@pytest.fixture
def network(monkeypatch):
    """The three modules' download helpers, answering with what ``serve`` returns."""
    class Network:
        asked: list[str] = []
        page = False

        def get(self, url, dest):
            self.asked.append(url)
            text = like_the_real_one(dest, "x")
            if dest.suffix == ".fasta":                 # genes with a reading frame
                text = "".join(f">{dest.stem}_{n}\nATG{'GCT' * 30}TAA\n" for n in range(3))
            write(dest, PAGE if self.page else text)

    def makeblastdb(path, kind="nucl"):
        if not path.read_text().startswith(">"):
            raise HydraError("makeblastdb failed (exit code 1)")

    net = Network()
    net.asked = []
    monkeypatch.setattr(netfetch, "install", lambda: None)
    for module, name in ((saureus, "_get"), (ecoli, "_download"), (_hinf_nmen_common, "download")):
        monkeypatch.setattr(module, name, net.get)
    for module, name in ((saureus, "_makeblastdb"), (ecoli, "_makeblastdb"),
                         (_hinf_nmen_common, "makeblastdb")):
        monkeypatch.setattr(module, name, makeblastdb)
    monkeypatch.setattr(saureus, "MARKERS", (SimpleNamespace(name="bundled"),))
    return net


@pytest.mark.parametrize("key", databases.ORGANISM_DOWNLOADS)
def test_a_block_page_is_a_failed_download(tmp_path, caplog, network, key):
    store = shipped(tmp_path / "db")
    name, = databases.ORGANISM_BY_KEY[key].download
    network.page = True
    errors = databases.install_organisms(store, [key])
    assert "a web page arrived instead of the data" in errors[key]
    row = next(r for r in databases.organism_status(store) if r["name"] == f"typing-{key}")
    assert row["error"] == errors[key] and row["missing"] == [name]
    assert f"typing-{key}" not in store.installed()
    # Nothing is left that a run would type with, and the zip's part is untouched.
    entry, root = organisms.get(key), databases.organism_root(store)
    assert entry.files_for(name, root) == []

    network.page = False
    caplog.clear()
    assert databases.install_organisms(store, [key]) == {}
    assert "failed" not in caplog.text
    assert key not in databases.organism_missing(store)
    assert store.installed()[f"typing-{key}"]["kind"] == "organism"
    row = next(r for r in databases.organism_status(store) if r["name"] == f"typing-{key}")
    assert row["complete"] and row["error"] == ""


@pytest.mark.parametrize("key,name", [("saureus", "spa"), ("hinfluenzae", "cap"),
                                      ("ecoli", "shigeifinder")])
def test_a_block_page_an_earlier_version_kept_is_noticed(tmp_path, monkeypatch, network,
                                                         key, name):
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / key
    for path in databases.DOWNLOAD_FILES[name]:
        write(root / path, PAGE * 2000)                 # too large for fetch() to doubt it
    add(store, f"typing-{key}", kind="organism", path=f"organisms/{key}")
    assert key in databases.organism_missing(store)

    # Still no way out: the page goes all the same, and the reason is the real one.
    def unreachable(url, dest):
        raise netfetch.DownloadError(url, "timed out")

    with monkeypatch.context() as blocked:
        for module, helper in ((saureus, "_get"), (ecoli, "_download"),
                               (_hinf_nmen_common, "download")):
            blocked.setattr(module, helper, unreachable)
        assert databases.install_organisms(store, [key]) == {key: "timed out"}
    assert organisms.get(key).files_for(name, databases.organism_root(store)) == []
    assert databases.install_organisms(store, [key]) == {}
    assert key not in databases.organism_missing(store)


def test_a_block_page_is_not_imported(tmp_path):
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    write(usb.root / "organisms" / "saureus" / "spa" / "spatypes.txt", PAGE)
    imported, message = import_card_and_typing(here, usb.root)
    assert "typing-saureus" not in imported and "typing-saureus (the copy is incomplete" in message


@pytest.mark.parametrize("name,text,good", [
    ("spatypes.txt", "t1676,15-12-16\nNT,\n", True), ("spatypes.txt", "Access blocked", False),
    ("genes.json", '{"C1": {"cluster-genes": []}}', True), ("genes.json", '{"C1": {', False),
    ("genes.json", '{"error": "blocked"}', False), ("genes.json", PAGE, False),
    ("genes.fasta", "\n>C1\nACGT\n", True), ("genes.fasta", PAGE, False),
    ("genes.fasta", "", False),
])
def test_what_counts_as_data(tmp_path, name, text, good):
    assert databases._is_data(write(tmp_path / name, text)) is good


# --------------------------------------------- only what is missing is downloaded
def test_only_the_capsule_set_is_downloaded_for_h_influenzae(tmp_path, network):
    store = shipped(tmp_path / "db")
    assert databases.install_organisms(store, ["hinfluenzae"]) == {}
    assert len(network.asked) == len(hinfluenzae.HICAP_FILES)
    assert all("scwatts/hicap" in url for url in network.asked)
    root = databases.organism_root(store) / "hinfluenzae"
    for name in ("ftsI", "bla", "mlst"):
        assert [path.name for path in (root / name).iterdir()] == ["data.fna"]
        assert "bundled" in (root / name / "data.fna").read_text()
    assert store.installed()["typing-hinfluenzae"]["missing"] == []


def test_trouble_with_what_the_zip_holds_is_not_a_failed_download(tmp_path, monkeypatch,
                                                                  caplog, network):
    store = shipped(tmp_path / "db")

    def get(url, dest):
        if "pubmlst" in url:
            raise netfetch.DownloadError(url, "timed out")
        network.get(url, dest)

    monkeypatch.setattr(saureus, "_get", get)
    assert databases.install_organisms(store, ["saureus"]) == {}
    assert "asking again for what the zip holds failed" in caplog.text
    assert databases.organism_missing(store) == ["hinfluenzae", "ecoli"]
    assert "typing-saureus" in store.installed()


# ------------------------------------------------------------------ DATABASES.txt
def section(notice: str, name: str) -> str:
    """The entry of one typing set."""
    return notice.split(f"  - {name} [", 1)[1].split("\n  - ", 1)[0]


def test_the_notice_carries_the_build_date_and_what_was_added_here(tmp_path, network):
    store = shipped(tmp_path / "db")
    for name in databases.BUNDLED:
        add(store, name, "2026-12-20 03:00:00", path=f"x/{name}", version="1")
    databases.write_notice(store.root, kleborate_source="https://example.org/kleborate.tar.gz")
    path = store.root / "DATABASES.txt"
    notice = path.read_text(encoding="utf-8")
    assert "fetched:  2026-12-20" in section(notice, "cdc-pbp")
    assert "master, as checked on 2026-11-17" in section(notice, "cdc-pbp")
    assert "version:  retrieved 2026" not in notice
    assert "fetched:" not in section(notice, "spa")
    # The same file stays true once the downloads have arrived, so it never denies them.
    assert "not present in this copy" not in notice

    add(store, "lineage", "2026-12-20 03:00:00", source="https://example.org/kleborate.tar.gz")
    add(store, "ncbi", "2026-12-24 09:00:00")           # one the user had to download again
    assert databases.install_organisms(store, ["saureus"]) == {}
    usb = DatabaseStore(tmp_path / "usb")
    add_card(usb)
    databases.adopt(store, ["card"], [usb.root])
    notice = path.read_text(encoding="utf-8")
    assert f"fetched:  {time.strftime('%Y-%m-%d')}" in section(notice, "spa")
    assert "fetched:  2026-12-20" in section(notice, "markers")
    assert "version:  4.0.1; retrieved 2025-03-01" in notice
    assert "https://example.org/kleborate.tar.gz" in notice


def test_a_bundled_set_that_is_lost_is_named_in_the_notice(tmp_path):
    store = shipped(tmp_path / "db")
    shutil.rmtree(databases.organism_root(store) / "nmeningitidis" / "capsule")
    databases.write_notice(store.root)
    assert "not present in this copy: capsule" in \
        (store.root / "DATABASES.txt").read_text(encoding="utf-8")


def test_a_store_that_is_not_from_the_zip_gets_no_notice(tmp_path):
    usb, here = DatabaseStore(tmp_path / "usb"), DatabaseStore(tmp_path / "db")
    add_card(usb)
    assert databases.adopt(here, ["card"], [usb.root]) == ["card"]
    assert not (here.root / "DATABASES.txt").exists()


# ------------------------------------------------- two copies of the program at once
#: A copy of the program in which local functions stand in for the servers and for
#: makeblastdb. It works on the database folder argv[1] and notes in the folder
#: argv[2] what it downloads, what its window says and how it ended. argv[3] is what
#: it does. It dies when it is about to index the file argv[4], or at its argv[4]-th
#: rename.
COPY = """
import json, os, socket, sys, time
from pathlib import Path
from hydra_amr.db import fetch, manager
from hydra_amr.typing.organisms import _hinf_nmen_common, ecoli, saureus
from hydra_win import core, databases, netfetch
root, notes, task, death = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
renames = 0

def note(file, text):
    with open(notes / file, "a") as handle:
        handle.write(text + chr(10))

def stage(name, work, progress=None):
    note("downloads", name)
    while not (notes / "go").exists():
        time.sleep(0.05)
    (work / "sequences").write_text("".join(f">card~~~g{n}~~~A~~~x\\nACGT\\n" for n in range(5)))
    return work

def get(url, dest):
    note("downloads", url)
    dest.parent.mkdir(parents=True, exist_ok=True)
    genes = "".join(f">{dest.stem}_{n}\\nATG{'GCT' * 30}TAA\\n" for n in range(3))
    dest.write_text({".json": '{"C1": {}}', ".txt": "t001,26-30"}.get(dest.suffix, genes))

def index(fasta, kind="nucl", force=False):
    if fasta.name == death:
        os._exit(9)
    for suffix in ("nhr", "nin", "nsq"):
        Path(f"{fasta}.{suffix}").write_text(str(fasta.read_text().count(">")))

def dying(real):
    def rename(*args, **kwargs):
        global renames
        renames += 1
        if str(renames) == death:
            os._exit(9)
        return real(*args, **kwargs)
    return rename

def no_network(*args, **kwargs):
    raise OSError("a test must not leave this PC")

socket.getaddrinfo = netfetch._system_proxy = netfetch._via_windows = no_network
netfetch.install = lambda: None
fetch.stage, manager.makeblastdb = stage, index
saureus._get = ecoli._download = _hinf_nmen_common.download = get
saureus._makeblastdb = ecoli._makeblastdb = _hinf_nmen_common.makeblastdb = index
saureus.MARKERS = ()
os.replace, os.rename = dying(os.replace), dying(os.rename)
store = manager.DatabaseStore(root)
result = {
    "start": lambda: core.ensure_databases(lambda f, text: note(f"said-{os.getpid()}", text)),
    "replace": lambda: databases.install(store, ["card"], force=True),
    "adopt": lambda: databases.adopt(store, ["card"], [notes / "old"]),
    "cap": lambda: databases.install_organisms(store, ["hinfluenzae"]),
}[task]()
note(f"ended-{os.getpid()}", json.dumps(result))
"""


@pytest.fixture
def start(tmp_path):
    """start(task, death="") -> a copy of the program at work on tmp_path/db."""
    notes, running = tmp_path / "notes", []
    notes.mkdir()

    def run(task, death=""):
        env = dict(os.environ, PATH="", PYTHONPATH=str(Path(databases.__file__).parents[1]),
                   HYDRA_WIN_DB=str(tmp_path / "db"), HYDRA_WIN_HOME=str(tmp_path / "home"))
        running.append(subprocess.Popen(
            [sys.executable, "-c", COPY, str(tmp_path / "db"), str(notes), task, death], env=env))
        return running[-1]

    yield run
    for process in running:
        if process.poll() is None:
            process.kill()
        process.wait()


def noted(tmp_path: Path, file: str) -> list[str]:
    path = tmp_path / "notes" / file
    return path.read_text().splitlines() if path.exists() else []


def until(condition) -> None:
    end = time.monotonic() + 60
    while not condition():
        assert time.monotonic() < end, "it did not happen"
        time.sleep(0.05)


def first_launch(root: Path) -> DatabaseStore:
    """The folder of a zip that was just extracted: only the downloads are missing."""
    store = shipped(root)
    for name in databases.BUNDLED:
        write(root / "x" / name / "data")
        add(store, name, path=f"x/{name}")
    return store


def is_whole(root: Path) -> bool:
    """Whether the index of the installed CARD is that of its sequences."""
    fasta = root / "nucl" / "card" / "sequences.fna"
    count = fasta.read_text().count(">")
    return all(Path(f"{fasta}.{suffix}").read_text() == str(count)
               for suffix in ("nhr", "nin", "nsq"))


def test_a_second_copy_waits_and_finds_the_work_done(tmp_path, start):
    first_launch(tmp_path / "db")
    first = start("start")
    until(lambda: noted(tmp_path, "downloads") == ["card"])
    second = start("start")
    until(lambda: databases.WAITING in noted(tmp_path, f"said-{second.pid}"))
    write(tmp_path / "notes" / "go")
    assert first.wait(60) == second.wait(60) == 0
    for copy in (first, second):
        assert noted(tmp_path, f"ended-{copy.pid}") == ["{}"]      # no failure to report
    downloads = noted(tmp_path, "downloads")
    assert len(downloads) == len(set(downloads)) > 3               # each file once
    store = DatabaseStore(tmp_path / "db")
    assert databases.missing(store) == databases.organism_missing(store) == []
    assert store.installed()["card"]["sequences"] == 5 and is_whole(store.root)
    assert not (store.root / ".download").exists()


def test_the_copy_that_waits_takes_over_from_one_that_is_closed(tmp_path, start):
    first_launch(tmp_path / "db")
    first = start("start")
    until(lambda: noted(tmp_path, "downloads") == ["card"])
    second = start("start")
    until(lambda: databases.WAITING in noted(tmp_path, f"said-{second.pid}"))
    first.kill()
    write(tmp_path / "notes" / "go")
    assert second.wait(60) == 0 and noted(tmp_path, f"ended-{second.pid}") == ["{}"]
    store = DatabaseStore(tmp_path / "db")
    assert databases.missing(store) == databases.organism_missing(store) == []
    assert is_whole(store.root) and not (store.root / ".download").exists()


@pytest.mark.parametrize("death", ["sequences.fna", "1", "2", "3", "4"])
def test_a_database_is_whole_or_absent_whenever_its_replacement_dies(tmp_path, start, death):
    store = first_launch(tmp_path / "db")
    folder = add_card(store)
    for suffix in ("nhr", "nin", "nsq"):
        write(folder / f"sequences.fna.{suffix}", "2")
    write(tmp_path / "notes" / "go")
    assert start("replace", death).wait(60) == 9
    if DatabaseStore(store.root).is_installed("card"):
        assert is_whole(store.root)
    assert start("start").wait(60) == 0
    assert databases.missing(DatabaseStore(store.root)) == [] and is_whole(store.root)
    assert not (store.root / ".download").exists()


def test_a_copy_from_an_earlier_version_that_dies_leaves_no_part(tmp_path, start):
    add_card(DatabaseStore(tmp_path / "notes" / "old"))
    store = DatabaseStore(tmp_path / "db")
    shutil.rmtree(add_card(store))                      # known here, but its files are gone
    assert start("adopt", "1").wait(60) == 9
    assert not DatabaseStore(store.root).is_installed("card")
    assert start("adopt").wait(60) == 0
    assert DatabaseStore(store.root).is_installed("card")


def test_a_copy_that_is_stuck_is_not_waited_for_for_ever(tmp_path, monkeypatch):
    monkeypatch.setattr(databases, "STUCK", 1)
    monkeypatch.setattr(databases, "SHORT_WAIT", 0.2)
    monkeypatch.setattr(netfetch, "install", lambda: None)
    store, said = shipped(tmp_path / "db"), []

    def progress(_fraction, text):
        said.append(text)
        if len(said) < 5:                               # until here the other one gets on
            databases._sign_of_life(store)

    with databases._alone(DatabaseStore(store.root)):
        assert databases.install(store, ["card"], progress) == {"card": databases.BUSY}
        assert len(said) >= 5 and set(said) == {databases.WAITING}
        # What follows in the same start does not wait all over again.
        started = time.monotonic()
        assert databases.install_organisms(store, ["saureus"]) == {"saureus": databases.BUSY}
        assert time.monotonic() - started < 1
    assert not store.is_installed("card") and databases.load_failures(store) == {}


def test_an_import_does_not_keep_the_window_waiting(tmp_path, monkeypatch):
    monkeypatch.setattr(databases, "SHORT_WAIT", 0.2)
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    with databases._alone(DatabaseStore(here.root)):
        assert databases.import_folder(here, usb.root) == ([], databases.BUSY)
        assert databases.adopt(here, ["card"], [usb.root]) == []
    assert not here.is_installed("card") and list(here.root.glob(".import*")) == []
    imported, _message = import_card_and_typing(here, usb.root)
    assert "card" in imported


@pytest.mark.skipif(os.name == "nt" or os.geteuid() == 0, reason="needs a read-only folder")
def test_a_folder_that_cannot_be_written_to_is_named(tmp_path, monkeypatch):
    monkeypatch.setattr(netfetch, "install", lambda: None)
    usb, here = downloaded(tmp_path / "usb"), shipped(tmp_path / "db")
    reason = f"cannot write to the database folder {here.root} (Permission denied)"
    here.root.chmod(0o555)
    try:
        assert databases.install(here, ["card"]) == {"card": reason}
        assert databases.install_organisms(here, ["ecoli"]) == {"ecoli": reason}
        assert databases.adopt(here, ["card"], [usb.root]) == []
        assert databases.import_folder(here, usb.root) == ([], reason)
    finally:
        here.root.chmod(0o755)


def test_what_is_installed_is_only_replaced_on_request(tmp_path, monkeypatch):
    monkeypatch.setattr(netfetch, "install", lambda: None)
    store = DatabaseStore(tmp_path / "db")
    protein = store.root / "prot" / "protein"
    write(protein / "meta.tsv", "seqid\tgene\tclass\tsubclass\telement_type\tfam_id\n"
                                "afp_1\tblaKPC-2\tBETA-LACTAM\tCARBAPENEM\tAMR\tblaKPC\n")
    write(add_card(store) / "left over.txt")
    asked = []

    def stage(name, work, progress=None):
        asked.append(name)
        write(work / "sequences", ">card~~~KPC-2~~~A1~~~x\nACGT\n")
        return work

    monkeypatch.setattr(fetch, "stage", stage)
    monkeypatch.setattr(manager, "makeblastdb", lambda path, kind: None)
    assert databases.install(store, ["card"]) == {} and asked == []
    assert databases.install(store, ["card"], force=True) == {} and asked == ["card"]
    entry = DatabaseStore(store.root).installed()["card"]
    assert entry["sequences"] == 1 and entry["source"] == databases.source_url("card")
    assert Path(entry["path"]) == Path("nucl/card") and entry["installed"] > RETRIEVED
    folder = store.root / "nucl" / "card"
    assert sorted(path.name for path in folder.iterdir()) == ["meta.tsv", "sequences.fna"]
    # It is built elsewhere, and still gets its classes from the protein database.
    assert "BETA-LACTAM\tCARBAPENEM\tAMR" in (folder / "meta.tsv").read_text()


# --------------------------------------- a capsule set that cannot be indexed (B144)
def test_a_capsule_set_that_cannot_be_indexed_does_not_stop_the_rest(tmp_path, monkeypatch,
                                                                     network):
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / "hinfluenzae"
    index = _hinf_nmen_common.makeblastdb

    def disk_full(path, kind="nucl"):
        assert not (root / "cap").exists()              # a run would type with it already
        if path.name == "IS1016.fna":
            raise HydraError("makeblastdb failed (exit code 2)")

    monkeypatch.setattr(_hinf_nmen_common, "makeblastdb", disk_full)
    assert databases.install_organisms(store, ["hinfluenzae"]) == {
        "hinfluenzae": "makeblastdb failed (exit code 2)"}
    assert sorted(path.name for path in root.iterdir()) == ["bla", "ftsI", "mlst"]
    assert all("bundled" in (root / name / "data.fna").read_text()
               for name in ("bla", "ftsI", "mlst"))
    assert databases.organism_missing(store) == list(databases.ORGANISM_DOWNLOADS)

    monkeypatch.setattr(_hinf_nmen_common, "makeblastdb", index)
    assert databases.install_organisms(store, ["hinfluenzae"]) == {}
    assert "hinfluenzae" not in databases.organism_missing(store)


@pytest.mark.parametrize("death", ["cap_genes.fna", "IS1016.fna", "1"])
def test_a_program_closed_while_indexing_leaves_no_capsule_set(tmp_path, start, death):
    store = shipped(tmp_path / "db")
    root = databases.organism_root(store) / "hinfluenzae"
    assert start("cap", death).wait(60) == 9
    assert sorted(path.name for path in root.iterdir()) == ["bla", "ftsI", "mlst"]
    assert "hinfluenzae" in databases.organism_missing(store)
    assert start("cap").wait(60) == 0
    assert "hinfluenzae" not in databases.organism_missing(store)
    assert (root / "cap" / "IS1016.fna.nsq").exists()


def test_the_bundle_is_built_again_when_the_protein_database_came_late(tmp_path, monkeypatch):
    rounds = []

    def install(store, names, force=False):
        rounds.append(sorted(names))
        return [{"protein": "HTTP 503", "resfinder": "HTTP 503"}, {"resfinder": "HTTP 503"},
                {}][len(rounds) - 1]
    monkeypatch.setattr(databases, "install", install)
    monkeypatch.setattr(databases.time, "sleep", lambda _seconds: None)
    monkeypatch.setattr(databases.upstream_fetch, "_get", lambda *_: 1 / 0)  # far enough
    with pytest.raises(ZeroDivisionError):
        databases.build_bundle(tmp_path, ("ncbi", "protein", "resfinder"))
    assert rounds == [["ncbi", "protein", "resfinder"]] * 2 + [["resfinder"]]
