"""The databases of the zip in a home outside the application folder (no network, no BLAST)."""

from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from hydra_amr import utils
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.utils import HydraError
from hydra_win import databases, runtime, winsafe

OLD, NEW, LATER = "2026-06-01 10:00:00", "2026-11-28 20:00:00", "2026-12-20 09:00:00"
REPO = Path(__file__).resolve().parents[1]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def record(root: Path, name: str, date: str, **fields) -> None:
    path = root / "manifest.json"
    data = json.loads(path.read_text()) if path.exists() else {"databases": {}}
    data["databases"][name] = {**fields, "installed": date}
    write(path, json.dumps(data))


def make_zip(root: Path, text: str, date: str, pubmlst: bool = True) -> Path:
    """A small db folder laid out like the one in the zip; *text* marks its files."""
    write(root / "nucl" / "ncbi" / "sequences.fna", f">ncbi {text}\n")
    write(root / "nucl" / "ncbi" / "meta.tsv", text)
    record(root, "ncbi", date, kind="nucl", path="nucl/ncbi", version=text)
    write(root / "prot" / "protein" / "AMRProt.fa", f">protein {text}\n")
    write(root / "mutation" / "dna" / "Escherichia.fna", f">23S {text}\n")
    record(root, "protein", date, kind="prot", path="prot/protein", version=text)
    if pubmlst:
        write(root / "mlst" / "blast" / "mlst.fna", f">alleles {text}\n")
        write(root / "mlst" / "pubmlst" / "saureus" / "saureus.txt", f"ST 8 {text}\n")
        record(root, "pubmlst", date, kind="mlst", path="mlst", version=text)
    # Organism data has no manifest entry of its own in the zip.
    write(root / "organisms" / "saureus" / "markers" / "markers.fna", f">agr {text}\n")
    write(root / "organisms" / "nmeningitidis" / "capsule" / "cps.fna", f">cps {text}\n")
    write(root / "DATABASES.txt", text)
    write(root / "licences" / "Apache-2.0.txt", "licence")
    return root


@pytest.fixture
def app(tmp_path, monkeypatch):
    """An application folder and a home elsewhere: (bundled db, home db)."""
    monkeypatch.setattr(runtime, "app_dir", lambda: tmp_path / "app")
    monkeypatch.setenv("HYDRA_WIN_HOME", str(tmp_path / "home"))
    monkeypatch.delenv("HYDRA_WIN_DB", raising=False)
    monkeypatch.delenv("HYDRA_WIN_BLAST", raising=False)
    monkeypatch.setenv("HYDRA_DB", "restored afterwards")
    monkeypatch.setenv("BLASTDB_LMDB_MAP_SIZE", "1000000000")
    monkeypatch.setattr(utils, "RUN_HOOK", utils.RUN_HOOK)
    before = winsafe.anchor()
    runtime.reset()
    yield tmp_path / "app" / "db", tmp_path / "home" / "db"
    runtime.reset()
    winsafe.set_anchor(before)


def start_again() -> runtime.Runtime:
    runtime.reset()
    return runtime.prepare()


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def assert_same(bundled: Path, home: Path) -> None:
    """Every database of the zip is in the home, complete and recorded as it was."""
    entries, in_zip = DatabaseStore(home).installed(), DatabaseStore(bundled).installed()
    differ = {bundled / "manifest.json"}
    if set(entries) - set(in_zip):  # it also names what was downloaded on this PC
        differ.add(bundled / "DATABASES.txt")
    for path in bundled.rglob("*"):
        if path.is_file() and path not in differ:
            assert read(home / path.relative_to(bundled)) == read(path)
    for name, entry in in_zip.items():
        assert entries[name] == entry
    assert not (home / ".seeding").exists()


def test_a_new_home_gets_every_bundled_database(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    assert runtime.prepare().db_root == home
    assert_same(bundled, home)


def test_a_complete_home_is_not_copied_again(app, monkeypatch):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    runtime.prepare()
    monkeypatch.setattr(runtime.shutil, "copytree", lambda *a, **k: pytest.fail("copied again"))
    start_again()


def test_a_file_that_cannot_be_copied_is_not_taken_for_a_database(app, monkeypatch):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    real = shutil.copytree

    def one_locked_file(source, target, *args, **kwargs):
        real(source, target, *args, **kwargs)
        if Path(source).name == "mlst":        # as copytree does: the rest is copied
            (Path(target) / "pubmlst" / "saureus" / "saureus.txt").unlink()
            raise shutil.Error([("saureus.txt", "saureus.txt", "the file is locked")])

    monkeypatch.setattr(runtime.shutil, "copytree", one_locked_file)
    with pytest.raises(HydraError, match="the file is locked.*start it again"):
        runtime.prepare()
    assert not DatabaseStore(home).is_installed("pubmlst") and not (home / "mlst").exists()
    monkeypatch.setattr(runtime.shutil, "copytree", real)
    runtime.prepare()                          # the user clicks Analyse
    assert_same(bundled, home)


#: Prepares the app folder in argv[1], and dies as it is about to do its
#: argv[2]-th copy (of a folder, also one inside another) or rename.
KILLED = """
import os, shutil, sys
from pathlib import Path
from hydra_win import runtime
runtime.app_dir = lambda: Path(sys.argv[1])
left = int(sys.argv[2])
def dying(real):
    def call(*args, **kwargs):
        global left
        left -= 1
        if left == 0:
            os._exit(9)
        return real(*args, **kwargs)
    return call
shutil.copytree, os.replace = dying(shutil.copytree), dying(os.replace)
runtime.prepare()
"""


@pytest.mark.parametrize("step", [2, 7, 14, 21, 25, 26])
def test_the_next_start_finishes_an_upgrade_that_was_killed(app, tmp_path, step):
    bundled, home = app
    make_zip(home, "old", OLD, pubmlst=False)
    write(home / "nucl" / "card" / "sequences.fna", ">card\n")
    record(home, "card", OLD, kind="nucl", path="nucl/card")
    write(home / "organisms" / "saureus" / "spa" / "spatypes.txt", "t008\n")
    make_zip(bundled, "new", NEW)
    run = subprocess.run([sys.executable, "-c", KILLED, str(tmp_path / "app"), str(step)],
                         timeout=60, env=dict(os.environ, PYTHONPATH=str(REPO / "src")))
    assert run.returncode == 9
    store = DatabaseStore(home)
    for name, entry in store.installed().items():      # nothing half-copied is recorded
        if entry["installed"] == NEW:
            assert runtime._same_files(bundled / entry["path"], home / entry["path"])
    runtime.prepare()
    assert_same(bundled, home)
    assert DatabaseStore(home).is_installed("card")
    assert read(home / "organisms" / "saureus" / "spa" / "spatypes.txt") == "t008\n"


def test_a_home_damaged_by_an_earlier_version_is_repaired(app):
    # Up to 1.5.0 the manifest was copied first and then trusted for ever.
    bundled, home = app
    make_zip(bundled, "new", NEW)
    shutil.copytree(bundled, home)
    (home / "mlst" / "pubmlst" / "saureus" / "saureus.txt").unlink()   # "novel ST"
    write(home / "nucl" / "ncbi" / "sequences.fna", ">nc")             # cut short
    shutil.rmtree(home / "mutation")
    shutil.rmtree(home / "organisms" / "nmeningitidis")
    runtime.prepare()
    assert_same(bundled, home)


def test_a_manifest_cut_short_is_replaced(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    write(home / "manifest.json", '{"databases": {"ncbi": {"pa')
    runtime.prepare()
    assert_same(bundled, home)


def test_an_upgrade_brings_its_databases_and_keeps_the_users_own(app):
    bundled, home = app
    make_zip(home, "old", OLD, pubmlst=False)
    # Downloaded on this PC: CARD, spa, and a module newer than the zip's.
    write(home / "nucl" / "card" / "sequences.fna", ">card\n")
    record(home, "card", OLD, kind="nucl", path="nucl/card", version="4.0.1")
    write(home / "organisms" / "saureus" / "spa" / "spatypes.txt", "t008\n")
    record(home, "typing-saureus", LATER, kind="organism", path="organisms/saureus")
    write(home / "organisms" / "nmeningitidis" / "capsule" / "cps.fna", ">cps downloaded\n")
    record(home, "typing-nmeningitidis", LATER, kind="organism", path="organisms/nmeningitidis")
    make_zip(bundled, "new", NEW)
    runtime.prepare()

    store = DatabaseStore(home)
    assert store.installed()["ncbi"]["version"] == "new"
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi new\n"
    assert read(home / "mutation" / "dna" / "Escherichia.fna") == ">23S new\n"
    assert store.is_installed("pubmlst")
    assert databases.missing(store, ("ncbi", "protein", "pubmlst", "card")) == []
    assert store.installed()["card"]["installed"] == OLD
    assert read(home / "nucl" / "card" / "sequences.fna") == ">card\n"
    # The zip's part of a module is updated, the downloaded part stays.
    assert read(home / "organisms" / "saureus" / "markers" / "markers.fna") == ">agr new\n"
    assert read(home / "organisms" / "saureus" / "spa" / "spatypes.txt") == "t008\n"
    assert read(home / "organisms" / "nmeningitidis" / "capsule" / "cps.fna") == \
        ">cps downloaded\n"


def test_a_database_downloaded_after_the_zip_was_built_is_kept(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    write(home / "nucl" / "ncbi" / "sequences.fna", ">ncbi downloaded\n")
    record(home, "ncbi", LATER, kind="nucl", path="nucl/ncbi", version="later")
    runtime.prepare()
    assert DatabaseStore(home).installed()["ncbi"]["version"] == "later"
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi downloaded\n"
    assert DatabaseStore(home).is_installed("pubmlst")


def test_an_older_version_does_not_take_the_home_back(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    runtime.prepare()
    shutil.rmtree(bundled)
    make_zip(bundled, "old", OLD)
    shutil.rmtree(home / "nucl" / "ncbi")      # something to repair, so it does look
    start_again()
    assert read(home / "mlst" / "blast" / "mlst.fna") == ">alleles new\n"
    for path in ("saureus/markers/markers.fna", "nmeningitidis/capsule/cps.fna"):
        assert read(home / "organisms" / path).endswith(" new\n")
    assert DatabaseStore(home).is_installed("ncbi")


def test_a_database_that_cannot_be_replaced_stays_whole(app, monkeypatch):
    bundled, home = app
    make_zip(home, "old", OLD)
    make_zip(bundled, "new", NEW)
    real = os.replace

    def in_use(source, target):
        if Path(target) == home / "mutation":  # the second of protein's two folders
            raise OSError("in use")
        real(source, target)

    monkeypatch.setattr(runtime.os, "replace", in_use)
    with pytest.raises(HydraError, match="in use"):
        runtime.prepare()
    monkeypatch.setattr(runtime.os, "replace", real)
    assert DatabaseStore(home).installed()["protein"]["version"] == "old"
    assert read(home / "prot" / "protein" / "AMRProt.fa") == ">protein old\n"
    runtime.prepare()
    assert_same(bundled, home)


def test_threads_share_one_preparation(app, monkeypatch):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    real, calls, found = runtime._seed, [], []

    def slow(*args):
        calls.append(args)
        time.sleep(0.1)
        real(*args)

    monkeypatch.setattr(runtime, "_seed", slow)
    threads = [threading.Thread(target=lambda: found.append(runtime.prepare()))
               for _ in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join(30)
    assert len(calls) == 1 and len(found) == 4
    assert all(rt is found[0] for rt in found)
    assert_same(bundled, home)


def test_a_second_copy_of_the_app_waits_for_the_first(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    home.mkdir(parents=True)
    second = threading.Thread(target=runtime.prepare)
    with runtime._locked(home / ".seeding.lock"):      # the first one is copying
        second.start()
        time.sleep(0.3)
        assert second.is_alive() and not (home / "manifest.json").exists()
    second.join(30)
    assert_same(bundled, home)


def test_the_application_folder_as_home_is_left_alone(app, monkeypatch, tmp_path):
    bundled, _home = app
    make_zip(bundled, "new", NEW)
    before = read(bundled / "manifest.json")
    monkeypatch.setenv("HYDRA_WIN_HOME", str(tmp_path / "app"))
    assert runtime.prepare().db_root == bundled
    assert read(bundled / "manifest.json") == before and not (bundled / ".seeding.lock").exists()


def test_the_notice_names_the_users_own_databases_after_an_upgrade(app):
    bundled, home = app
    make_zip(bundled, "old", OLD)
    start_again()
    write(home / "nucl" / "card" / "sequences.fna", ">card\n")
    record(home, "card", LATER, kind="nucl", path="nucl/card", version="CARD 4.0.1")
    shutil.rmtree(bundled)
    make_zip(bundled, "new", NEW)
    start_again()
    assert "CARD 4.0.1" in read(home / "DATABASES.txt")


# ------------------------------------------- homes and moments that are not ideal
@pytest.fixture
def read_only():
    """Take away the right to write to a path, for the length of a test."""
    changed = []

    def take(path: Path, mode: int) -> None:
        changed.append((path, path.stat().st_mode))
        path.chmod(mode)
        if os.access(path, os.W_OK if mode else os.R_OK):
            pytest.skip("this account may write everywhere")

    yield take
    for path, mode in changed:
        if path.exists():
            path.chmod(mode)


def test_a_complete_home_that_is_read_only_is_used(app, read_only):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    runtime.prepare()
    read_only(home / ".seeding.lock", 0o444)     # another account's, under ProgramData
    assert start_again().db_root == home
    (home / ".seeding.lock").chmod(0o644)        # Windows deletes no read-only file
    (home / ".seeding.lock").unlink()
    read_only(home, 0o555)
    assert start_again().db_root == home


def test_older_databases_that_cannot_be_replaced_are_used_with_a_warning(app, read_only, caplog):
    bundled, home = app
    make_zip(home, "old", OLD)
    make_zip(bundled, "new", NEW)
    read_only(home, 0o555)
    with caplog.at_level("WARNING", logger="hydra"):
        logging.getLogger("hydra").propagate = True
        runtime.prepare()
    assert "cannot replace them" in caplog.text


def test_an_empty_home_that_is_read_only_says_what_to_do(app, read_only):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    home.mkdir(parents=True)
    read_only(home, 0o555)
    with pytest.raises(HydraError, match="folder of your own"):
        runtime.prepare()


def test_a_manifest_that_is_open_elsewhere_is_not_a_damaged_one(app, read_only, monkeypatch):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    runtime.prepare()
    write(home / "nucl" / "card" / "sequences.fna", ">card\n")
    record(home, "card", LATER, kind="nucl", path="nucl/card")
    read_only(home / "manifest.json", 0)
    waits = []
    monkeypatch.setattr(runtime.time, "sleep", waits.append)
    with pytest.raises(HydraError, match="cannot read"):
        start_again()
    assert waits and not (home / "manifest.json.damaged").exists()
    monkeypatch.setattr(runtime.time, "sleep", lambda _: (home / "manifest.json").chmod(0o644))
    start_again()                                # released while it waited
    assert DatabaseStore(home).is_installed("card")


def test_a_leftover_that_cannot_be_deleted_is_not_in_the_way(app, read_only):
    bundled, home = app
    make_zip(home, "old", OLD)
    make_zip(bundled, "new", NEW)
    left = home / ".seeding" / "ncbi" / "0-old"
    write(left / "sequences.fna", "x")
    read_only(left, 0o555)
    runtime.prepare()
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi new\n"


def test_what_an_older_version_put_back_is_replaced_again(app):
    bundled, home = app
    make_zip(bundled, "new", NEW)
    runtime.prepare()
    shutil.rmtree(home / "nucl" / "ncbi")
    shutil.rmtree(home / "organisms" / "saureus")
    shutil.rmtree(bundled)
    make_zip(bundled, "old", OLD)
    start_again()
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi old\n"
    assert (home / "organisms" / "saureus" / "markers" / "markers.fna").exists()
    shutil.rmtree(bundled)
    make_zip(bundled, "new", NEW)
    start_again()
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi new\n"


RUNNING = """
import sys
from pathlib import Path
from hydra_win import runtime
with runtime.using_databases(Path(sys.argv[1])):
    print("reading", flush=True)
    sys.stdin.read()
"""


@pytest.mark.parametrize("killed", [False, True])
def test_databases_are_not_replaced_while_another_copy_analyses(app, killed):
    bundled, home = app
    make_zip(home, "old", OLD)
    make_zip(bundled, "new", NEW)
    run = subprocess.Popen([sys.executable, "-c", RUNNING, str(home)], stdin=subprocess.PIPE,
                           stdout=subprocess.PIPE, text=True,
                           env=dict(os.environ, PYTHONPATH=str(REPO / "src")))
    try:
        assert run.stdout.readline() == "reading\n"
        with pytest.raises(HydraError, match="another HYDRA-Win is analysing"):
            runtime.prepare()
        assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi old\n"
        if killed:
            run.kill()
    finally:
        run.communicate(timeout=60)
    start_again()
    assert read(home / "nucl" / "ncbi" / "sequences.fna") == ">ncbi new\n"
    assert not list(home.glob(".in-use-*"))


def test_the_marker_of_a_run_goes_with_it(tmp_path):
    with pytest.raises(ValueError, match="a failing run"), runtime.using_databases(tmp_path):
        assert runtime._in_use(tmp_path)
        raise ValueError("a failing run")
    assert not runtime._in_use(tmp_path) and not list(tmp_path.glob(".in-use-*"))
    with runtime.using_databases(tmp_path / "not there"):
        pass
