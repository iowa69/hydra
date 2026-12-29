"""Small faults of the start-up, the database copy and the downloads (no network, no BLAST)."""

from __future__ import annotations

import errno
import json
import os
import shutil
import subprocess
import sys
import time
import types
from pathlib import Path

import pytest

from hydra_amr import utils
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.utils import HydraError
from hydra_win import databases, netfetch, runtime, winsafe

REPO = Path(__file__).resolve().parents[1]

# ------------------------------------------------- the Windows downloader's process
#: HYDRA-Win while its Windows downloader, a stub that notes every moment it is alive,
#: is at work in a daemon thread. argv: the file for those notes, and how it ends.
DOWNLOADING = """
import subprocess, sys, threading, time
from pathlib import Path
from hydra_win import netfetch

notes, end = Path(sys.argv[1]), sys.argv[2]
STUB = '''
import sys, time
for _ in range(200):
    with open(sys.argv[1], "a") as notes:
        notes.write("alive ")
    time.sleep(0.05)
'''

class PowerShell(subprocess.Popen):
    def __init__(self, command, **kwargs):
        assert command[0] == "powershell"
        for name in ("creationflags", "encoding", "env"):
            kwargs.pop(name, None)
        super().__init__([sys.executable, "-c", STUB, str(notes)], **kwargs)

def download():
    try:
        netfetch._via_windows("http://db.example/f", notes.with_name("f"))
    except subprocess.TimeoutExpired:
        print("timed out", flush=True)

subprocess.Popen = PowerShell
if end == "time limit":
    netfetch.TIMEOUT = 0.5                      # the limit is three times that
threading.Thread(target=download, daemon=True).start()
while not notes.exists():
    time.sleep(0.02)
if end == "time limit":
    time.sleep(60)
"""


@pytest.mark.parametrize("end", ["quit", "time limit"])
def test_the_windows_downloader_does_not_outlive_the_program(tmp_path, end):
    notes = tmp_path / "notes"
    program = subprocess.Popen([sys.executable, "-c", DOWNLOADING, str(notes), end],
                               stdout=subprocess.PIPE, text=True,
                               env=dict(os.environ, PYTHONPATH=str(REPO / "src")))
    try:
        if end == "quit":
            assert program.wait(30) == 0
        else:
            assert program.stdout.readline() == "timed out\n"
        alive = notes.stat().st_size
        time.sleep(1)
        assert notes.stat().st_size - alive <= len("alive ")    # one it was writing
    finally:
        program.kill()
        program.communicate()


def test_no_download_is_started_while_the_program_quits(tmp_path, monkeypatch):
    monkeypatch.setattr(netfetch, "_quitting", True)
    monkeypatch.setattr(netfetch.subprocess, "Popen", lambda *a, **k: pytest.fail("started"))
    with pytest.raises(HydraError, match="closing"):
        netfetch._via_windows("http://db.example/f", tmp_path / "f")


# --------------------------------------------- dates and files of the copied databases
OLD, NEW, LATER = "2026-06-01 10:00:00", "2026-11-28 20:00:00", "2026-12-20 09:00:00"
FUTURE = "2050-01-01 09:00:00"
#: The release after NEW, and one that is built after today.
MIDDLE, NEXT = "2027-04-01 10:00:00", "2027-02-01 10:00:00"
#: One file of each kind of thing the zip carries: a gene database, both folders of the
#: proteins, a folder in a folder, a module with a download beside it and one without.
FILES = ("nucl/ncbi/meta.tsv", "mutation/dna/Escherichia.fna",
         "mlst/pubmlst/saureus/saureus.txt", "organisms/saureus/markers/markers.fna",
         "organisms/nmeningitidis/capsule/cps.fna")


def moment(date: str) -> float:
    return time.mktime(time.strptime(date, "%Y-%m-%d %H:%M:%S"))


TODAY = moment("2026-12-29 12:00:00")


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def record(root: Path, name: str, date: str, **fields) -> None:
    path = root / "manifest.json"
    data = json.loads(path.read_text()) if path.exists() else {"databases": {}}
    data["databases"][name] = {**data["databases"].get(name, {}), **fields, "installed": date}
    write(path, json.dumps(data))


def make_db(root: Path, text: str, date: str) -> Path:
    """Whole databases as the zip carries them; *text* marks their files."""
    fasta = f">1 {text}\nACGT\n>2 {text}\nACGT\n"
    for folder, name in (("nucl/ncbi", "sequences.fna"), ("prot/protein", "AMRProt.fa"),
                         ("mlst", "blast/mlst.fna")):
        write(root / folder / name, fasta)
        for part in ("hr", "in", "sq"):
            write(root / folder / f"{name}.{'p' if name == 'AMRProt.fa' else 'n'}{part}", text)
    for path in ("nucl/ncbi/meta.tsv", "prot/protein/meta.tsv", "prot/protein/fam.tsv",
                 "prot/protein/AMRProt-mutation.tsv", "mlst/pubmlst/saureus/arcC.tfa",
                 "organisms/nmeningitidis/peptides/porA.fna", *FILES):
        write(root / path, f"{Path(path).name} {text}")
    record(root, "ncbi", date, kind="nucl", path="nucl/ncbi", version=text, sequences=2)
    record(root, "protein", date, kind="prot", path="prot/protein", version=text, sequences=2)
    record(root, "pubmlst", date, kind="mlst", path="mlst", version=text, schemes=1)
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
    monkeypatch.setattr(runtime.LOG, "propagate", True)
    monkeypatch.setattr(runtime.time, "time", lambda: TODAY)
    before = winsafe.anchor()
    runtime.reset()
    yield tmp_path / "app" / "db", tmp_path / "home" / "db"
    runtime.reset()
    winsafe.set_anchor(before)


def start_again() -> runtime.Runtime:
    runtime.reset()
    return runtime.prepare()


def assert_not_copied_again(monkeypatch) -> None:
    """The next start finds nothing to do, and does not wait for the lock."""
    with monkeypatch.context() as patch:
        patch.setattr(runtime, "_locked", lambda *_a: pytest.fail("prepared again"))
        start_again()


@pytest.mark.parametrize("lost", FILES)
def test_a_file_lost_from_a_complete_copy_comes_back(app, monkeypatch, lost):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    # What is not from the zip is in the same folders, and stays.
    write(home / "organisms" / "saureus" / "spa" / "spatypes.txt", "t008")
    write(home / "nucl" / "card" / "sequences.fna", ">card")
    record(home, "card", OLD, kind="nucl", path="nucl/card")
    assert_not_copied_again(monkeypatch)
    (home / lost).unlink()
    start_again()
    assert read(home / lost) == read(bundled / lost)
    assert read(home / "organisms" / "saureus" / "spa" / "spatypes.txt") == "t008"
    assert DatabaseStore(home).is_installed("card")
    assert_not_copied_again(monkeypatch)


def test_a_typing_set_that_was_deleted_comes_back(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    shutil.rmtree(home / "organisms" / "saureus" / "markers")
    shutil.rmtree(home / "organisms" / "nmeningitidis" / "capsule")
    start_again()
    for path in FILES[-2:]:
        assert read(home / path) == read(bundled / path)
    assert_not_copied_again(monkeypatch)


def test_databases_downloaded_later_have_files_of_their_own(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    (home / "mlst" / "pubmlst" / "saureus" / "saureus.txt").unlink()
    write(home / "mlst" / "pubmlst" / "saureus_2" / "saureus_2.txt", "downloaded")
    record(home, "pubmlst", LATER, version="later")
    assert_not_copied_again(monkeypatch)
    (home / "nucl" / "ncbi" / "meta.tsv").unlink()          # another one is repaired
    start_again()
    assert (home / "nucl" / "ncbi" / "meta.tsv").exists()
    assert read(home / "mlst" / "pubmlst" / "saureus_2" / "saureus_2.txt") == "downloaded"
    assert DatabaseStore(home).installed()["pubmlst"]["version"] == "later"


@pytest.mark.parametrize("seeded", [True, False])
def test_a_module_downloaded_later_gets_only_the_sets_it_lacks(app, monkeypatch, seeded):
    bundled, home = app
    make_db(bundled, "new", NEW)
    if seeded:
        runtime.prepare()
        shutil.rmtree(home / "organisms" / "nmeningitidis")
    write(home / "organisms" / "nmeningitidis" / "peptides" / "porA.fna", "downloaded")
    record(home, "typing-nmeningitidis", LATER, kind="organism", path="organisms/nmeningitidis")
    start_again()
    assert read(home / "organisms" / "nmeningitidis" / "capsule" / "cps.fna") == "cps.fna new"
    assert read(home / "organisms" / "nmeningitidis" / "peptides" / "porA.fna") == "downloaded"
    assert_not_copied_again(monkeypatch)


def set_clock(monkeypatch, date: str) -> None:
    monkeypatch.setattr(runtime.time, "time", lambda: moment(date))


@pytest.mark.parametrize("seeded", [True, False])
def test_a_date_in_the_future_does_not_win_for_ever(app, monkeypatch, caplog, seeded):
    bundled, home = app
    make_db(bundled, "new", NEW)
    if seeded:                                  # by a version that trusted the date
        runtime.prepare()
    make_db(home, "of a wrong clock", FUTURE)
    record(home, "typing-nmeningitidis", FUTURE, kind="organism", path="organisms/nmeningitidis")
    write(home / "nucl" / "card" / "sequences.fna", ">card")
    record(home, "card", FUTURE, kind="nucl", path="nucl/card")
    before = DatabaseStore(home).installed()
    dated = [path for path in FILES if "saureus/markers" not in path]   # has no date
    # Nothing tells whether they are older than those of this version: they stay.
    start_again()
    assert [read(home / path).split(" ", 1)[1] for path in dated] == ["of a wrong clock"] * 4
    assert DatabaseStore(home).installed() == before
    warnings = [entry.getMessage() for entry in caplog.records if entry.levelname == "WARNING"]
    assert len(warnings) == 1 and "Check the date of this PC" in warnings[0]
    assert "(typing-nmeningitidis, ncbi, protein, pubmlst)" in warnings[0]
    assert_not_copied_again(monkeypatch)
    # A version that was built before this day may have older ones, one built later has not.
    for date, version in (("2026-12-15 10:00:00", "of a wrong clock"), (NEXT, "next")):
        shutil.rmtree(bundled)
        make_db(bundled, "next", date)
        set_clock(monkeypatch, "2027-02-10 10:00:00")
        start_again()
        assert [read(home / path).split(" ", 1)[1] for path in dated] == [version] * 4
        assert_not_copied_again(monkeypatch)
    entries = DatabaseStore(home).installed()
    assert entries["ncbi"] == DatabaseStore(bundled).installed()["ncbi"]
    # The zip has no CARD: it stays as it is, date included.
    assert read(home / "nucl" / "card" / "sequences.fna") == ">card"
    assert entries["card"] == before["card"]
    # The replaced module is one of the zip from now on, also for the version after that.
    shutil.rmtree(bundled)
    make_db(bundled, "last", MIDDLE)
    set_clock(monkeypatch, "2027-05-01 10:00:00")
    start_again()
    assert [read(home / path).split(" ", 1)[1] for path in FILES] == ["last"] * 5


def small_db(root: Path, date: str) -> Path:
    """A database and a module; their files say how old the data really is."""
    shutil.rmtree(root, ignore_errors=True)
    write(root / "nucl" / "ncbi" / "sequences.fna", date)
    record(root, "ncbi", date, kind="nucl", path="nucl/ncbi")
    write(root / "organisms" / "nmeningitidis" / "capsule" / "cps.fna", date)
    return root


def ages(home: Path) -> list[str]:
    return [read(home / "nucl" / "ncbi" / "sequences.fna"),
            read(home / "organisms" / "nmeningitidis" / "capsule" / "cps.fna")]


#: What a PC's clock may say on 1 July 2028: an empty battery, months behind, right, ahead.
RIGHT = "2028-07-01 12:00:00"
CLOCKS = ("2020-01-01 00:00:00", "2026-11-29 09:00:00", "2027-02-01 09:00:00",
          "2027-07-01 09:00:00", RIGHT, "2050-01-01 09:00:00")


@pytest.mark.parametrize("by", ["download", "newer version"])
@pytest.mark.parametrize("date", [LATER, "2027-03-01 10:00:00", "2027-11-01 10:00:00",
                                  "2028-03-01 10:00:00"])
def test_no_clock_makes_an_older_database_replace_a_newer_one(app, monkeypatch, date, by):
    bundled, home = app
    for first in CLOCKS:
        for second in CLOCKS:
            if by == "download" and date > "2028" and first in CLOCKS[1:3] and \
                    second == CLOCKS[3]:
                continue  # a year behind, and so for months: the same as a date that is wrong
            shutil.rmtree(home, ignore_errors=True)
            set_clock(monkeypatch, RIGHT)
            small_db(bundled, date if by == "newer version" else NEW)
            start_again()
            if by == "download":
                for path in ("nucl/ncbi/sequences.fna", "organisms/nmeningitidis/capsule/cps.fna"):
                    write(home / path, date)
                record(home, "ncbi", date)
                record(home, "typing-nmeningitidis", date, path="organisms/nmeningitidis")
            for clock, built in ((first, NEW), (first, NEW), (second, NEW), (second, MIDDLE),
                                 (RIGHT, NEW), (RIGHT, MIDDLE)):
                before = ages(home)
                small_db(bundled, built)
                set_clock(monkeypatch, clock)
                start_again()
                assert all(new >= old for new, old in zip(ages(home), before)), (first, second)
            # The clock is right again, and nothing was delayed for longer than that.
            assert ages(home) == [max(date, MIDDLE)] * 2, (first, second)


def test_the_date_of_a_download_is_kept_while_the_clock_is_behind(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    for name in ("ncbi", "card", "typing-saureus", "typing-nmeningitidis"):
        record(home, name, "2028-06-01 10:00:00", path=f"nucl/{name}")
    before = DatabaseStore(home).installed()
    for _start in range(3):
        start_again()
        assert DatabaseStore(home).installed() == before
    assert_not_copied_again(monkeypatch)


def test_a_date_in_the_future_in_the_application_folder_is_copied_once(app, monkeypatch, caplog):
    bundled, home = app
    make_db(bundled, "new", NEW)
    write(bundled / "nucl" / "card" / "sequences.fna", ">card")
    record(bundled, "card", FUTURE, kind="nucl", path="nucl/card")
    runtime.prepare()
    assert DatabaseStore(home).is_installed("card")
    assert_not_copied_again(monkeypatch)
    assert "clock" not in caplog.text
    # Nor does it replace the one that was downloaded here.
    write(home / "nucl" / "card" / "sequences.fna", ">mine")
    record(home, "card", LATER)
    assert_not_copied_again(monkeypatch)
    assert read(home / "nucl" / "card" / "sequences.fna") == ">mine"


def test_a_date_in_the_future_does_not_stop_a_second_window(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    record(home, "ncbi", FUTURE)
    with runtime.using_databases(home):
        assert start_again().db_root == home
    assert_not_copied_again(monkeypatch)


def test_a_date_that_cannot_be_noted_does_not_stop_the_start(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    record(home, "ncbi", FUTURE)

    def refused(*_args, **_kwargs):
        raise PermissionError(13, "Access is denied")

    monkeypatch.setattr(DatabaseStore, "_save_manifest", refused)
    assert start_again().db_root == home


@pytest.mark.parametrize("busy", ["analysing", "downloading"])
def test_a_lost_file_waits_for_another_copy_of_the_app(app, caplog, busy):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    lost = home / FILES[0]
    lost.unlink()
    with (runtime.using_databases(home) if busy == "analysing"
          else databases._alone(DatabaseStore(home))):
        assert start_again().db_root == home                # it starts all the same
        assert not lost.exists() and "Another HYDRA-Win is using them" in caplog.text
    start_again()
    assert lost.exists()


def test_file_names_are_compared_as_the_system_does(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    (home / FILES[0]).rename((home / FILES[0]).with_name("META.TSV"))
    monkeypatch.setattr(runtime.os.path, "normcase", lambda name: os.fspath(name).lower())
    assert_not_copied_again(monkeypatch)                    # as on Windows


@pytest.mark.parametrize("error", [
    shutil.Error([("a", "b", "[Errno 13] not allowed")]), PermissionError(13, "not allowed"),
    HydraError("not allowed")])
def test_a_lost_file_that_cannot_be_copied_does_not_stop_the_start(app, monkeypatch, caplog,
                                                                   error):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    (home / FILES[0]).unlink()
    with monkeypatch.context() as refused:
        fills_up(refused, error)
        for _start in range(2):
            caplog.clear()
            assert start_again().db_root == home
            said = caplog.records[-1].getMessage()
            assert "could not be copied" in said and "results that need them can be" in said
            assert "not allowed" in said and "disk space" not in said
    assert read(home / "nucl" / "ncbi" / "sequences.fna.nsq") == "new"      # as it was
    start_again()
    assert (home / FILES[0]).exists()


# ------------------------------------------------------- a disk too full for an upgrade
#: What copytree() makes of a full disk on Linux, and on Windows; and a folder that
#: could not even be created.
FULL = (shutil.Error([("a", "b", "[Errno 28] No space left on device")]),
        shutil.Error([("a", "b", "[WinError 112] Es steht nicht genug Speicherplatz auf dem "
                                 "Datenträger zur Verfügung: 'b'")]),
        OSError(errno.ENOSPC, "No space left on device"))


def fills_up(monkeypatch, error: OSError, left: int = 0) -> list:
    """The disk is full once *left* more folders were copied; it said it had room."""
    real, copied = shutil.copytree, []

    def copytree(source, target, *args, **kwargs):
        copied.append(Path(source).name)
        if len(copied) > left:
            write(Path(target) / "half a file", "x")
            raise error
        return real(source, target, *args, **kwargs)

    monkeypatch.setattr(runtime.shutil, "copytree", copytree)
    return copied


def free_space(monkeypatch, free: int) -> None:
    monkeypatch.setattr(runtime.shutil, "disk_usage",
                        lambda _path: types.SimpleNamespace(free=free))


def test_an_upgrade_without_room_starts_with_the_old_databases(app, monkeypatch, caplog):
    bundled, home = app
    make_db(home, "old", OLD)
    make_db(bundled, "new", NEW)
    before = read(home / "manifest.json")
    with monkeypatch.context() as full:
        free_space(full, 1_000_000)
        copied = fills_up(full, FULL[0])
        assert runtime.prepare().db_root == home
        assert copied == []                                 # not filled up at every start
    said = caplog.records[-1].getMessage()
    assert "not all copied" in said and "start it again" in said
    assert "needs 19.1MB of free space, and 976.6KB is free" in said
    assert read(home / "manifest.json") == before
    for path in FILES:
        assert read(home / path).endswith(" old")
    start_again()                                           # there is room now
    for path in FILES:
        assert read(home / path) == read(bundled / path)
    assert DatabaseStore(home).installed()["ncbi"]["version"] == "new"


@pytest.mark.parametrize("error", FULL)
@pytest.mark.parametrize("left", [0, 2, 4])
def test_a_disk_that_fills_up_meanwhile_leaves_every_database_whole(app, monkeypatch, caplog,
                                                                    error, left):
    bundled, home = app
    make_db(home, "old", OLD)
    make_db(bundled, "new", NEW)
    with monkeypatch.context() as full:
        fills_up(full, error, left)
        runtime.prepare()
    assert "the disk is too full" in caplog.text and not (home / ".seeding").exists()
    for name, entry in DatabaseStore(home).installed().items():
        parts = runtime._parts(bundled, entry)
        for path in (path for part in parts for path in (home / part).rglob("*.*")):
            assert read(path).split("\n")[0].endswith(f" {entry['version']}") or \
                read(path) == entry["version"]
    start_again()
    for path in FILES:
        assert read(home / path) == read(bundled / path)


@pytest.mark.parametrize("known", [True, False])
def test_a_full_disk_and_a_lost_file_do_not_stop_the_start(app, monkeypatch, caplog, known):
    bundled, home = app
    make_db(bundled, "new", NEW)
    runtime.prepare()
    (home / "nucl" / "ncbi" / "sequences.fna").unlink()     # not usable for an upgrade
    with monkeypatch.context() as full:
        if known:
            free_space(full, 1_000_000)
        copied = fills_up(full, FULL[0])
        assert start_again().db_root == home
        assert copied == ([] if known else ["ncbi"])
    said = caplog.records[-1].getMessage()
    assert "missing from the databases" in said and "needs 19.1MB of free space" in said
    assert "Free some disk space and start it again" in said and "works with" not in said
    start_again()
    assert (home / "nucl" / "ncbi" / "sequences.fna").exists()


@pytest.mark.parametrize("home_has", ["nothing", "half a database", "one database less",
                                      "no typing data"])
def test_without_usable_databases_a_full_disk_stops_the_start(app, monkeypatch, home_has):
    bundled, home = app
    make_db(bundled, "new", NEW)
    if home_has != "nothing":
        make_db(home, "old", OLD)
    if home_has == "half a database":
        write(home / "nucl" / "ncbi" / "sequences.fna", ">1 old\nAC")
    if home_has == "one database less":
        shutil.rmtree(home / "mlst")
    if home_has == "no typing data":
        shutil.rmtree(home / "organisms" / "nmeningitidis")
    with monkeypatch.context() as full:
        free_space(full, 1_000_000)
        fills_up(full, FULL[0])
        with pytest.raises(HydraError, match="19.*MB of free space, and 976.6KB is free. Free "
                                             "some disk space and start HYDRA-Win again"):
            runtime.prepare()
    runtime.prepare()
    for path in FILES:
        assert read(home / path) == read(bundled / path)


def test_an_upgrade_needs_room_for_one_copy_beside_the_old_one(app):
    bundled, home = app
    make_db(home, "old", OLD)
    make_db(bundled, "new", NEW)
    for root in (home, bundled):                            # both versions: 8 MB and 4 MB
        write(root / "nucl" / "ncbi" / "big", "x" * 8_000_000)
        write(root / "mlst" / "big", "x" * 4_000_000)
    needed = runtime._space_needed(bundled, DatabaseStore(home),
                                   DatabaseStore(bundled).installed(), NEW)
    assert 28_000_000 < needed < 28_200_000


def test_a_disk_that_does_not_tell_its_free_space_is_tried(app, monkeypatch):
    bundled, home = app
    make_db(home, "old", OLD)
    make_db(bundled, "new", NEW)

    def unknown(_path):
        raise OSError("not supported")

    monkeypatch.setattr(runtime.shutil, "disk_usage", unknown)
    runtime.prepare()
    assert DatabaseStore(home).installed()["ncbi"]["version"] == "new"
