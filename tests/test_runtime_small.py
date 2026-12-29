"""Small faults of the start-up, the database copy and the downloads (no network, no BLAST)."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from hydra_amr import utils
from hydra_amr.db.manager import DatabaseStore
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
    with pytest.raises(netfetch.HydraError, match="closing"):
        netfetch._via_windows("http://db.example/f", tmp_path / "f")


# --------------------------------------------- dates and files of the copied databases
OLD, NEW, LATER = "2026-06-01 10:00:00", "2026-11-28 20:00:00", "2026-12-20 09:00:00"
FUTURE = "2050-01-01 09:00:00"
TODAY = time.mktime(time.strptime("2026-12-29 12:00:00", "%Y-%m-%d %H:%M:%S"))
#: One file of each kind of thing the zip carries: a gene database, both folders of the
#: proteins, a folder in a folder, a module with a download beside it and one without.
FILES = ("nucl/ncbi/meta.tsv", "mutation/dna/Escherichia.fna",
         "mlst/pubmlst/saureus/saureus.txt", "organisms/saureus/markers/markers.fna",
         "organisms/nmeningitidis/capsule/cps.fna")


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
    start_again()
    for path in FILES:
        assert read(home / path) == read(bundled / path)
    entries = DatabaseStore(home).installed()
    assert entries["ncbi"] == DatabaseStore(bundled).installed()["ncbi"]
    assert "date in the future" in caplog.text
    # The zip has no CARD: it stays as it is, date included.
    assert read(home / "nucl" / "card" / "sequences.fna") == ">card"
    assert entries["card"]["installed"] == FUTURE
    assert_not_copied_again(monkeypatch)


def test_a_clock_that_is_behind_makes_no_date_wrong(app, monkeypatch):
    bundled, home = app
    make_db(bundled, "new", NEW)
    make_db(home, "later", LATER)
    monkeypatch.setattr(runtime.time, "time", lambda: 0.0)      # its battery is empty
    runtime.prepare()
    assert DatabaseStore(home).installed()["ncbi"]["version"] == "later"
    assert read(home / "nucl" / "ncbi" / "meta.tsv") == "meta.tsv later"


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
