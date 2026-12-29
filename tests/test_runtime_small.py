"""Small faults of the start-up, the database copy and the downloads (no network, no BLAST)."""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from hydra_win import netfetch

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
