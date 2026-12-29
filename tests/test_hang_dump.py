"""The hang dump must not be what stops the program it is diagnosing.

HYDRA_WIN_HANG_DUMP asks for every thread's stack periodically, for headless runs
that stall. faulthandler's own timer walks the frames from a watchdog thread
without holding the GIL, so it reads frames the main thread is creating and
destroying: churning through Python frames crashes the process (SIGSEGV on Linux,
0xC0000005 on Windows) and leaves the dump truncated mid-frame. The Windows
release build of 1.5.1 died exactly that way, while writing the cumulative
workbook; 1.5.0 survived only because its dump landed in a subprocess wait.

The dump is armed from the environment, and a crash would take the test runner
with it, so each test runs a subprocess.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

SRC = str(Path(__file__).resolve().parent.parent / "src")

#: group_loci over a few hundred hits is what the release build was running when
#: the dump fired, and it churns through frames fast enough to lose the race.
PROGRAM = """
import sys, time
sys.path.insert(0, {src!r})
from pathlib import Path
from hydra_amr.records import Hit
from hydra_win import cli, excel

cli._arm_hang_dump(Path({log!r}))

hits = [Hit(sample="s", database="ncbi", gene="g%d" % i, element_type="AMR",
            start=i * 50, end=i * 50 + 800, primary=(i % 3 == 0)) for i in range(400)]
end = time.time() + {seconds}
while time.time() < end:
    excel.group_loci(hits)
print("survived")
"""


def _run(log: Path, *, armed: bool = True, every: str = "0.2", seconds: float = 6.0):
    program = PROGRAM.format(src=SRC, log=str(log), seconds=seconds)
    env = {"PATH": ""} | ({"HYDRA_WIN_HANG_DUMP": every} if armed else {})
    done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True,
                          timeout=180, env=env)
    return done, Path(f"{log}.stacks.txt")


@pytest.fixture(scope="module")
def armed(tmp_path_factory):
    """One armed run, shared: six seconds of churn crashed the old dump 4 times in 4."""
    return _run(tmp_path_factory.mktemp("dump") / "run.log")


def test_the_hang_dump_does_not_crash_the_run_it_watches(armed):
    done, _stacks = armed
    assert done.returncode == 0, f"exit {done.returncode}: {done.stderr[-400:]}"
    assert "survived" in done.stdout


def test_the_hang_dump_writes_every_thread_it_finds(armed):
    done, stacks = armed
    assert done.returncode == 0 and stacks.exists()
    text = stacks.read_text(encoding="utf-8", errors="replace")
    assert "Thread" in text and "group_loci" in text, text[:400]


def test_the_dump_is_not_cut_off_mid_frame(armed):
    """A file ending in a bare "File" is what a crash during the dump leaves."""
    done, stacks = armed
    assert done.returncode == 0
    assert not stacks.read_text(encoding="utf-8", errors="replace").rstrip().endswith("File")


def test_no_dump_without_the_environment_variable(tmp_path):
    done, stacks = _run(tmp_path / "quiet.log", armed=False, seconds=0.2)
    assert done.returncode == 0 and "survived" in done.stdout
    assert not stacks.exists()
